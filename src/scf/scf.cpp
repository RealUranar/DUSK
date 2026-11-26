#include "dusk/scf.hpp"

#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <tuple>
#include <optional>
#include <stdexcept>
#include <string>

#include "core/linalg.hpp"
#include "guess/sad.hpp"
#include "guess/small_basis.hpp"
#include "scf/diis.hpp"
#include "scf/fock.hpp"
#include "scf/timers.hpp"
#include "scf/trah.hpp"

namespace dusk {
namespace {

// SecondOrder::Auto hands over to TRAH when DIIS has not halved the commutator in kPatience iterations, or when the
// energy is lost: kLostRise above the lowest energy of the run (NoSpherA2's rescue_rise_), or kQuadraticRise above
// it once the commutator has been below kQuadraticRegion, where a converging DIIS no longer climbs.
constexpr int kPatience = 10;
constexpr double kLostRise = 1.0, kQuadraticRise = 1e-4, kQuadraticRegion = 1e-2;
// dynamic damping starts on an energy rise of more than this, or on a density change that reverses without shrinking
constexpr double kDampRise = 1e-4;

Matrix occupied(const Matrix& C, int nocc) {
  Matrix Co(C.rows, nocc);
  for (std::size_t i = 0; i < C.rows; ++i)
    for (int j = 0; j < nocc; ++j) Co(i, j) = C(i, j);
  return Co;
}

Matrix occupied_density(const Matrix& C, int nocc) {
  if (nocc == 0) return Matrix(C.rows, C.rows);
  const Matrix Co = occupied(C, nocc);
  return la::gemm(Co, false, Co, true);
}

// C (C^T S C)^-1/2: S-orthonormal orbitals closest to C (Loewdin)
Matrix orthonormalise(const Matrix& C, const Matrix& S) {
  std::vector<double> w;
  const Matrix U = la::eigh(la::gemm(la::gemm(C, true, S, false), false, C, false), w);
  Matrix Uw = U;
  for (std::size_t i = 0; i < Uw.rows; ++i)
    for (std::size_t j = 0; j < Uw.cols; ++j) Uw(i, j) /= std::sqrt(w[j]);
  return la::gemm(C, false, la::gemm(Uw, false, U, true), false);
}

// Orbitals diagonalising F within the occupied and within the virtual space (the density stays), eps per block
void canonicalise(Matrix& C, const Matrix& F, int nocc, std::vector<double>& eps) {
  eps.clear();
  Matrix out(C.rows, C.cols);
  for (int blk = 0; blk < 2; ++blk) {
    const std::size_t j0 = blk ? nocc : 0, j1 = blk ? C.cols : nocc;
    if (j1 == j0) continue;
    Matrix B(C.rows, j1 - j0);
    for (std::size_t i = 0; i < C.rows; ++i)
      for (std::size_t j = j0; j < j1; ++j) B(i, j - j0) = C(i, j);
    std::vector<double> w;
    const Matrix R = la::gemm(B, false, la::eigh(la::gemm(la::gemm(B, true, F, false), false, B, false), w), false);
    for (std::size_t i = 0; i < C.rows; ++i)
      for (std::size_t j = j0; j < j1; ++j) out(i, j) = R(i, j - j0);
    eps.insert(eps.end(), w.begin(), w.end());
  }
  C = std::move(out);
}

// Options that would divide by zero, loop forever or silently mean something else are rejected here, for the C++ and the C API alike
void validate(const Options& o) {
  auto bad = [](const char* what) { throw std::invalid_argument(std::string("Options: ") + what); };
  if (o.max_iterations < 1) bad("max_iterations must be >= 1");
  if (o.diis_size < 1) bad("diis_size must be >= 1");
  if (o.full_rebuild_every < 1) bad("full_rebuild_every must be >= 1");  // (it - 1) % 0 otherwise
  if (!(o.damping >= 0 && o.damping < 1)) bad("damping must be in [0, 1)");
  if (!(o.level_shift >= 0)) bad("level_shift must be >= 0");
  if (o.threads < 0) bad("threads must be >= 0 (0 = OpenMP default)");
  if (!(o.memory_mb > 0)) bad("memory_mb must be > 0");
  if (!(o.integral_threshold > 0)) bad("integral_threshold must be > 0");
  if (!(o.linear_dependence >= 0)) bad("linear_dependence must be >= 0");
  if (o.method.empty()) bad("method is empty");
}

TimerTable& last_timers() {
  thread_local TimerTable t;
  return t;
}

void print_timers(const TimerTable& t) {
  std::printf("%-22s %8s %12s %12s\n", "section", "calls", "excl_s", "incl_s");
  for (const auto& e : t.entries())
    std::printf("%-22s %8ld %12.4f %12.4f%s\n", e.name, e.calls, e.excl, e.incl, e.cpu ? "  (cpu-s summed over threads)" : "");
}

}  // namespace

struct SCF::Impl {
  TimerTable timers;  // first member: used by the constructor body and by run()
  Molecule mol;
  bite::Basis basis;
  Options opt;
  Matrix S, H;
  int nalpha = 0, nbeta = 0;
  std::vector<Term> terms;
  std::optional<Wavefunction> start;
  std::optional<bite::Basis> aux, guess_basis;
  std::function<void(const IterationInfo&)> on_iteration;
  Trah::Memory trah_memory;  // the preconditioner's J/K part of the Hessian, carried to the next run of a scan

  std::vector<bite::EcpCenter> ecp;
  // Kept across run(): the J/K builders and XC grid (in the FockModel), rebuilt when the options they were made for
  // change; S and H, recomputed when the integral threshold changes. set_aux_basis and set_ecp drop the model.
  using ModelKey = std::tuple<std::string, Reference, JKMethod, double, double, std::string, int, int>;
  std::unique_ptr<FockModel> fock;
  ModelKey fock_key;
  double h_threshold = 0;
  ModelKey model_key() const {
    return {opt.method, opt.reference, opt.jk, opt.integral_threshold, opt.memory_mb, opt.eri_file, opt.grid_level, opt.threads};
  }

  Impl(Molecule m, bite::Basis b, Options o) : mol(std::move(m)), basis(std::move(b)), opt(std::move(o)) { init(); }

  void set_ecp(std::vector<bite::EcpCenter> centers) {
    if (centers.empty()) return;  // nothing changes, not even the bits of H
    std::vector<int> nc(mol.atoms.size(), 0);
    for (const auto& c : centers) {
      if (c.atom < 0 || c.atom >= (int)mol.atoms.size()) throw std::invalid_argument("set_ecp: EcpCenter::atom out of range");
      if (nc[c.atom] != 0) throw std::invalid_argument("set_ecp: two ECP centres on one atom");
      if (c.potential.ncore < 0 || c.potential.ncore > mol.atoms[c.atom].Z)
        throw std::invalid_argument("set_ecp: ncore exceeds the atomic number");
      nc[c.atom] = c.potential.ncore;
    }
    mol.ncore = std::move(nc);
    ecp = std::move(centers);
    init();
  }

  // electron counts, S, and H = T + V_nuc(z_eff) + ECP
  void init() {
    const int nel = mol.nelectrons(), unpaired = mol.multiplicity - 1;
    if (nel < 0 || unpaired < 0 || unpaired > nel || (nel + unpaired) % 2 != 0)
      throw std::invalid_argument("charge and multiplicity do not fit the number of electrons");
    nalpha = (nel + unpaired) / 2;
    nbeta = nel - nalpha;
    fock.reset();  // holds the nuclear repulsion and refers to H
    h_threshold = opt.integral_threshold;
    for (std::size_t i = 0; i < mol.atoms.size(); ++i) {
      for (double x : mol.atoms[i].position)
        if (!std::isfinite(x)) throw std::invalid_argument("atom " + std::to_string(i) + " has a non-finite coordinate");
      for (std::size_t j = 0; j < i; ++j) {
        double r2 = 0;
        for (int k = 0; k < 3; ++k) r2 += std::pow(mol.atoms[i].position[k] - mol.atoms[j].position[k], 2);
        if (r2 < 1e-12) throw std::invalid_argument("atoms " + std::to_string(j) + " and " + std::to_string(i) + " coincide");
      }
    }
    std::vector<bite::PointCharge> nuclei;
    for (std::size_t i = 0; i < mol.atoms.size(); ++i) nuclei.push_back({mol.z_eff(i), mol.atoms[i].position});
    const TimerScope scope(timers);
    Timer tm("one_electron");
    OneElectron oe = one_electron(basis, nuclei, opt);
    S = std::move(oe.S);
    H = std::move(oe.T);
    la::axpy(H, 1.0, oe.V);
    if (!ecp.empty()) {
      Timer te("ecp");
      bite::ExecOptions e;
      e.nthreads = opt.threads;
      Matrix U(basis.nbf(), basis.nbf());
      U.a = bite::ecp(basis, ecp, e);
      la::axpy(H, 1.0, U);
    }
  }

  Result run();
};

Result SCF::Impl::run() {
  const TimerScope scope(timers);
  validate(opt);
  if (opt.integral_threshold != h_threshold) init();
  const bool uhf = opt.reference == Reference::Unrestricted;
  if (!uhf && nalpha != nbeta) throw std::invalid_argument("RHF needs a closed shell, use Reference::Unrestricted");
  if (opt.guess == Guess::Read && !start) throw std::invalid_argument("Guess::Read: no wavefunction, call SCF::set_guess");
  const int ns = uhf ? 2 : 1, nocc[2] = {nalpha, nbeta};
  const std::size_t n = basis.nbf();
  const Matrix X = la::orthogonalizer(S, opt.linear_dependence);
  if (X.cols < (std::size_t)nalpha) throw std::runtime_error("fewer orbitals than electrons");
  if (!fock || fock_key != model_key()) {
    fock.reset();  // free the old integrals before the new ones are made
    fock = std::make_unique<FockModel>(mol, basis, aux ? &*aux : nullptr, opt, H, terms, uhf);
    fock_key = model_key();
  }
  FockModel& model = *fock;
  const int builds0 = model.builds, responses0 = model.responses;
  for (const Term& t : terms) t.p->strength_changed(t.strength);

  std::vector<Matrix> D(ns), C(ns), F(ns);
  std::vector<std::vector<double>> eps(ns);

  auto diagonalise = [&](int s, const Matrix& Fs, double shift) {
    Timer tm("fock_diag");
    Matrix Fl = Fs;
    if (shift != 0.0) {  // raise the virtual space: S (1 - D S) = S - S D S
      const Matrix SD = la::gemm(S, false, D[s], false);
      la::axpy(Fl, shift, S);
      la::axpy(Fl, -shift, la::gemm(SD, false, S, false));
    }
    la::solve_fock(Fl, X, eps[s], C[s]);
    for (std::size_t i = nocc[s]; shift != 0.0 && i < eps[s].size(); ++i) eps[s][i] -= shift;
  };
  // TRAH rotates the whole orbital set, which must be S-orthonormal (a scan's extrapolated guess is not)
  auto full_orbitals = [&](int s) {
    if (C[s].cols == X.cols) C[s] = orthonormalise(C[s], S);
    else diagonalise(s, F[s], 0.0);
    D[s] = occupied_density(C[s], nocc[s]);
  };

  bool second = opt.second_order == SecondOrder::On;
  const bool started = bool(start);
  if (start && opt.second_order == SecondOrder::Auto && opt.warm_start_second_order) {
    second = true;  // needs all orbitals; a guess without the virtuals starts under DIIS
    for (int s = 0; s < ns; ++s) second = second && (start->C[s].size() ? start->C[s] : start->C[0]).cols == X.cols;
  }
  bool used_second = second, warm = second && opt.second_order == SecondOrder::Auto;
  if (start) {
    for (int s = 0; s < ns; ++s) {
      const Matrix& Cg = start->C[s].size() ? start->C[s] : start->C[0];
      if (Cg.rows != n || Cg.cols < (std::size_t)nocc[s]) throw std::invalid_argument("set_guess: orbitals do not fit");
      C[s] = Cg;
      eps[s] = start->eps[s].size() ? start->eps[s] : start->eps[0];
      D[s] = occupied_density(C[s], nocc[s]);
      if (second && Cg.cols != X.cols) throw std::invalid_argument("set_guess: second-order SCF needs all orbitals");
      if (second) full_orbitals(s);
    }
  } else {
    Timer tm("guess");  // includes the guess Fock build; its jk_build, xc, ... are timed inside as well
    if (opt.guess == Guess::SAD) {
      std::vector<int> fallback;
      const Matrix Dt = sad_density(mol, basis, opt, ecp, &fallback);
      for (int a : fallback)
        if (opt.verbosity >= 1) std::printf("     SAD: atom %d (Z = %d) did not converge, core-Hamiltonian density for it\n", a, mol.atoms[a].Z);
      for (int s = 0; s < ns; ++s) {
        D[s] = Dt;
        for (double& v : D[s].a) v *= 0.5;
      }
    } else if (opt.guess == Guess::SmallBasis)
      D = small_basis_density(mol, basis, S, X, opt, ecp, guess_basis ? &*guess_basis : nullptr);
    if (opt.guess == Guess::Core) F.assign(ns, H);
    else model.build(D, true, F, nullptr, false);
    const std::vector<Matrix> Fg = F;
    for (int s = 0; s < ns; ++s) {
      diagonalise(s, Fg[s], 0.0);
      D[s] = occupied_density(C[s], nocc[s]);
    }
  }

  // the micro-iterations stop at a residual below the gradient AND commutator thresholds: a coarser Newton step
  // leaves the commutator creeping to its threshold one diagonal step per Fock build
  Trah trah(model, std::vector<int>(nocc, nocc + ns), std::min(opt.convergence.gradient, opt.convergence.commutator), &S);
  trah.recall(std::move(trah_memory));
  Diis diis(opt.diis_size);
  const Convergence& c = opt.convergence;
  const bool dynamic = opt.damping == 0 && opt.second_order != SecondOrder::On;
  const double inf = std::numeric_limits<double>::infinity();
  double Eprev = 0, bestE = inf, patience_comm = inf, min_comm = inf, alpha = 0;
  int patience_it = 1;
  std::vector<Matrix> Dprev, dDprev, bestC;
  Result r;
  int it = 1;
  bool d_from_c = true;  // D[s] = occupied_density(C[s]) (false after a damped step)
  for (;; ++it) {
    const bool full = second || !opt.incremental_fock || it == 1 || (it - 1) % opt.full_rebuild_every == 0;
    std::vector<Matrix> Co;
    for (int s = 0; s < ns && d_from_c; ++s) Co.push_back(occupied(C[s], nocc[s]));
    const double E = model.build(D, full, F, &r.components, true, d_from_c ? &Co : nullptr);

    // commutator FDS - SDF in the orthogonal basis (concatenated over spins), and max occupied-virtual Fock element
    std::vector<double> fvec, dvec, evec;
    double comm = 0, grad = 0;
    std::optional<Timer> tcomm(std::in_place, "commutator");
    for (int s = 0; s < ns; ++s) {
      const Matrix FDS = la::gemm(la::gemm(F[s], false, D[s], false), false, S, false);
      Matrix err = FDS;
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) err(i, j) -= FDS(j, i);
      err = la::gemm(la::gemm(X, true, err, false), false, X, false);
      comm = std::max(comm, la::maxabs(err));
      evec.insert(evec.end(), err.a.begin(), err.a.end());
      fvec.insert(fvec.end(), F[s].a.begin(), F[s].a.end());
      dvec.insert(dvec.end(), D[s].a.begin(), D[s].a.end());
      const Matrix M = la::gemm(la::gemm(C[s], true, F[s], false), false, C[s], false);
      for (int i = 0; i < nocc[s]; ++i)
        for (std::size_t a = nocc[s]; a < M.cols; ++a) grad = std::max(grad, std::abs(M(i, a)));
    }
    tcomm.reset();
    // density change: under DIIS from the previous iteration, under second order the step still to come
    // (NoSpherA2: the last rotation says nothing about how far the density is from converged)
    std::vector<Matrix> dD(ns);
    double drms = 1, dmax = 1;
    if (second || !Dprev.empty()) {
      std::optional<Timer> tprev;
      if (second) tprev.emplace("second_order");
      const std::vector<Matrix> Dn = second ? trah.preview(C, F) : D;
      double sq = 0;
      dmax = 0;
      for (int s = 0; s < ns; ++s) {
        dD[s] = second ? Dn[s] : D[s];
        la::axpy(dD[s], -1.0, second ? D[s] : Dprev[s]);
        for (double d : dD[s].a) sq += d * d, dmax = std::max(dmax, std::abs(d));
      }
      drms = std::sqrt(sq / (double(ns) * n * n));
    }
    const double dE = E - Eprev;
    if (opt.verbosity >= 1) std::printf("%4d %18.10f %12.3e %12.3e%s\n", it, E, dE, comm, second ? "  2nd" : "");
    if (on_iteration) on_iteration({it, E, dE, comm, second, model.term_energies});

    r.converged = it > 1 && std::abs(dE) < c.energy && comm < c.commutator && grad < c.gradient &&
                  drms < c.density_rms && dmax < c.density_max;
    r.energy = E;
    if (r.converged || it >= opt.max_iterations) break;
    Eprev = E;

    // a warm start went to second order on trust: a perturbation without response() leaves its model Hessian wrong
    // and the steps cycle at the noise, so it gets the DIIS patience and hands over to DIIS like DIIS does to it
    if (warm) {
      if (comm < 0.5 * patience_comm) patience_comm = comm, patience_it = it;
      if (it - patience_it >= kPatience) {
        if (opt.verbosity >= 1) std::printf("     commutator not halved under second order from the warm start: DIIS\n");
        second = warm = false;
        patience_comm = comm, patience_it = it;
        diis.clear();
      }
    }
    if (second) {
      std::optional<Timer> tso(std::in_place, "second_order");
      const Trah::Outcome o = trah.step(E, C, D, F);
      tso.reset();
      if (o == Trah::Outcome::GiveUp) {
        if (opt.verbosity >= 1) std::printf("     second order: no decrease at the smallest trust radius, back to DIIS\n");
        second = warm = false;
        bestE = min_comm = inf, patience_comm = comm, patience_it = it;
        diis.clear();
      }
      for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
      d_from_c = true;
      Dprev.clear(), dDprev.clear();
      continue;
    }

    // DIIS: is the run stuck or lost (SecondOrder::Auto, or On after a fall-back)?
    bool oscillating = false;
    if (!dDprev.empty() && !dDprev[0].a.empty() && !dD[0].a.empty()) {
      double d01 = 0, n0 = 0, n1 = 0;
      for (int s = 0; s < ns; ++s)
        for (std::size_t k = 0; k < n * n; ++k)
          d01 += dD[s].a[k] * dDprev[s].a[k], n0 += dDprev[s].a[k] * dDprev[s].a[k], n1 += dD[s].a[k] * dD[s].a[k];
      oscillating = d01 < 0 && n1 >= n0;
    }
    if (E < bestE) bestE = E, bestC = C;
    min_comm = std::min(min_comm, comm);
    if (comm < 0.5 * patience_comm) patience_comm = comm, patience_it = it;
    if (opt.second_order != SecondOrder::Off) {
      const bool stuck = it - patience_it >= kPatience;
      const bool lost = E > bestE + kLostRise || (min_comm < kQuadraticRegion && E > bestE + kQuadraticRise);
      if (stuck || lost) {
        if (opt.verbosity >= 1)
          std::printf("     %s: second-order steps from the %s orbitals\n", stuck ? "commutator not halved" : "energy rose",
                      E > bestE + 1e-8 ? "best" : "current");
        if (E > bestE + 1e-8) C = bestC;  // NoSpherA2's rescue: from the lowest energy of the run
        for (int s = 0; s < ns; ++s) full_orbitals(s);
        d_from_c = true;
        second = used_second = true;
        trah.reset();
        diis.clear();
        alpha = 0;
        continue;
      }
    }
    // Dynamic damping: on when the energy rises or the density sloshes (each repeat halves the undamped share, as
    // NoSpherA2's rescue does), halved by every iteration that lowers the energy, off once |dE| is near the energy
    // threshold. NoSpherA2 eases it only when |dE| has fallen tenfold: measured here, that kept a 0.5 damping on
    // for the whole run after the usual rise of the second iteration and doubled the DFT iteration counts.
    if (dynamic && it > 1) {
      const double adE = std::abs(dE);
      if ((dE > kDampRise || oscillating) && adE > 10 * c.energy) alpha = alpha == 0 ? 0.5 : std::min(0.9, 1 - 0.5 * (1 - alpha));
      else if (dE < 0) alpha = alpha < 0.2 ? 0 : 0.5 * alpha;
      if (adE < 10 * c.energy) alpha = 0;
    }
    Dprev = D;
    dDprev = dD;

    std::optional<Timer> tdiis(std::in_place, "diis");
    diis.push(std::move(fvec), std::move(dvec), std::move(evec));
    const std::vector<double> fx = opt.adiis && comm > opt.adiis_threshold ? diis.adiis() : diis.cdiis();
    tdiis.reset();
    const double damp = opt.damping > 0 ? opt.damping : alpha;
    d_from_c = damp == 0;
    std::vector<Matrix> Dn(ns);
    for (int s = 0; s < ns; ++s) {
      Matrix Fs(n, n);
      std::copy(fx.begin() + s * n * n, fx.begin() + (s + 1) * n * n, Fs.a.begin());
      diagonalise(s, Fs, opt.level_shift);
      Dn[s] = occupied_density(C[s], nocc[s]);
    }
    // A one-vector DIIS history makes this a bare Roothaan step, whose length nothing controls: for a small gap it
    // overshoots far (alanine zwitterion PBE/def2-SVP: 1.1 eV gap at the guess-derived density, E rises 8.6 Eh
    // along the full step, the minimum lies at 0.07 of it). Take the minimum of E's second-order model along the
    // step instead (optimal damping, Cances & Le Bris 2000): one response build, exact for HF.
    if (diis.size() == 1 && damp == 0) {
      std::vector<Matrix> step = Dn, dF;
      for (int s = 0; s < ns; ++s) la::axpy(step[s], -1.0, D[s]);
      model.response(D, step, dF);
      double slope = 0, curv = 0;
      for (int s = 0; s < ns; ++s) slope += (uhf ? 1 : 2) * la::dot(F[s], step[s]), curv += (uhf ? 1 : 2) * la::dot(dF[s], step[s]);
      const double lambda = slope < 0 && curv > 0 ? std::min(1.0, -slope / curv) : 1.0;
      if (opt.verbosity >= 1 && lambda < 1) std::printf("     first step: %.3f of the Roothaan step\n", lambda);
      for (int s = 0; lambda < 1 && s < ns; ++s) Dn[s] = D[s], la::axpy(Dn[s], lambda, step[s]);
      if (lambda < 1) d_from_c = false;  // a mixed density is not C_occ C_occ^T: builders must take D
    }
    for (int s = 0; s < ns; ++s) {
      if (damp > 0) {
        for (double& v : Dn[s].a) v *= 1.0 - damp;
        la::axpy(Dn[s], damp, D[s]);
      }
      D[s] = std::move(Dn[s]);
    }
  }
  r.iterations = it;
  if (opt.verbosity >= 2) print_timers(timers);
  if (second)  // rotated orbitals are not canonical
    for (int s = 0; s < ns; ++s) canonicalise(C[s], F[s], nocc[s], eps[s]);
  // stability of a second-order solution within its own parametrisation (RHF->RHF, UHF->UHF): a negative lowest
  // eigenvalue marks a saddle point
  if (r.converged && used_second && (!started || opt.warm_start_eigenvalue_check)) {
    Timer tso("second_order");
    trah.set_reference(C, D, F);
    r.lowest_hessian_eigenvalue = trah.lowest_eigenvalue();
  }
  trah_memory = trah.memory();
  r.fock_builds = model.builds - builds0;
  r.response_builds = model.responses - responses0;

  Wavefunction& wf = r.wfn;
  wf.nbf = n;
  wf.nmo = X.cols;
  wf.nalpha = nalpha;
  wf.nbeta = nbeta;
  wf.unrestricted = uhf;
  for (int s = 0; s < ns; ++s) wf.C[s] = C[s], wf.eps[s] = eps[s], wf.D[s] = D[s], wf.F[s] = F[s];
  start = wf;
  return r;
}

SCF::SCF(Molecule mol, bite::Basis basis, Options options)
    : impl_(std::make_unique<Impl>(std::move(mol), std::move(basis), std::move(options))) {}
SCF::~SCF() = default;
SCF::SCF(SCF&&) noexcept = default;
SCF& SCF::operator=(SCF&&) noexcept = default;

Options& SCF::options() { return impl_->opt; }
void SCF::set_aux_basis(bite::Basis aux) {
  impl_->fock.reset();  // its RI builder refers to the old auxiliary basis
  impl_->aux = std::move(aux);
}
void SCF::set_guess_basis(bite::Basis guess_basis) { impl_->guess_basis = std::move(guess_basis); }
void SCF::set_iteration_callback(std::function<void(const IterationInfo&)> f) { impl_->on_iteration = std::move(f); }
void SCF::set_ecp(std::vector<bite::EcpCenter> centers) { impl_->set_ecp(std::move(centers)); }
const std::vector<bite::EcpCenter>& SCF::ecp() const { return impl_->ecp; }
void SCF::set_guess(const Wavefunction& wfn) {
  // a wavefunction of another basis (e.g. after a geometry or basis change) is refused here, not in run()
  const std::size_t n = impl_->basis.nbf();
  for (int s = 0; s < (wfn.unrestricted ? 2 : 1); ++s) {
    const Matrix& C = wfn.C[s];
    if (C.rows != n || C.a.size() != C.rows * C.cols || C.cols < (std::size_t)(s ? impl_->nbeta : impl_->nalpha))
      throw std::invalid_argument("set_guess: orbitals have " + std::to_string(C.rows) + " x " + std::to_string(C.cols) +
                                  " coefficients, this SCF has nbf = " + std::to_string(n) + " and needs at least " +
                                  std::to_string(s ? impl_->nbeta : impl_->nalpha) + " orbitals");
  }
  impl_->start = wfn;
}
std::size_t SCF::add_perturbation(std::shared_ptr<Perturbation> p, double strength) {
  p->strength_changed(strength);
  impl_->terms.push_back({std::move(p), strength});
  return impl_->terms.size() - 1;
}
void SCF::set_strength(std::size_t i, double strength) {
  Term& t = impl_->terms.at(i);
  t.strength = strength;
  t.p->strength_changed(strength);
}
double SCF::strength(std::size_t i) const { return impl_->terms.at(i).strength; }
Result SCF::run() {
  Result r = impl_->run();
  last_timers() = impl_->timers;  // copy for scf_last_timers(); the public header stays unchanged
  return r;
}
const TimerTable& scf_last_timers() { return last_timers(); }
const Molecule& SCF::molecule() const { return impl_->mol; }
const bite::Basis& SCF::basis() const { return impl_->basis; }
const Matrix& SCF::overlap() const { return impl_->S; }
const Matrix& SCF::core_hamiltonian() const { return impl_->H; }

}  // namespace dusk
