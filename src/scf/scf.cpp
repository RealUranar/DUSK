#include "dusk/scf.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <tuple>
#include <utility>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>

#include "core/linalg.hpp"
#include "guess/sad.hpp"
#include "guess/small_basis.hpp"
#include "scf/diis.hpp"
#include "scf/fock.hpp"
#include "scf/gradient.hpp"
#include "integrals/jk_builders.hpp"
#include "scf/rohf.hpp"
#include "scf/soscf.hpp"
#include "scf/timers.hpp"
#include "scf/trah.hpp"

namespace dusk {
namespace {

// SecondOrder::Auto hands over to TRAH when DIIS has not halved the commutator in kPatience iterations, or when the
// energy is lost: kLostRise above the lowest energy of the run (NoSpherA2's rescue_rise_), or kQuadraticRise above
// it once the commutator has been below kQuadraticRegion, where a converging DIIS no longer climbs.
constexpr double kNearDependence = 1e-6;  // smallest kept overlap eigenvalue below which near_linear_dependence is set
// below it the density-change criteria are judged in the orthonormal basis: at s_kept = 1.4e-6 (two-centre test basis,
// threshold 1e-6) the AO measure still stalled at 8e-6 rms with E and the commutator converged. Of the fast tests only
// "input: per-atom shells" (water, 1.2e-5) lies between 1e-6 and 1e-4: same energy and iteration count with either measure
constexpr double kOrthonormalDensity = 1e-4;
constexpr int kPatience = 10;
constexpr double kLostRise = 1.0, kQuadraticRise = 1e-4, kQuadraticRegion = 1e-2;
// dynamic damping starts on an energy rise of more than this, or on a density change that reverses without shrinking
constexpr double kDampRise = 1e-4;
// the first step's line model, meta-GGA only: XC curvature as the secant over D +- this fraction of the Roothaan step
// (about where the minimum lies: 0.07-0.09 of the step for alanine PBE and r2SCAN)
constexpr double kStepSecant = 0.1;
// NoSpherA2's SCF_solver: the energy rise a Fock build's noise explains (occ::qm::SecondOrderSettings::noise); the
// stability analysis (response builds at most, saddle points followed per run); TRAH -> DIIS hand-offs without a lower
// energy or a halved gradient that end the run; SOSCF entries per run; the hand-over commutator of check_hessian
constexpr double kNoise = 1e-8;
constexpr int kStabilityProducts = 40, kStabilityFollows = 2, kStallHandoffs = 2, kSoscfEntries = 3;
// the residual at which the stability analysis accepts its lowest Ritz pair. A converged Ritz pair need not be the
// lowest: at the broken-symmetry UHF saddle of singlet O2 (def2-SVP, -149.4616539674) a residual of 1e-3 accepted the
// zero mode of the rotation about the bond (-3.7e-7, residual 5.4e-4) and missed the eigenvalue -0.073; at 1e-5 the
// search goes on and finds it (13 to 16 response builds instead of 7 to 12)
constexpr double kStabilityResidual = 1e-5;
constexpr double kCheckHessianStart = 1e-2;
// The resolution of the total energy, in units of the rounding of |E| (machine epsilon * |E|): E is a sum of terms of
// ~|E| each, and J/K and the dot products round in a thread-dependent order. Measured (#38, alanine RHF/def2-SVP,
// |E| = 321.6 Eh, 2 threads): with the density converged (commutator 1e-13) |dE| still scattered up to 2.0e-11 Eh
// (280 of these units) between iterations; this resolution is 7.1e-11 Eh there.
constexpr double kEnergyResolutionUlps = 1000;
// The noise floor of a model term (NoSpherA2's XCW criterion, SuperSugar def2-SVP at lambda 0.67): under second order
// the target quantity scattered by +-3e-7 Eh between iterations with steps predicted to gain 1e-11, and commutator,
// gradient and largest density change stayed at 1.2-1.6 times their thresholds for 100 iterations. A run whose worst
// criterion stays within kFloorFactor of its threshold for kFloorIterations such iterations, with the energy rising beyond
// ten times the predicted change at least twice there (a step without noise misses its prediction by less), stops there
constexpr int kFloorIterations = 4;
constexpr double kFloorFactor = 10;

// Result::run_stamp: a process-wide counter, so that no two run() calls of any SCF objects share a stamp
std::uint64_t next_run_stamp() {
  static std::atomic<std::uint64_t> counter{0};
  return ++counter;
}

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

// Natural orbitals of the density D (S D S c = n S c through X, by decreasing occupation): with the first nocc of them
// occupied, the idempotent density closest to a damped D (NoSpherA2's natural_orbitals); the caller makes them
// semicanonical, so that their Fock diagonal preconditions the rotations
Matrix natural_orbitals(const Matrix& D, const Matrix& S, const Matrix& X) {
  const Matrix SX = la::gemm(S, false, X, false);
  std::vector<double> w;
  const Matrix V = la::eigh(la::gemm(la::gemm(SX, true, D, false), false, SX, false), w);
  Matrix Vr(V.rows, V.cols);
  for (std::size_t i = 0; i < V.rows; ++i)
    for (std::size_t j = 0; j < V.cols; ++j) Vr(i, j) = V(i, V.cols - 1 - j);
  return la::gemm(X, false, Vr, false);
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
  if (!(o.soscf_start > 0)) bad("soscf_start must be > 0");
  if (!(o.second_order_start >= 0)) bad("second_order_start must be >= 0");
  if (o.rescues < 0) bad("rescues must be >= 0");
  if (!(o.level_shift_off >= 0)) bad("level_shift_off must be >= 0");
  if (!(o.damping_off >= 0)) bad("damping_off must be >= 0");
  if (!(o.full_rebuild_drop == 0 || o.full_rebuild_drop > 1)) bad("full_rebuild_drop must be 0 (off) or > 1");
  if (!std::isfinite(o.broken_symmetry)) bad("broken_symmetry must be finite");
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
  std::optional<bite::Basis> aux, hessian_aux, guess_basis;
  std::function<void(const IterationInfo&)> on_iteration;
  JKCallback jk_hook;  // SCF::set_jk_builder; the FockModel is made with it, set_jk_builder drops the model
  Trah::Memory trah_memory;  // the preconditioner's J/K part of the Hessian, carried to the next run of a scan
  // Result::run_stamp of the last run() that returned (0: none, or the last run() threw), and the perturbation
  // strengths it ran with; SCF::gradient compares both
  std::uint64_t run_stamp = 0;
  std::vector<double> run_strengths;

  std::vector<bite::EcpCenter> ecp;
  // Kept across run(): the J/K builders and XC grid (in the FockModel), rebuilt when the options they were made for
  // change; S and H, recomputed when the integral threshold changes. set_aux_basis and set_ecp drop the model.
  using ModelKey = std::tuple<std::string, Reference, JKMethod, double, double, std::string, int, int, int, bool, bool, int,
                              std::string, Spill>;
  std::unique_ptr<FockModel> fock;
  ModelKey fock_key;
  double h_threshold = 0;
  ModelKey model_key() const {
    return {opt.method, opt.reference, opt.jk, opt.integral_threshold, opt.memory_mb, opt.eri_file, opt.grid_level, opt.grid_radial_points,
            opt.threads, opt.ri_single_precision, opt.hessian_df, opt.nl_grid_level, opt.scratch_dir, opt.spill};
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
    run_stamp = 0;  // H or z_eff (set_ecp) changed: no earlier Result fits any more (source_gradient checks only the stamp)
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
  run_stamp = 0;  // a run() that throws leaves no Result that SCF::gradient accepts
  validate(opt);
  if (opt.integral_threshold != h_threshold) init();
  if (opt.hessian_df && !hessian_aux) throw std::invalid_argument("Options::hessian_df needs an auxiliary basis: call SCF::set_hessian_aux_basis");
  // ROHF: WARNING - HIGHLY EXPERIMENTAL, DO NOT USE YET; read the warning at the top of src/scf/rohf.hpp before
  // touching any rohf branch. Held as an unrestricted wavefunction whose spin blocks carry the same orbitals.
  const bool rohf = opt.reference == Reference::RestrictedOpen;
  const bool uhf = opt.reference != Reference::Restricted;
  if (!uhf && nalpha != nbeta) throw std::invalid_argument("RHF needs a closed shell, use Reference::Unrestricted");
  if (opt.guess == Guess::Read && !start) throw std::invalid_argument("Guess::Read: no wavefunction, call SCF::set_guess");
  const int ns = uhf ? 2 : 1, nocc[2] = {nalpha, nbeta};
  const std::size_t n = basis.nbf();
  double s_kept = 0;
  const Matrix X = la::orthogonalizer(S, opt.linear_dependence, &s_kept);
  const bool near_dep = s_kept < kNearDependence;  // see Result::near_linear_dependence
  // P = X^T S D S X: the AO density amplifies rounding noise along overlap eigenvectors of eigenvalue s by 1/s, and
  // with s ~ 1e-7 its change never fell below 1e-4 (rms) although P, E and the commutator had converged (#18)
  const bool ortho_dP = s_kept < kOrthonormalDensity;
  const Matrix SX = ortho_dP ? la::gemm(S, false, X, false) : Matrix();
  if (near_dep && opt.verbosity >= 1)
    std::printf("     warning: the overlap matrix is nearly singular (smallest kept eigenvalue %.1e): density changes are judged in the orthonormal basis, rounding noise in E and the commutator grows as 1/eigenvalue\n", s_kept);
  if (X.cols < (std::size_t)nalpha) throw std::runtime_error("fewer orbitals than electrons");
  if (!fock || fock_key != model_key()) {
    fock.reset();  // free the old integrals before the new ones are made
    fock = std::make_unique<FockModel>(mol, basis, aux ? &*aux : nullptr, opt, H, terms, uhf, jk_hook,
                                       hessian_aux ? &*hessian_aux : nullptr);
    fock_key = model_key();
  }
  FockModel& model = *fock;
  const int builds0 = model.builds, responses0 = model.responses, responses_df0 = model.responses_df;
  for (const Term& t : terms) t.p->strength_changed(t.strength);

  std::vector<Matrix> D(ns), C(ns), F(ns);
  std::vector<std::vector<double>> eps(ns);

  auto diagonalise = [&](int s, const Matrix& Fs, double shift) {
    Timer tm("fock_diag");
    Matrix Fl = Fs;
    if (shift != 0.0) {
      // raise the virtual space: S - S P S, P = C_occ C_occ^T of the orbitals of the last diagonalisation (NoSpherA2:
      // S C_v C_v^T S). The density D can be a damped mix, not idempotent; S - S D S then also shifts part of the occupied
      // space and slows the convergence
      const bool own = C[s].rows == n && C[s].cols >= (std::size_t)nocc[s] && nocc[s] > 0;
      const Matrix SD = la::gemm(S, false, own ? occupied_density(C[s], nocc[s]) : D[s], false);
      la::axpy(Fl, shift, S);
      la::axpy(Fl, -shift, la::gemm(SD, false, S, false));
    }
    la::solve_fock(Fl, X, eps[s], C[s]);
    for (std::size_t i = nocc[s]; shift != 0.0 && i < eps[s].size(); ++i) eps[s][i] -= shift;
  };
  // ROHF (experimental, see rohf.hpp): F C = S C eps for the effective Fock matrix Fe, the same orbitals in both spin
  // blocks; a level shift raises the virtuals of each spin by half of it (NoSpherA2: both blocks shifted, then their mean)
  auto diagonalise_rohf = [&](const Matrix& Fe, double shift) {
    Timer tm("fock_diag");
    Matrix Fl = Fe;
    for (int s = 0; s < 2 && shift != 0.0; ++s) {
      const Matrix SD = la::gemm(S, false, D[s], false);
      la::axpy(Fl, 0.5 * shift, S);
      la::axpy(Fl, -0.5 * shift, la::gemm(SD, false, S, false));
    }
    la::solve_fock(Fl, X, eps[0], C[0]);
    C[1] = C[0], eps[1] = eps[0];
  };
  auto effective_fock = [&] { return rohf::effective_fock(F, C[0], S, nalpha, nbeta); };
  auto mean_fock = [&](const std::vector<Matrix>& Fs) {
    Matrix Fm = Fs[0];
    la::axpy(Fm, 1.0, Fs[1]);
    for (double& v : Fm.a) v *= 0.5;
    return Fm;
  };
  // C semicanonical in F within the occupied and the virtual block; ROHF: in the mean Fock matrix within c, o, v
  auto semicanonical = [&] {
    if (rohf) {
      rohf::canonicalise(C[0], mean_fock(F), nalpha, nbeta, eps[0]);
      C[1] = C[0], eps[1] = eps[0];
    } else
      for (int s = 0; s < ns; ++s) canonicalise(C[s], F[s], nocc[s], eps[s]);
  };
  // the start of a hand-over to SOSCF or second order: the natural orbitals of the densities Ds, semicanonical in the
  // current F; ROHF: of the total density (occupations 2, 1, 0)
  auto natural_start = [&](const std::vector<Matrix>& Ds) {
    if (rohf) {
      Matrix Dt = Ds[0];
      la::axpy(Dt, 1.0, Ds[1]);
      C[0] = C[1] = natural_orbitals(Dt, S, X);
    } else
      for (int s = 0; s < ns; ++s) C[s] = natural_orbitals(Ds[s], S, X);
    semicanonical();
    for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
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
    for (int s = 0; s < ns; ++s) second = second && (start->C[s].size() && !rohf ? start->C[s] : start->C[0]).cols == X.cols;
  }
  bool used_second = second, warm = second && opt.second_order == SecondOrder::Auto;
  if (start) {
    for (int s = 0; s < ns; ++s) {
      const Matrix& Cg = start->C[s].size() && !rohf ? start->C[s] : start->C[0];  // ROHF: one orbital set
      if (Cg.rows != n || Cg.cols < (std::size_t)nocc[s]) throw std::invalid_argument("set_guess: orbitals do not fit");
      C[s] = Cg;
      eps[s] = start->eps[s].size() && !rohf ? start->eps[s] : start->eps[0];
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
    if (rohf) {  // ROHF (experimental, see rohf.hpp): the orbitals of the mean of the guess Fock matrices
      la::solve_fock(mean_fock(Fg), X, eps[0], C[0]);
      C[1] = C[0], eps[1] = eps[0];
    }
    for (int s = 0; s < ns; ++s) {
      if (!rohf) diagonalise(s, Fg[s], 0.0);
      D[s] = occupied_density(C[s], nocc[s]);
    }
    if (uhf && !rohf && opt.broken_symmetry != 0 && nalpha == nbeta && nalpha > 0 && C[0].cols > (std::size_t)nalpha) {
      // ORCA's GuessMix (NoSpherA2's broken_symmetry): the alpha HOMO and LUMO rotated, the beta orbitals left
      const double t = opt.broken_symmetry * 3.14159265358979323846 / 180, ct = std::cos(t), st = std::sin(t);
      const std::size_t h = nalpha - 1;
      for (std::size_t i = 0; i < n; ++i) {
        const double a = C[0](i, h), b = C[0](i, h + 1);
        C[0](i, h) = ct * a + st * b, C[0](i, h + 1) = -st * a + ct * b;
      }
      D[0] = occupied_density(C[0], nocc[0]);
      if (opt.verbosity >= 1) std::printf("     broken-symmetry guess: alpha HOMO and LUMO rotated by %.1f degrees\n", opt.broken_symmetry);
    }
  }

  // the micro-iterations stop at a residual below the gradient AND commutator thresholds: a coarser Newton step
  // leaves the commutator creeping to its threshold one diagonal step per Fock build
  Trah trah(model, std::vector<int>(nocc, nocc + ns), std::min(opt.convergence.gradient, opt.convergence.commutator), &S, rohf);
  trah.recall(std::move(trah_memory));
  Soscf qn(trah);
  Diis diis(opt.diis_size);
  const Convergence& c = opt.convergence;
  const bool dynamic = opt.damping == 0 && opt.second_order != SecondOrder::On;
  const double inf = std::numeric_limits<double>::infinity();
  auto noise = [](double E) { return std::max(kNoise, 1e-10 * std::abs(E)); };
  double Eprev = 0, bestE = inf, patience_comm = inf, min_comm = inf, alpha = 0, comm_last = 0, next_full = 0;
  int patience_it = 1;
  std::vector<Matrix> Dprev, dDprev, bestC, bestD;
  Result r;
  r.smallest_overlap_eigenvalue = s_kept, r.near_linear_dependence = near_dep;
  int it = 1;
  bool d_from_c = true;  // D[s] = occupied_density(C[s]) (false after a damped step)
  // NoSpherA2's ladder DIIS < SOSCF < TRAH and its safeguards. cold: no orbitals to start from (rescues allowed);
  // canonical: C diagonalises F (after a confirmation iteration)
  bool soscf_on = false, cold = !started, canonical = false, checked = false;
  int soscf_entries = 0, stalled = 0;
  double handoff_E = inf, handoff_g = inf;
  // the density the perturbations last saw when it is not D (after a confirmation iteration): Perturbation::response()
  // is promised it, so it is the reference density of every Hessian taken afterwards
  std::vector<Matrix> Deval;
  bool diis_ran = false;    // an iteration took the DIIS branch: level_shift, damping and the DIIS options were used
  bool newton_ran = false;  // an iteration took a second-order or SOSCF step
  bool qn_gave_up = false;  // SOSCF gave up: the next DIIS iteration does not hand back to it (NoSpherA2)
  // the stabilisers of this run: the options, raised by a rescue, each off for good below its commutator threshold
  double shift = opt.level_shift, fixed_damp = opt.damping, shift_off = opt.level_shift_off, damp_off = opt.damping_off;
  double ease_ref = -1;  // |dE| at the last easing of a fixed damping (damping_eases), < 0 before the first
  const bool to_second = opt.second_order != SecondOrder::Off;

  // An energy threshold below the resolution of E (Convergence::energy) cannot be met except by chance (#38): with the
  // other four criteria met, |dE| at or below the resolution counts as met; r.energy_resolution_limited says so
  auto resolution = [](double E) { return kEnergyResolutionUlps * std::numeric_limits<double>::epsilon() * std::abs(E); };
  auto passes = [&](const Criteria& q, double E) {
    const bool rest = q.commutator < c.commutator && q.gradient < c.gradient && q.density_rms < c.density_rms &&
                      q.density_max < c.density_max;
    if (!rest) return false;
    if (q.energy < c.energy) return r.energy_resolution_limited = false, true;
    const double res = resolution(E);
    return r.energy_resolution_limited = c.energy < res && q.energy <= res;
  };
  // at the noise floor: the energy met, the other four within kFloorFactor of their thresholds
  auto near = [&](const Criteria& q) {
    const double w = std::max({q.commutator / c.commutator, q.gradient / c.gradient, q.density_rms / c.density_rms,
                               q.density_max / c.density_max});
    return q.energy < c.energy && w < kFloorFactor ? w : inf;
  };
  double floor_worst = inf;
  int floor_count = 0, floor_rises = 0;
  // commutator FDS - SDF (orthogonal basis, or AO basis with commutator_ao) with its orthogonal-basis DIIS error
  // vector, and the orbital gradient from the occupied-virtual block of C^T F C (largest element, or NoSpherA2's norm)
  auto measure = [&](std::vector<double>* evec, double& comm, double& grad) {
    Timer tm("commutator");
    double gmax = 0, gsq = 0;
    comm = 0;
    const Matrix Fe = rohf ? effective_fock() : Matrix();  // ROHF (experimental): the commutator of Fe with each spin density
    for (int s = 0; s < ns; ++s) {
      const Matrix FDS = la::gemm(la::gemm(rohf ? Fe : F[s], false, D[s], false), false, S, false);
      Matrix err = FDS;
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) err(i, j) -= FDS(j, i);
      if (c.commutator_ao) comm = std::max(comm, la::maxabs(err));
      if (evec || !c.commutator_ao) {
        err = la::gemm(la::gemm(X, true, err, false), false, X, false);
        if (!c.commutator_ao) comm = std::max(comm, la::maxabs(err));
        if (evec) evec->insert(evec->end(), err.a.begin(), err.a.end());
      }
      if (rohf) continue;
      const Matrix M = la::gemm(la::gemm(C[s], true, F[s], false), false, C[s], false);
      double gs = 0;
      for (int i = 0; i < nocc[s]; ++i)
        for (std::size_t a = nocc[s]; a < M.cols; ++a) gmax = std::max(gmax, std::abs(M(i, a))), gs += M(i, a) * M(i, a);
      gsq += uhf ? gs : 4 * gs;
    }
    if (rohf)  // NoSpherA2: half the ROHF parameter gradient (P^T of the unrestricted one)
      for (double g : trah.gradient(C, F)) gmax = std::max(gmax, 0.5 * std::abs(g)), gsq += 0.25 * g * g;
    grad = c.gradient_norm ? std::sqrt(gsq) : gmax;
  };
  auto density_change = [&](const std::vector<Matrix>& Da, const std::vector<Matrix>& Db, double& drms, double& dmax,
                            std::vector<Matrix>* dD) {
    double sq = 0;
    dmax = 0;
    for (int s = 0; s < ns; ++s) {
      Matrix d = Da[s];
      la::axpy(d, -1.0, Db[s]);
      if (ortho_dP) d = la::gemm(la::gemm(SX, true, d, false), false, SX, false);
      for (double v : d.a) sq += v * v, dmax = std::max(dmax, std::abs(v));
      if (dD) (*dD)[s] = std::move(d);
    }
    drms = std::sqrt(sq / (double(ns) * (ortho_dP ? X.cols * X.cols : n * n)));
  };
  // the run goes on from C as from a warm start: second order unless it is off (NoSpherA2 after a confirmation iteration
  // that did not hold, or a saddle point followed)
  auto restart_warm = [&] {
    trah.reset(), qn.reset(), diis.clear();
    soscf_on = cold = false;
    second = used_second = to_second;
    warm = second && opt.second_order == SecondOrder::Auto;
    for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
    d_from_c = true;
    Dprev.clear(), dDprev.clear();
    alpha = 0, bestE = min_comm = patience_comm = inf, patience_it = it;
  };
  // |H v - FD| / |FD| for a random direction v, FD the central difference of the gradient along C exp(+-h v)
  auto hessian_check = [&]() {
    trah.set_reference(C, D, F);
    std::vector<double> v = trah.gradient(C, F);
    if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
    std::mt19937 rng(7);
    std::normal_distribution<double> gauss;
    double nv = 0;
    for (double& x : v) x = gauss(rng), nv += x * x;
    for (double& x : v) x /= std::sqrt(nv);
    const std::vector<double> Hv = trah.hessian_vector(v);
    model.save_terms();
    model.exact_terms = true;
    const double h = 1e-4;
    std::vector<double> g[2];
    for (int k = 0; k < 2; ++k) {
      std::vector<double> hv = v;
      for (double& x : hv) x *= k ? -h : h;
      const std::vector<Matrix> Ck = trah.rotate(C, hv);
      std::vector<Matrix> Dk(ns), Fk;
      for (int s = 0; s < ns; ++s) Dk[s] = occupied_density(Ck[s], nocc[s]);
      model.build(Dk, true, Fk);
      g[k] = trah.gradient(Ck, Fk);
    }
    model.restore_terms();
    // back at C: Perturbation::response() is promised the density of the last evaluate()
    model.build(D, true, F, &r.components);
    double num = 0, den = 0;
    for (std::size_t i = 0; i < v.size(); ++i) {
      const double fd = (g[0][i] - g[1][i]) / (2 * h);
      num += (Hv[i] - fd) * (Hv[i] - fd), den += fd * fd;
    }
    const double err = std::sqrt(num / den);
    if (opt.verbosity >= 1) std::printf("     Hessian check: |Hv - FD| / |FD| = %.2e\n", err);
    return err;
  };

  for (;; ++it) {
    canonical = false;
    Deval.clear();
    model.exact_terms = second;  // DIIS and SOSCF iterations may let a perturbation update from its last evaluation
    const bool full = second || soscf_on || !opt.incremental_fock || it == 1 || (it - 1) % opt.full_rebuild_every == 0 ||
                      (opt.full_rebuild_drop > 0 && comm_last < next_full);
    if (full && opt.full_rebuild_drop > 0) next_full = comm_last / opt.full_rebuild_drop;
    std::vector<Matrix> Co;
    for (int s = 0; s < ns && d_from_c; ++s) Co.push_back(occupied(C[s], nocc[s]));
    double E = model.build(D, full, F, &r.components, true, d_from_c ? &Co : nullptr);

    std::vector<double> fvec, dvec, evec;
    double comm = 0, grad = 0;
    measure(&evec, comm, grad);
    const Matrix Fe = rohf ? effective_fock() : Matrix();  // ROHF (experimental): DIIS extrapolates Fe in both blocks
    for (int s = 0; s < ns; ++s) {
      const Matrix& Fs = rohf ? Fe : F[s];
      fvec.insert(fvec.end(), Fs.a.begin(), Fs.a.end());
      dvec.insert(dvec.end(), D[s].a.begin(), D[s].a.end());
    }
    comm_last = comm;
    // density change: under DIIS and SOSCF from the previous iteration, under second order the step still to come
    // (NoSpherA2: the last rotation says nothing about how far the density is from converged)
    std::vector<Matrix> dD(ns);
    double drms = 1, dmax = 1;
    if (second) {
      Timer tprev("second_order");
      density_change(trah.preview(C, F), D, drms, dmax, &dD);
    } else if (!Dprev.empty())
      density_change(D, Dprev, drms, dmax, &dD);
    const double dE = E - Eprev;
    if (opt.verbosity >= 1) std::printf("%4d %18.10f %12.3e %12.3e%s\n", it, E, dE, comm, second ? "  2nd" : soscf_on ? "  qn" : "");
    if (on_iteration) on_iteration({it, E, dE, comm, second, model.term_energies, grad, soscf_on, false});

    r.criteria = {std::abs(dE), comm, grad, drms, dmax};
    bool converged = it > 1 && passes(r.criteria, E);
    r.noise_floor_limited = false;
    // the noise floor: under second order, steps predicted to gain less than the noise of a Fock build, the worst
    // criterion near its threshold and neither halved nor doubled in kFloorIterations iterations, and the energy rising
    // by ten times the predicted change at least twice there: a step without noise misses its prediction by less
    const double pred = trah.predicted(), fw = second && trah.stepped() && -pred < noise(E) ? near(r.criteria) : inf;
    if (fw == inf || fw < 0.5 * floor_worst || fw > 2 * floor_worst) floor_worst = fw, floor_count = floor_rises = 0;
    else ++floor_count, floor_rises += dE > 10 * std::abs(pred) + resolution(E);
    const bool at_floor = !converged && floor_count >= kFloorIterations && floor_rises >= 2;
    if (at_floor) {
      converged = r.noise_floor_limited = true, r.energy_resolution_limited = false;
      if (opt.verbosity >= 1)
        std::printf("     noise floor: criteria within %.0f of their thresholds for %d steps, the energy rising %d times\n",
                    kFloorFactor, kFloorIterations, floor_rises);
    }
    r.energy = E;
    if (converged && opt.confirm_convergence) {
      // NoSpherA2's confirmation iteration: a full Fock build at the converged density, then F C = S C eps without
      // shift or damping; the orbitals are canonical and every criterion is judged as an iteration from that density
      ++it;
      model.exact_terms = true;
      const double E1 = model.build(D, true, F, &r.components, true, nullptr);
      measure(nullptr, comm, grad);
      const std::vector<Matrix> Dc = D;
      Deval = Dc;
      if (rohf) diagonalise_rohf(effective_fock(), 0.0);
      for (int s = 0; s < ns; ++s) {
        if (!rohf) diagonalise(s, F[s], 0.0);
        D[s] = occupied_density(C[s], nocc[s]);
      }
      density_change(D, Dc, drms, dmax, nullptr);
      r.criteria = {std::abs(E1 - E), comm, grad, drms, dmax};
      const bool met = passes(r.criteria, E1);
      converged = met || (at_floor && near(r.criteria) < inf);
      r.noise_floor_limited = converged && !met;
      if (!met) r.energy_resolution_limited = false;
      if (opt.verbosity >= 1) std::printf("%4d %18.10f %12.3e %12.3e  confirmation%s\n", it, E1, E1 - E, comm, converged ? "" : ", not converged");
      if (on_iteration) on_iteration({it, E1, E1 - E, comm, false, model.term_energies, grad, false, true});
      E = Eprev = r.energy = E1;
      d_from_c = canonical = true;
      if (!converged) {
        if (it >= opt.max_iterations) break;
        if (opt.verbosity >= 1) std::printf("     on from the canonical orbitals of the confirmation iteration\n");
        restart_warm();
        continue;
      }
    }
    if (converged && opt.stability_check) {
      // NoSpherA2's stability_analysis: the lowest eigenpair of the orbital Hessian; a saddle point is followed
      // along its eigenvector to the lowest point found there, and the run goes on from it
      std::optional<Timer> tso(std::in_place, "second_order");
      if (!terms.empty() && !model.exact_terms) {
        // the line search below compares exact evaluations: the baseline must be one too
        model.exact_terms = true;
        E = r.energy = model.build(D, true, F, &r.components);
      }
      trah.set_reference(C, Deval.empty() ? D : Deval, F);
      const Trah::Mode m = trah.lowest_mode(3, kStabilityResidual, kStabilityProducts, true);
      r.lowest_hessian_eigenvalue = m.value;
      const bool saddle = m.value < -1e-4;
      if (opt.verbosity >= 1)
        std::printf("     stability: lowest orbital Hessian eigenvalue %.3e (residual %.1e, %d response builds): %s\n", m.value,
                    m.residual, m.products, saddle ? "a saddle point" : m.residual < kStabilityResidual ? "a minimum" : "no negative eigenvalue found");
      if (saddle && r.stability_follows >= kStabilityFollows) {
        if (opt.verbosity >= 1) std::printf("     saddle point found twice already in this run: not followed again\n");
      } else if (saddle) {
        const std::vector<Matrix> C0 = C;
        model.save_terms();
        model.exact_terms = true;
        double best = E, s_best = 0;
        std::vector<Matrix> Cb, Db, Fb;
        std::map<std::string, double> comp_b;
        for (double sign = 1; sign > -2 && s_best == 0; sign -= 2)
          for (double step = 0.1; step < 1.0; step *= 2) {
            std::vector<double> k = m.vector;
            for (double& x : k) x *= sign * step;
            std::vector<Matrix> Cs = trah.rotate(C0, k), Ds(ns), Fs;
            for (int s = 0; s < ns; ++s) Ds[s] = occupied_density(Cs[s], nocc[s]);
            std::map<std::string, double> comp;
            const double Es = model.build(Ds, true, Fs, &comp, true, nullptr);
            if (opt.verbosity >= 1) std::printf("     along the eigenvector by %4.1f: %18.10f\n", sign * step, Es);
            if (!(Es < best - noise(E))) break;
            best = Es, s_best = sign * step;
            Cb = std::move(Cs), Db = std::move(Ds), Fb = std::move(Fs), comp_b = std::move(comp);
          }
        if (s_best == 0) {
          model.restore_terms();
          if (opt.verbosity >= 1) std::printf("     no lower point along the eigenvector: the run ends here\n");
        } else {
          ++r.stability_follows;
          if (opt.verbosity >= 1)
            std::printf("     saddle point: on from the orbitals %.1f along its eigenvector, %.3e Eh lower\n", s_best, E - best);
          C = std::move(Cb), F = std::move(Fb), r.components = std::move(comp_b);
          r.energy = Eprev = best;
          r.lowest_hessian_eigenvalue = std::numeric_limits<double>::quiet_NaN();
          if (it >= opt.max_iterations) {
            semicanonical();
            for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
            canonical = true;
            break;
          }
          restart_warm();
          continue;
        }
      }
    }
    r.converged = converged;
    if (converged || it >= opt.max_iterations) break;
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
    // one second-order step and one SOSCF step from the orbitals C with D, F and E built from them; second_step returns
    // true when the run ends (TRAH stalled)
    auto second_step = [&]() {
      newton_ran = true;
      if (opt.check_hessian && !checked) {
        Timer tso("second_order");
        checked = true;
        r.hessian_check = hessian_check();
      }
      std::optional<Timer> tso(std::in_place, "second_order");
      const Trah::Outcome o = trah.step(E, C, D, F);
      tso.reset();
      for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
      d_from_c = true;
      Dprev.clear(), dDprev.clear();
      if (o == Trah::Outcome::GiveUp) {
        // NoSpherA2: progress since the last hand-off is a lower energy beyond the noise or a halved gradient; without
        // either, DIIS and TRAH are passing the same orbitals back and forth and the run ends (a scan halves its step)
        const double Eh = trah.reference_energy(), gh = trah.reference_gradient();
        if (Eh < handoff_E - noise(Eh) || gh < 0.5 * handoff_g) handoff_E = Eh, handoff_g = gh, stalled = 0;
        else if (++stalled >= kStallHandoffs) {
          if (opt.verbosity >= 1)
            std::printf("     %d hand-offs to DIIS without a lower energy or a halved gradient: giving up this SCF\n", stalled + 1);
          // F, the components and the energy at the orbitals handed back, not at the rejected trial
          model.exact_terms = true;
          r.energy = model.build(D, true, F, &r.components);
          return true;
        }
        if (opt.verbosity >= 1) std::printf("     second order: no decrease at the smallest trust radius, back to DIIS\n");
        second = warm = false;
        bestE = min_comm = inf, patience_comm = comm, patience_it = it;
        diis.clear();
      }
      return false;
    };
    auto soscf_step = [&]() {
      newton_ran = true;
      if (E < bestE) bestE = E, bestC = C, bestD = D;  // the accepted SOSCF steps, for the hand-over below
      std::optional<Timer> tqn(std::in_place, "soscf");
      const Soscf::Outcome o = qn.step(E, it, C, F);
      tqn.reset();
      if (o != Soscf::Outcome::GiveUp) {
        Dprev = D, dDprev = dD;
        for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
        d_from_c = true;
        return;
      }
      // NoSpherA2: SOSCF giving up hands its last accepted orbitals to the second-order solver, or back to DIIS
      soscf_on = false;
      qn_gave_up = true;
      patience_comm = comm, patience_it = it;
      if (opt.verbosity >= 1)
        std::printf("     SOSCF gave up (a second rise, or the gradient not halved in 8 steps): %s\n", to_second ? "second order" : "DIIS");
      diis.clear();
      for (int s = 0; s < ns; ++s) D[s] = occupied_density(C[s], nocc[s]);
      if (to_second) {  // as from DIIS: the natural orbitals of the lowest density of the run, semicanonical
        second = used_second = true, trah.reset();
        natural_start(bestD.empty() ? std::vector<Matrix>(D) : bestD);
      }
      d_from_c = true;
      Dprev.clear(), dDprev.clear();
      alpha = 0;
    };
    if (second) {
      if (second_step()) break;
      continue;
    }
    if (soscf_on) {
      soscf_step();
      continue;
    }

    // DIIS: is the run stuck or lost (SecondOrder::Auto, or On after a fall-back)?
    diis_ran = true;
    bool oscillating = false;
    if (!dDprev.empty() && !dDprev[0].a.empty() && !dD[0].a.empty()) {
      double d01 = 0, n0 = 0, n1 = 0;
      for (int s = 0; s < ns; ++s)
        for (std::size_t k = 0; k < dD[s].a.size(); ++k)
          d01 += dD[s].a[k] * dDprev[s].a[k], n0 += dDprev[s].a[k] * dDprev[s].a[k], n1 += dD[s].a[k] * dD[s].a[k];
      oscillating = d01 < 0 && n1 >= n0;
    }
    if (E < bestE) bestE = E, bestC = C, bestD = D;
    min_comm = std::min(min_comm, comm);
    if (comm < 0.5 * patience_comm) patience_comm = comm, patience_it = it;
    // NoSpherA2's rescue of a lost cold start: back to the lowest point of the run with DIIS cleared, a stronger level
    // shift and damping held longer; the start state with the start settings would only repeat the failure
    if (cold && r.rescues < opt.rescues && E > bestE + kLostRise) {
      ++r.rescues;
      const double k2 = std::pow(2.0, r.rescues), k10 = std::pow(10.0, r.rescues);
      shift = std::max(opt.level_shift, 0.25) * k2;
      fixed_damp = 1 - (1 - opt.damping) / k2;
      shift_off = (opt.level_shift_off > 0 ? opt.level_shift_off : 1e-2) / k10;
      damp_off = (opt.damping_off > 0 ? opt.damping_off : 1e-3) / k10;
      ease_ref = -1;
      if (opt.verbosity >= 1)
        std::printf("     energy %.3f Eh above its lowest: rescue %d/%d from the lowest point, level shift %.2f, damping %.2f until "
                    "commutator %.0e / %.0e\n", E - bestE, r.rescues, opt.rescues, shift, fixed_damp, shift_off, damp_off);
      C = bestC, D = bestD;
      d_from_c = false;
      diis.clear();
      Dprev.clear(), dDprev.clear();
      alpha = 0;
      continue;
    }
    if (to_second || opt.soscf) {
      const bool stuck = it - patience_it >= kPatience;
      const bool lost = E > bestE + kLostRise || (min_comm < kQuadraticRegion && E > bestE + kQuadraticRise);
      const bool can_qn = opt.soscf && soscf_entries < kSoscfEntries && !std::exchange(qn_gave_up, false);
      const double so_start = std::max(opt.second_order_start, opt.check_hessian ? kCheckHessianStart : 0.0);
      // the ladder DIIS < SOSCF < TRAH: stuck or lost goes to second order (SOSCF without it); otherwise SOSCF once the
      // commutator is below soscf_start, second order (Auto) below second_order_start
      enum class To { None, Soscf, Second } to = To::None;
      if (stuck || lost) to = to_second ? To::Second : can_qn ? To::Soscf : To::None;
      else if (opt.second_order == SecondOrder::Auto && comm < so_start) to = To::Second;
      else if (can_qn && comm < opt.soscf_start) to = To::Soscf;
      if (to != To::None) {
        const bool worse = E > bestE + noise(E);
        if (opt.verbosity >= 1)
          std::printf("     %s: %s steps from the natural orbitals of the %s density\n",
                      stuck ? "commutator not halved" : lost ? "energy rose" : "commutator below the hand-over",
                      to == To::Second ? "second-order" : "quasi-Newton (SOSCF)", worse ? "best" : "current");
        // from the natural orbitals of the lowest density of the run, not from wherever DIIS left the orbitals (which
        // can be far uphill), nor from orbitals whose density the damping never used
        const std::vector<Matrix> Dbuilt = D;
        natural_start(worse ? bestD : Dbuilt);
        d_from_c = true;
        if (to == To::Second) second = used_second = true, trah.reset();
        else soscf_on = true, ++soscf_entries, qn.reset();
        diis.clear();
        Dprev.clear(), dDprev.clear();
        alpha = 0;
        // NoSpherA2's fresh start: natural orbitals that reproduce the density this iteration's Fock matrix was built
        // from take their first step now; otherwise the next iteration builds it at them. NoSpherA2 asks for a full
        // build; a difference build is exact to ~1e-11 Eh here (alanine HF), far below the 1e-8 the steps are judged by,
        // but model terms evaluated incrementally in this DIIS iteration (exact_evaluation(false)) are not
        bool fresh = !worse && (terms.empty() || model.exact_terms);
        for (int s = 0; s < ns && fresh; ++s) {
          Matrix d = D[s];
          la::axpy(d, -1.0, Dbuilt[s]);
          fresh = la::maxabs(d) < 1e-10;
        }
        if (fresh && to == To::Second && second_step()) break;
        if (fresh && to == To::Soscf) soscf_step();
        continue;
      }
    }
    // the stabilisers off for good once the commutator is below their thresholds (NoSpherA2's diis_stop_shift/_damping)
    if (shift > 0 && comm < shift_off) {
      shift = 0;
      if (opt.verbosity >= 1) std::printf("     level shift off\n");
    }
    if (fixed_damp > 0 && comm < damp_off) {
      fixed_damp = 0;
      if (opt.verbosity >= 1) std::printf("     damping off\n");
    }
    // NoSpherA2's dynamic_damping of a fixed damping: eased by a quarter whenever |dE| has fallen tenfold
    if (opt.damping_eases && fixed_damp > 0 && it > 1) {
      const double adE = std::abs(dE);
      if (ease_ref < 0) ease_ref = adE;
      else if (adE < ease_ref / 10) {
        ease_ref = adE;
        fixed_damp = adE < 10 * c.energy ? 0.0 : 0.75 * fixed_damp;
        if (opt.verbosity >= 1) std::printf("     damping %s\n", fixed_damp > 0 ? std::to_string(fixed_damp).c_str() : "off");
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
    // ROHF: CDIIS alone, ADIIS's energy model takes F as dE/dD
    const std::vector<double> fx = opt.adiis && !rohf && comm > opt.adiis_threshold ? diis.adiis() : diis.cdiis();
    tdiis.reset();
    const double damp = fixed_damp > 0 ? fixed_damp : alpha;
    d_from_c = damp == 0;
    std::vector<Matrix> Dn(ns);
    for (int s = 0; s < ns; ++s) {
      Matrix Fs(n, n);
      std::copy(fx.begin() + s * n * n, fx.begin() + (s + 1) * n * n, Fs.a.begin());
      if (!rohf) diagonalise(s, Fs, shift);
      else if (s == 0) diagonalise_rohf(Fs, shift);
      Dn[s] = occupied_density(C[s], nocc[s]);
    }
    // A one-vector DIIS history makes this a bare Roothaan step, whose length nothing controls: for a small gap it
    // overshoots far (alanine zwitterion PBE/def2-SVP: 1.1 eV gap at the guess-derived density, E rises 8.6 Eh
    // along the full step, the minimum lies at 0.07 of it). Take the minimum of E's second-order model along the
    // step instead (optimal damping, Cances & Le Bris 2000): one response build, exact for HF.
    // Meta-GGA (issue #37): the XC kernel is the secant over D +- kStepSecant step, not the local derivative at D,
    // which for r2SCAN (alanine def2-TZVP) gives a curvature of -3.3 along a step whose energy curvature is +15;
    // the full step then raised E by 7 Eh and sent the run to second order (25x the time). LDA/GGA keep fxc.
    if (diis.size() == 1 && damp == 0) {
      std::vector<Matrix> step = Dn, dF;
      for (int s = 0; s < ns; ++s) la::axpy(step[s], -1.0, D[s]);
      model.response(D, step, dF, true, kStepSecant);  // a step length: exact, not part of the Hessian products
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
  if (!r.converged) r.energy_resolution_limited = r.noise_floor_limited = false;
  if (opt.verbosity >= 1 && r.energy_resolution_limited)
    std::printf("     note: energy threshold %.1e is below the resolution of the energy (%.1e Eh = %.0f x machine epsilon x |E|): "
                "met with |dE| = %.1e, the other four criteria met\n", c.energy, resolution(r.energy), kEnergyResolutionUlps,
                r.criteria.energy);
  if (opt.verbosity >= 1 && r.noise_floor_limited)
    std::printf("     note: converged at the noise floor: commutator %.1e, gradient %.1e, density change rms %.1e max %.1e\n",
                r.criteria.commutator, r.criteria.gradient, r.criteria.density_rms, r.criteria.density_max);
  if (newton_ran && !diis_ran) {
    // the second-order solver (or SOSCF) took every step (SecondOrder::On, or a warm start that never fell back to DIIS):
    // the stabilisers and DIIS options the caller changed were not used (not an error: the values are valid). A run that
    // took no step at all (converged on its first iteration) used neither and is not reported.
    const Options def;
    std::string names;
    auto note = [&](bool set, const char* name) {
      if (set) r.ignored_options.push_back(name), names += (names.empty() ? "" : ", ") + std::string(name);
    };
    note(opt.level_shift != def.level_shift, "level_shift"), note(opt.damping != def.damping, "damping");
    note(opt.diis_size != def.diis_size, "diis_size"), note(opt.adiis != def.adiis, "adiis");
    note(opt.adiis_threshold != def.adiis_threshold, "adiis_threshold");
    note(opt.level_shift_off != def.level_shift_off, "level_shift_off"), note(opt.damping_off != def.damping_off, "damping_off");
    note(opt.damping_eases != def.damping_eases, "damping_eases"), note(opt.rescues != def.rescues, "rescues");
    if (opt.verbosity >= 1 && !names.empty())
      std::printf("     warning: the run used only the second-order solver, which ignores %s\n", names.c_str());
  }
  if (opt.verbosity >= 1 && !r.converged && near_dep)
    std::printf("     not converged with a nearly singular overlap matrix: criteria below its noise floor? Options::linear_dependence = 1e-5 lowers it\n");
  if (opt.verbosity >= 1 && !r.converged) {
    const struct { const char* what; double target, current; } rows[] = {
        {"energy change", c.energy, r.criteria.energy}, {"commutator", c.commutator, r.criteria.commutator},
        {"orbital gradient", c.gradient, r.criteria.gradient}, {"RMS density change", c.density_rms, r.criteria.density_rms},
        {"largest density change", c.density_max, r.criteria.density_max}};
    for (const auto& q : rows)
      std::printf("     %s for %s: %.1e (current %.3e)\n", q.current < q.target ? "CONVERGED" : "NOT CONVERGED", q.what, q.target, q.current);
  }
  if (opt.verbosity >= 2) print_timers(timers);
  // rotated orbitals are not canonical; ROHF orbitals are returned semicanonical in the mean Fock matrix (c, o, v)
  if (rohf || ((second || soscf_on) && !canonical)) semicanonical();
  // stability of a second-order solution within its own parametrisation (RHF->RHF, UHF->UHF): a negative lowest
  // eigenvalue marks a saddle point (Options::stability_check has done this already)
  if (r.converged && used_second && !opt.stability_check && (!started || opt.warm_start_eigenvalue_check)) {
    Timer tso("second_order");
    trah.set_reference(C, Deval.empty() ? D : Deval, F);
    r.lowest_hessian_eigenvalue = trah.lowest_eigenvalue();
  }
  trah_memory = trah.memory();
  model.release_response();  // RI-K's B C_occ (nbf nocc naux doubles): the next run has other orbitals
  r.fock_builds = model.builds - builds0;
  r.response_builds = model.responses - responses0;
  r.response_builds_df = model.responses_df - responses_df0;
  // <S^2> = sz^2 + (N_alpha + N_beta) / 2 - sum_ij |<i_alpha|S|j_beta>|^2 over the occupied orbitals
  const double sz = 0.5 * (nalpha - nbeta);
  r.s_squared = sz * (sz + 1);
  if (uhf && nbeta > 0) {
    const Matrix O = la::gemm(la::gemm(occupied(C[0], nalpha), true, S, false), false, occupied(C[1], nbeta), false);
    r.s_squared = sz * sz + 0.5 * (nalpha + nbeta) - la::dot(O, O);
    if (opt.verbosity >= 1) std::printf("     <S^2> = %.4f (exact %.4f)\n", r.s_squared, sz * (sz + 1));
  }

  Wavefunction& wf = r.wfn;
  wf.nbf = n;
  wf.nmo = X.cols;
  wf.nalpha = nalpha;
  wf.nbeta = nbeta;
  wf.unrestricted = uhf;
  wf.restricted_open = rohf;
  for (int s = 0; s < ns; ++s) wf.C[s] = C[s], wf.eps[s] = eps[s], wf.D[s] = D[s], wf.F[s] = F[s];
  start = wf;
  r.run_stamp = run_stamp = next_run_stamp();
  run_strengths.clear();
  for (const Term& t : terms) run_strengths.push_back(t.strength);
  return r;
}

SCF::SCF(Molecule mol, bite::Basis basis, Options options)
    : impl_(std::make_unique<Impl>(std::move(mol), std::move(basis), std::move(options))) {}
SCF::~SCF() = default;
SCF::SCF(SCF&&) noexcept = default;
SCF& SCF::operator=(SCF&&) noexcept = default;

Options& SCF::options() { return impl_->opt; }
const Options& SCF::options() const { return impl_->opt; }
void SCF::set_aux_basis(bite::Basis aux) {
  impl_->fock.reset();  // its RI builder refers to the old auxiliary basis
  impl_->aux = std::move(aux);
}
void SCF::set_jk_builder(JKCallback jk) {
  impl_->fock.reset();  // the model holds the builder
  impl_->jk_hook = std::move(jk);
}

void SCF::set_hessian_aux_basis(bite::Basis aux) {
  impl_->fock.reset();  // its RI builders refer to the old auxiliary basis
  impl_->hessian_aux = std::move(aux);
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
std::size_t SCF::perturbation_count() const { return impl_->terms.size(); }
Result SCF::run() {
  Result r = impl_->run();
  last_timers() = impl_->timers;  // copy for scf_last_timers(); the public header stays unchanged
  return r;
}
Matrix SCF::gradient(const Result& r, bool grid_response) {
  Impl& I = *impl_;
  const auto unsupported = [](const std::string& what) { throw std::invalid_argument("SCF::gradient: " + what); };
  if (!I.fock || I.fock_key != I.model_key() || I.opt.integral_threshold != I.h_threshold)
    throw std::logic_error("SCF::gradient: call run() first, and do not change the method, integral or grid options after it");
  // run stamp: only the Result of this object's last run() is differentiated with this object's integrals
  if (r.run_stamp == 0 || r.run_stamp != I.run_stamp)
    unsupported("the Result is not the one this SCF object's last run() returned (run stamp " + std::to_string(r.run_stamp) +
                ", last run() " + std::to_string(I.run_stamp) + "; 0 = not returned by run()): a Result of another SCF "
                "object or of an earlier run() would be differentiated with the wrong molecule, basis or method");
  {
    bool same = I.run_strengths.size() == I.terms.size();
    for (std::size_t i = 0; same && i < I.terms.size(); ++i) same = I.terms[i].strength == I.run_strengths[i];
    if (!same)
      throw std::logic_error("SCF::gradient: a perturbation was added or its strength changed after run(); call run() again");
  }
  const Wavefunction& wf = r.wfn;
  const std::size_t n = I.basis.nbf();
  const int ns = wf.unrestricted ? 2 : 1;
  if (wf.nbf != n || wf.nalpha != I.nalpha || wf.nbeta != I.nbeta || wf.unrestricted != (I.opt.reference != Reference::Restricted))
    unsupported("the Result does not belong to this SCF object");
  for (int s = 0; s < ns; ++s)
    if (wf.D[s].a.size() != n * n || wf.F[s].a.size() != n * n) unsupported("the Result holds no density or Fock matrix");
  if (wf.restricted_open) unsupported("ROHF / ROKS gradients are not implemented (Reference::RestrictedOpen is experimental); use Reference::Unrestricted");
  // shortcut: no double-hybrid gradient (it needs the relaxed MP2 density on the KS reference with the XC kernel in the
  // Z-vector); implement that before lifting this
  if (I.fock->xc() && I.fock->xc()->functional().double_hybrid())
    unsupported("double hybrids (" + I.opt.method + ") have no gradient: the MP2 part is not differentiated");
  // the gradient differentiates DUSK's exact integrals, not what the host's builder computed
  if (I.jk_hook) unsupported("a run with set_jk_builder has no gradient (the host's J/K are not differentiated)");
  if (!r.converged) throw std::runtime_error("SCF::gradient: the SCF did not converge; the gradient formula needs a stationary energy");
  if (wf.nmo != n)
    unsupported("linear dependencies were projected out (nmo < nbf); the gradient of the projected energy is not implemented");
  const TimerScope scope(I.timers);
  Timer tm("gradient");
  // the perturbations at fixed density first (cheap, and a term without a gradient refuses before the costly part)
  Matrix gp(I.mol.atoms.size(), 3);
  const Matrix Dt = wf.total_density();
  for (const Term& t : I.terms) {
    if (t.strength == 0) continue;
    Matrix gt(I.mol.atoms.size(), 3);
    if (!t.p->nuclear_gradient(Dt, gt))
      unsupported("a perturbation without a gradient (one-electron matrix, callback, constraint) has a non-zero strength; "
                  "electric_field and point_charges are differentiated, set the strength of the others to 0");
    la::axpy(gp, t.strength, gt);
  }
  Matrix g = scf_gradient(I.mol, I.basis, I.opt, I.ecp, *I.fock, wf, grid_response);
  la::axpy(g, 1.0, gp);
  return g;
}
Matrix SCF::source_gradient(const Result& r, std::size_t term) {
  Impl& I = *impl_;
  const Term& t = I.terms.at(term);
  if (r.run_stamp == 0 || r.run_stamp != I.run_stamp)
    throw std::invalid_argument("SCF::source_gradient: the Result is not the one this SCF object's last run() returned");
  bool same = I.run_strengths.size() == I.terms.size();
  for (std::size_t i = 0; same && i < I.terms.size(); ++i) same = I.terms[i].strength == I.run_strengths[i];
  if (!same) throw std::logic_error("SCF::source_gradient: a perturbation was added or its strength changed after run(); call run() again");
  if (!r.converged) throw std::runtime_error("SCF::source_gradient: the SCF did not converge; the gradient formula needs a stationary energy");
  // Hellmann-Feynman: the basis does not move with the sources, so the stationary energy needs no Pulay or response term
  Matrix g = t.p->source_gradient(r.wfn.total_density());
  for (double& x : g.a) x *= t.strength;
  return g;
}
FockModel& response_model(SCF& scf, const Result& r) {
  SCF::Impl& I = *scf.impl_;
  const auto refuse = [](const std::string& what) { throw std::invalid_argument("response_products: " + what); };
  if (!I.fock || I.fock_key != I.model_key() || I.opt.integral_threshold != I.h_threshold)
    throw std::logic_error("response_products: call run() first, and do not change the method, integral or grid options after it");
  if (r.run_stamp == 0 || r.run_stamp != I.run_stamp)
    refuse("the Result is not the one this SCF object's last run() returned (its integrals and grid would not match)");
  const Wavefunction& wf = r.wfn;
  const std::size_t n = I.basis.nbf();
  if (wf.nbf != n || wf.unrestricted != (I.opt.reference != Reference::Restricted)) refuse("the Result does not belong to this SCF object");
  if (wf.restricted_open) refuse("Reference::RestrictedOpen is not covered; use Reference::Unrestricted");
  // shortcut: the products would be those of the SCF part alone, without the MP2 response; add it with DH gradients
  if (I.fock->xc() && I.fock->xc()->functional().double_hybrid())
    refuse("double hybrids (" + I.opt.method + ") are not covered: the MP2 part has no response here");
  return *I.fock;
}

const TimerTable& scf_last_timers() { return last_timers(); }
const Molecule& SCF::molecule() const { return impl_->mol; }
const bite::Basis& SCF::basis() const { return impl_->basis; }
const Matrix& SCF::overlap() const { return impl_->S; }
const Matrix& SCF::core_hamiltonian() const { return impl_->H; }

}  // namespace dusk
