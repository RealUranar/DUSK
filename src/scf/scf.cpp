#include "molscf/scf.hpp"

#include <cstdio>
#include <optional>
#include <stdexcept>

#include "core/linalg.hpp"
#include "dft/xc.hpp"
#include "guess/sad.hpp"
#include "integrals/jk.hpp"
#include "scf/diis.hpp"

namespace molscf {
namespace {

struct Term {
  std::shared_ptr<Perturbation> p;
  double strength;
};

Matrix occupied_density(const Matrix& C, int nocc) {
  const std::size_t n = C.rows;
  if (nocc == 0) return Matrix(n, n);
  Matrix Co(n, nocc);
  for (std::size_t i = 0; i < n; ++i)
    for (int j = 0; j < nocc; ++j) Co(i, j) = C(i, j);
  return la::gemm(Co, false, Co, true);
}

}  // namespace

struct SCF::Impl {
  Molecule mol;
  gtoint::Basis basis;
  Options opt;
  Matrix S, H;
  int nalpha = 0, nbeta = 0;
  std::vector<Term> terms;
  std::optional<Wavefunction> start;
  std::optional<gtoint::Basis> aux;

  Impl(Molecule m, gtoint::Basis b, Options o) : mol(std::move(m)), basis(std::move(b)), opt(std::move(o)) {
    const int nel = mol.nelectrons(), unpaired = mol.multiplicity - 1;
    if (nel < 0 || unpaired < 0 || unpaired > nel || (nel + unpaired) % 2 != 0)
      throw std::invalid_argument("charge and multiplicity do not fit the number of electrons");
    nalpha = (nel + unpaired) / 2;
    nbeta = nel - nalpha;
    std::vector<gtoint::PointCharge> nuclei;
    for (const auto& a : mol.atoms) nuclei.push_back({double(a.Z), a.position});
    OneElectron oe = one_electron(basis, nuclei, opt);
    S = std::move(oe.S);
    H = std::move(oe.T);
    la::axpy(H, 1.0, oe.V);
  }

  Result run();
};

Result SCF::Impl::run() {
  if (opt.second_order == SecondOrder::On) throw std::invalid_argument("not implemented yet: second-order SCF");
  const bool uhf = opt.reference == Reference::Unrestricted;
  if (!uhf && nalpha != nbeta) throw std::invalid_argument("RHF needs a closed shell, use Reference::Unrestricted");
  const int ns = uhf ? 2 : 1, nocc[2] = {nalpha, nbeta};
  const double w = uhf ? 1.0 : 2.0;  // restricted: the stored spin density stands for both spins
  const std::size_t n = basis.nbf();
  const Matrix X = la::orthogonalizer(S, opt.linear_dependence);
  if (X.cols < (std::size_t)nalpha) throw std::runtime_error("fewer orbitals than electrons");
  const auto jk = make_jk(basis, aux ? &*aux : nullptr, opt);
  const double enuc = mol.nuclear_repulsion();

  // Kohn-Sham: exact exchange ax K(1/r) + bx K(erfc(omega r)/r), plus Vxc; HF is ax = 1
  std::unique_ptr<dft::XC> xc;
  std::unique_ptr<JKBuilder> jk_sr;
  double ax = 1, bx = 0, exc = 0;
  if (opt.method != "hf") {
    xc = std::make_unique<dft::XC>(mol, basis, opt.method, opt.grid_level, opt.threads);
    const dft::Functional& f = xc->functional();
    ax = f.alpha, bx = f.beta;
    if (bx != 0) jk_sr = make_jk(basis, aux ? &*aux : nullptr, opt, -f.omega);
  }

  std::vector<Matrix> D(ns), C(ns), F(ns), Jacc, Kacc, KSacc, Vxc, Dbuilt;
  std::vector<std::vector<double>> eps(ns);

  // J and K of D; from the difference to the density of the previous build unless `full`. XC from the full D.
  auto build_fock = [&](bool full) {
    std::vector<Matrix> dd = D, J, K, KS;
    if (!full)
      for (int s = 0; s < ns; ++s) la::axpy(dd[s], -1.0, Dbuilt[s]);
    jk->build(dd, &J, ax != 0 ? &K : nullptr);
    if (jk_sr) jk_sr->build(dd, nullptr, &KS);
    auto accumulate = [&](std::vector<Matrix>& acc, std::vector<Matrix>& part) {
      if (full) acc = std::move(part);
      else for (std::size_t s = 0; s < part.size(); ++s) la::axpy(acc[s], 1.0, part[s]);
    };
    accumulate(Jacc, J);
    accumulate(Kacc, K);
    accumulate(KSacc, KS);
    Dbuilt = D;
    if (xc) exc = xc->evaluate(D, Vxc);
    Matrix Jt = Jacc[0];
    if (uhf) la::axpy(Jt, 1.0, Jacc[1]); else la::axpy(Jt, 1.0, Jacc[0]);
    for (int s = 0; s < ns; ++s) {
      F[s] = H;
      la::axpy(F[s], 1.0, Jt);
      if (ax != 0) la::axpy(F[s], -ax, Kacc[s]);
      if (jk_sr) la::axpy(F[s], -bx, KSacc[s]);
      if (xc) la::axpy(F[s], 1.0, Vxc[s]);
    }
    return Jt;
  };

  auto diagonalise = [&](int s, const Matrix& Fs, double shift) {
    Matrix Fl = Fs;
    if (shift != 0.0) {  // raise the virtual space: S (1 - D S) = S - S D S
      const Matrix SD = la::gemm(S, false, D[s], false);
      la::axpy(Fl, shift, S);
      la::axpy(Fl, -shift, la::gemm(SD, false, S, false));
    }
    la::solve_fock(Fl, X, eps[s], C[s]);
    for (std::size_t i = nocc[s]; shift != 0.0 && i < eps[s].size(); ++i) eps[s][i] -= shift;
  };

  if (start) {
    for (int s = 0; s < ns; ++s) {
      const Matrix& Cg = start->C[s].size() ? start->C[s] : start->C[0];
      if (Cg.rows != n || Cg.cols < (std::size_t)nocc[s]) throw std::invalid_argument("set_guess: orbitals do not fit");
      C[s] = Cg;
      eps[s] = start->eps[s].size() ? start->eps[s] : start->eps[0];
      D[s] = occupied_density(C[s], nocc[s]);
    }
  } else if (opt.guess == Guess::Core || opt.guess == Guess::SAD) {
    if (opt.guess == Guess::SAD) {
      const Matrix Dt = sad_density(mol, basis, opt);
      for (int s = 0; s < ns; ++s) {
        D[s] = Dt;
        for (double& v : D[s].a) v *= 0.5;
      }
      build_fock(true);
    } else
      F.assign(ns, H);
    const std::vector<Matrix> Fg = F;
    for (int s = 0; s < ns; ++s) {
      diagonalise(s, Fg[s], 0.0);
      D[s] = occupied_density(C[s], nocc[s]);
    }
  } else
    throw std::invalid_argument("not implemented yet: guess");

  Result r;
  Diis diis(opt.diis_size);
  std::vector<Matrix> Dprev;
  double Eprev = 0;
  int it = 1;
  for (;; ++it) {
    const bool full = !opt.incremental_fock || it == 1 || (it - 1) % opt.full_rebuild_every == 0;
    const Matrix Jt = build_fock(full);

    Matrix Dt = D[0];
    la::axpy(Dt, 1.0, D[uhf ? 1 : 0]);
    double e1 = 0, ex = 0;
    for (int s = 0; s < ns; ++s) {
      e1 += w * la::dot(D[s], H);
      if (ax != 0) ex -= 0.5 * w * ax * la::dot(D[s], Kacc[s]);
      if (jk_sr) ex -= 0.5 * w * bx * la::dot(D[s], KSacc[s]);
    }
    double epert = 0;
    for (const auto& t : terms) {
      Matrix Fp(n, n);
      epert += t.strength * t.p->evaluate(Dt, Fp);
      for (int s = 0; s < ns; ++s) la::axpy(F[s], t.strength, Fp);
    }
    const double ec = 0.5 * la::dot(Dt, Jt), E = enuc + e1 + ec + ex + exc + epert;

    // commutator FDS - SDF in the orthogonal basis (concatenated over spins), and max occupied-virtual Fock element
    std::vector<double> fvec, evec;
    double comm = 0, grad = 0;
    for (int s = 0; s < ns; ++s) {
      const Matrix FDS = la::gemm(la::gemm(F[s], false, D[s], false), false, S, false);
      Matrix err = FDS;
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) err(i, j) -= FDS(j, i);
      err = la::gemm(la::gemm(X, true, err, false), false, X, false);
      comm = std::max(comm, la::maxabs(err));
      evec.insert(evec.end(), err.a.begin(), err.a.end());
      fvec.insert(fvec.end(), F[s].a.begin(), F[s].a.end());
      const Matrix M = la::gemm(la::gemm(C[s], true, F[s], false), false, C[s], false);
      for (int i = 0; i < nocc[s]; ++i)
        for (std::size_t a = nocc[s]; a < M.cols; ++a) grad = std::max(grad, std::abs(M(i, a)));
    }
    double drms = 1, dmax = 1;
    if (it > 1) {
      double sq = 0;
      dmax = 0;
      for (int s = 0; s < ns; ++s)
        for (std::size_t k = 0; k < D[s].a.size(); ++k) {
          const double d = D[s].a[k] - Dprev[s].a[k];
          sq += d * d;
          dmax = std::max(dmax, std::abs(d));
        }
      drms = std::sqrt(sq / (double(ns) * n * n));
    }
    const double dE = E - Eprev;
    if (opt.verbosity >= 1) std::printf("%4d %18.10f %12.3e %12.3e\n", it, E, dE, comm);

    const Convergence& c = opt.convergence;
    r.converged = it > 1 && std::abs(dE) < c.energy && comm < c.commutator && grad < c.gradient &&
                  drms < c.density_rms && dmax < c.density_max;
    r.energy = E;
    r.components = {{"nuclear", enuc}, {"one_electron", e1}, {"coulomb", ec}, {"exchange", ex}, {"xc", exc}, {"perturbation", epert}};
    if (r.converged || it >= opt.max_iterations) break;
    Eprev = E;
    Dprev = D;

    diis.push(std::move(fvec), std::move(evec));
    const std::vector<double> fx = diis.extrapolate();
    for (int s = 0; s < ns; ++s) {
      Matrix Fs(n, n);
      std::copy(fx.begin() + s * n * n, fx.begin() + (s + 1) * n * n, Fs.a.begin());
      diagonalise(s, Fs, opt.level_shift);
      Matrix Dn = occupied_density(C[s], nocc[s]);
      // shortcut: fixed damping only, no dynamic damping when the energy rises; upgrade if oscillations show up
      if (opt.damping > 0) {
        for (double& v : Dn.a) v *= 1.0 - opt.damping;
        la::axpy(Dn, opt.damping, D[s]);
      }
      D[s] = std::move(Dn);
    }
  }
  r.iterations = it;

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

SCF::SCF(Molecule mol, gtoint::Basis basis, Options options)
    : impl_(std::make_unique<Impl>(std::move(mol), std::move(basis), std::move(options))) {}
SCF::~SCF() = default;
SCF::SCF(SCF&&) noexcept = default;
SCF& SCF::operator=(SCF&&) noexcept = default;

Options& SCF::options() { return impl_->opt; }
void SCF::set_aux_basis(gtoint::Basis aux) { impl_->aux = std::move(aux); }
void SCF::set_guess(const Wavefunction& wfn) { impl_->start = wfn; }
std::size_t SCF::add_perturbation(std::shared_ptr<Perturbation> p, double strength) {
  impl_->terms.push_back({std::move(p), strength});
  return impl_->terms.size() - 1;
}
void SCF::set_strength(std::size_t i, double strength) { impl_->terms.at(i).strength = strength; }
double SCF::strength(std::size_t i) const { return impl_->terms.at(i).strength; }
Result SCF::run() { return impl_->run(); }
const Molecule& SCF::molecule() const { return impl_->mol; }
const gtoint::Basis& SCF::basis() const { return impl_->basis; }
const Matrix& SCF::overlap() const { return impl_->S; }
const Matrix& SCF::core_hamiltonian() const { return impl_->H; }

}  // namespace molscf
