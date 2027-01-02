#include "dusk/response.hpp"

#include <omp.h>

#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>

#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "scf/fock.hpp"
#include "scf/response_jk.hpp"

namespace dusk {
namespace {

Matrix symmetric_part(const Matrix& X, int nt) {
  Matrix s(X.rows, X.cols);
#pragma omp parallel for schedule(static) num_threads(nt) if (X.rows >= 256)
  for (std::ptrdiff_t i = 0; i < (std::ptrdiff_t)X.rows; ++i)
    for (std::size_t j = 0; j < X.cols; ++j) s(i, j) = 0.5 * (X(i, j) + X(j, i));
  return s;
}

// J and/or K of all densities, in chunks of two for a host builder (its contract), else in one call (the RI builder
// splits it into the number of densities its buffers were sized for)
void jk_all(JKBuilder& b, bool host, bool nonsym, std::span<const Matrix> d, std::vector<Matrix>* J,
            std::vector<Matrix>* K) {
  const std::size_t step = host ? 2 : std::max<std::size_t>(d.size(), 1);
  if (J) J->clear();
  if (K) K->clear();
  for (std::size_t i = 0; i < d.size(); i += step) {
    const std::vector<Matrix> part(d.begin() + i, d.begin() + std::min(d.size(), i + step));
    std::vector<Matrix> j, k;
    if (nonsym) b.build_nonsymmetric(part, J ? &j : nullptr, K ? &k : nullptr);
    else b.build(part, J ? &j : nullptr, K ? &k : nullptr);
    if (J) J->insert(J->end(), j.begin(), j.end());
    if (K) K->insert(K->end(), k.begin(), k.end());
  }
}
// the same for symmetric densities that are at hand as a vector: no copies for DUSK's own builders
void jk_all(JKBuilder& b, bool host, const std::vector<Matrix>& d, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  if (host) return jk_all(b, host, false, d, J, K);
  if (J) J->clear();
  if (K) K->clear();
  if (!d.empty()) b.build(d, J, K);
}

struct Factors {  // response_products_occ
  const std::vector<Matrix>&Co, &Y;
  std::vector<Matrix>& KCo;
};

// response_products; with_xc false: response_products_jk
ResponseProducts products(SCF& scf, const Result& r, std::span<const Matrix> trial, ResponseSpin spin, double xc_step, bool with_xc,
                          dft::XC* kernel = nullptr, const Factors* f = nullptr) {
  FockModel& fm = response_model(scf, r);
  const auto refuse = [](const std::string& what) { throw std::invalid_argument("response_products: " + what); };
  const Wavefunction& wf = r.wfn;
  const std::size_t n = wf.nbf, nt = trial.size();
  const bool uref = wf.unrestricted, unr = spin == ResponseSpin::Unrestricted;
  if (!unr && uref) refuse("Singlet and Triplet need a restricted reference; use ResponseSpin::Unrestricted");
  if (unr && nt % 2) refuse("ResponseSpin::Unrestricted takes two matrices (alpha, beta) per trial");
  for (const Matrix& m : trial)
    if (m.rows != n || m.cols != n || m.a.size() != n * n) refuse("a trial matrix is not nbf x nbf");
  ResponseProducts out;
  const bool want_j = spin != ResponseSpin::Triplet;
  const int team = scf.options().threads > 0 ? scf.options().threads : omp_get_max_threads();
  if (want_j) out.J.resize(nt);  // made below
  else out.J.assign(nt, Matrix(n, n));
  if (!with_xc && fm.exchange_full() == 0 && !fm.jk_short()) out.K.resize(nt);  // no exchange: empty matrices
  else if (!f) out.K.assign(nt, Matrix(n, n));
  if (with_xc) out.fxc.assign(nt, Matrix(n, n));
  if (nt == 0) return out;
  std::vector<Matrix> sym(nt);
  bool nonsym = false;
  for (std::size_t t = 0; t < nt; ++t) {
    sym[t] = symmetric_part(trial[t], team);
    nonsym = nonsym || !la::nearly_symmetric(trial[t]);
  }
  // the model's own convention for the perturbation check: restricted = one alpha density
  {
    std::vector<Matrix> Dm{wf.D[0]}, dDm{sym[0]}, dF(uref ? 2 : 1, Matrix(n, n));
    if (uref) Dm.push_back(wf.D[1]), dDm.push_back(unr ? sym[1] : sym[0]);
    if (fm.term_response(Dm, dDm, dF, false))
      refuse("a perturbation with a non-zero second derivative (SCF::add_perturbation) is active; it is not included");
  }

  const double ax = fm.exchange_full(), bx = fm.exchange_short();
  const bool want_k = ax != 0, host = fm.host_jk();
  {
    Timer tm("response_jk");
    std::vector<Matrix> J, K, KS;
    const ResponseModeScope rm{fm.jk(), fm.jk_short()};  // self-adjoint K (COSX: without the overlap fit)
    // the exchange from the factors where the builder can; what is left goes the way of any other trial
    std::vector<Matrix> V, VS;
    const bool occ = f && want_k && fm.jk()->response_exchange_occ(f->Co, f->Y, V), full_k = want_k && !occ;
    const bool occ_s = f && fm.jk_short() && fm.jk_short()->response_exchange_occ(f->Co, f->Y, VS);
    if (occ || occ_s) {
      f->KCo.clear();
      for (std::size_t t = 0; t < nt; ++t) {
        f->KCo.emplace_back(n, f->Y[t].cols);
        if (occ) la::axpy(f->KCo[t], ax, V[t]), V[t] = Matrix();
        if (occ_s) la::axpy(f->KCo[t], bx, VS[t]), VS[t] = Matrix();
      }
      if (!full_k && (occ_s || !fm.jk_short())) out.K.assign(nt, Matrix());
    }
    if (out.K.empty()) out.K.assign(nt, Matrix(n, n));
    if (want_j || full_k) {
      // a host builder gets the symmetric parts when K is not needed (J depends on nothing else)
      const bool ns = nonsym && full_k;
      if (ns) jk_all(*fm.jk(), host, ns, trial, want_j ? &J : nullptr, full_k ? &K : nullptr);
      else jk_all(*fm.jk(), host, sym, want_j ? &J : nullptr, full_k ? &K : nullptr);
    }
    if (fm.jk_short() && !occ_s) jk_all(*fm.jk_short(), host, nonsym, nonsym ? trial : std::span<const Matrix>(sym), nullptr, &KS);
    // Options::solvent: the equilibrium reaction field of the total density change, a Coulomb-like kernel like J (zero
    // for Triplet and for antisymmetric trials, as pyscf's equilibrium_solvation response)
    const bool solvent = fm.has_solvent();
    const Matrix Dt = solvent ? wf.total_density() : Matrix();
    Matrix solv;
    for (std::size_t t = 0; t < nt; ++t) {
      if (want_j) {
        if (unr) {
          const std::size_t a = t - t % 2;
          out.J[t] = J[a];
          la::axpy(out.J[t], 1.0, J[a + 1]);
          if (solvent && t % 2 == 0) {
            Matrix dDt = sym[a];
            la::axpy(dDt, 1.0, sym[a + 1]);
            solv = Matrix(n, n);
            if (!fm.solvent_response(Dt, dDt, solv)) solv = Matrix();
          }
        } else {
          out.J[t] = std::move(J[t]);
          double* const j = out.J[t].data();
#pragma omp parallel for schedule(static) num_threads(team) if (n >= 256)
          for (std::ptrdiff_t i = 0; i < (std::ptrdiff_t)(n * n); ++i) j[i] *= 2;  // dD_alpha + dD_beta = 2 X
        }
        if (!unr && solvent) {
          Matrix dDt = sym[t];
          for (double& v : dDt.a) v *= 2;
          solv = Matrix(n, n);
          if (!fm.solvent_response(Dt, dDt, solv)) solv = Matrix();
        }
        if (!solv.a.empty()) la::axpy(out.J[t], 1.0, solv);
      }
      if (full_k) la::axpy(out.K[t], ax, K[t]);
      if (!KS.empty()) la::axpy(out.K[t], bx, KS[t]);
    }
  }

  dft::XC* xc = kernel && fm.xc() ? kernel : fm.xc();
  if (!xc || !with_xc) return out;
  Timer tm("response_xc");
  // the XC object's convention: one alpha density (restricted, both spins change alike) or alpha and beta
  std::vector<Matrix> D{wf.D[0]};
  if (spin != ResponseSpin::Singlet) D.push_back(wf.D[uref ? 1 : 0]);
  const std::size_t per = unr ? 2 : 1;
  for (std::size_t t = 0; t < nt; t += per) {
    std::vector<Matrix> dD{sym[t]}, dV;
    if (unr) dD.push_back(sym[t + 1]);
    if (spin == ResponseSpin::Triplet) {
      dD.push_back(sym[t]);
      for (double& v : dD[1].a) v = -v;
    }
    double m = 0;
    for (const Matrix& d : dD) m = std::max(m, la::maxabs(d));
    if (m == 0) continue;  // antisymmetric trials change no density
    // the finite difference (laplacian meta-GGAs) at xc_step: same m as XC::response's own, 1e-4 is its default step
    xc->response(D, dD, dV, xc->analytic_kernel() ? 0.0 : xc_step / m);
    for (std::size_t s = 0; s < per; ++s) out.fxc[t + s] = std::move(dV[s]);
  }
  return out;
}

}  // namespace

ResponseProducts response_products(SCF& scf, const Result& r, std::span<const Matrix> trial, ResponseSpin spin,
                                   double xc_step, dft::XC* kernel) {
  return products(scf, r, trial, spin, xc_step, true, kernel);
}

ResponseProducts response_products_jk(SCF& scf, const Result& r, std::span<const Matrix> trial, ResponseSpin spin) {
  return products(scf, r, trial, spin, 1e-4, false);
}

ResponseProducts response_products_occ(SCF& scf, const Result& r, std::span<const Matrix> trial, const std::vector<Matrix>& Co,
                                       const std::vector<Matrix>& Y, std::vector<Matrix>& KCo, ResponseSpin spin, bool with_xc, dft::XC* kernel) {
  KCo.clear();
  const Factors f{Co, Y, KCo};
  return products(scf, r, trial, spin, 1e-4, with_xc, kernel, &f);
}

}  // namespace dusk
