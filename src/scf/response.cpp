#include "dusk/response.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>

#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "scf/fock.hpp"

namespace dusk {
namespace {

Matrix symmetric_part(const Matrix& X) {
  Matrix s(X.rows, X.cols);
  for (std::size_t i = 0; i < X.rows; ++i)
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

}  // namespace

ResponseProducts response_products(SCF& scf, const Result& r, std::span<const Matrix> trial, ResponseSpin spin,
                                   double xc_step) {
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
  out.J.assign(nt, Matrix(n, n));
  out.K = out.J, out.fxc = out.J;
  if (nt == 0) return out;
  std::vector<Matrix> sym(nt);
  bool nonsym = false;
  for (std::size_t t = 0; t < nt; ++t) {
    sym[t] = symmetric_part(trial[t]);
    nonsym = nonsym || !la::nearly_symmetric(trial[t]);
  }
  // the model's own convention for the perturbation check: restricted = one alpha density
  {
    std::vector<Matrix> Dm{wf.D[0]}, dDm{sym[0]}, dF(uref ? 2 : 1, Matrix(n, n));
    if (uref) Dm.push_back(wf.D[1]), dDm.push_back(unr ? sym[1] : sym[0]);
    if (fm.term_response(Dm, dDm, dF))
      refuse("a perturbation with a non-zero second derivative (SCF::add_perturbation) is active; it is not included");
  }

  const double ax = fm.exchange_full(), bx = fm.exchange_short();
  const bool want_j = spin != ResponseSpin::Triplet, want_k = ax != 0, host = fm.host_jk();
  {
    Timer tm("response_jk");
    std::vector<Matrix> J, K, KS;
    if (want_j || want_k) {
      // a host builder gets the symmetric parts when K is not needed (J depends on nothing else)
      const bool ns = nonsym && want_k;
      jk_all(*fm.jk(), host, ns, ns ? trial : std::span<const Matrix>(sym), want_j ? &J : nullptr, want_k ? &K : nullptr);
    }
    if (fm.jk_short()) jk_all(*fm.jk_short(), host, nonsym, nonsym ? trial : std::span<const Matrix>(sym), nullptr, &KS);
    for (std::size_t t = 0; t < nt; ++t) {
      if (want_j) {
        if (unr) {
          const std::size_t a = t - t % 2;
          out.J[t] = J[a];
          la::axpy(out.J[t], 1.0, J[a + 1]);
        } else {
          out.J[t] = J[t];
          for (double& v : out.J[t].a) v *= 2;  // dD_alpha + dD_beta = 2 X
        }
      }
      if (want_k) la::axpy(out.K[t], ax, K[t]);
      if (!KS.empty()) la::axpy(out.K[t], bx, KS[t]);
    }
  }

  dft::XC* xc = fm.xc();
  if (!xc) return out;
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
    xc->response(D, dD, dV, xc_step / m);  // same m as XC::response's own: 1e-4 is its default step exactly
    for (std::size_t s = 0; s < per; ++s) out.fxc[t + s] = std::move(dV[s]);
  }
  return out;
}

}  // namespace dusk
