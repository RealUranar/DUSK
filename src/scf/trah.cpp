#include "scf/trah.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>

#include <mkl_lapacke.h>

#include "core/linalg.hpp"
#include "scf/rohf.hpp"

namespace dusk {
namespace {

// occ::qm::SecondOrderSettings
constexpr double kTrustMax = 1.0, kTrustFirst = 0.5, kTrustMin = 1e-4, kModelErrorShare = 0.1, kNoise = 1e-8;
constexpr double kUnjudgedRise = 1e-6;  // NoSpherA2: a step predicted to gain less than the noise is taken unless E rises this much
constexpr int kMicroMax = 30;

using Vec = std::vector<double>;
double dot(const Vec& a, const Vec& b) {
  double s = 0;
  for (std::size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
  return s;
}
double norm(const Vec& a) { return std::sqrt(dot(a, a)); }
void scale(Vec& a, double f) {
  for (double& x : a) x *= f;
}

Matrix columns(const Matrix& C, std::size_t j0, std::size_t j1) {
  Matrix A(C.rows, j1 - j0);
  for (std::size_t i = 0; i < C.rows; ++i)
    for (std::size_t j = j0; j < j1; ++j) A(i, j - j0) = C(i, j);
  return A;
}

// occ::qm::trust_radius_update: grow after a good step that hit the boundary, keep after a good one inside it, and
// otherwise size the radius by the cube root of how far the model error is from a tenth of the predicted decrease
double trust_update(double trust, double taken, double predicted, double actual, bool boundary, double noise) {
  auto clamp = [](double t) { return std::clamp(t, kTrustMin, kTrustMax); };
  const bool rejected = actual > noise;
  if (!(predicted < 0.0) || !(taken > 0.0) || !std::isfinite(actual))
    return clamp(rejected ? 0.5 * std::min(trust, taken) : trust);
  if (!rejected && actual / predicted > 0.75) return boundary ? clamp(2.0 * trust) : trust;
  if (!rejected && actual / predicted > 0.25) return trust;
  const double error = std::abs(actual - predicted);
  const double factor = error <= std::abs(predicted) * 1e-8 ? 2.0 : std::cbrt(kModelErrorShare * std::abs(predicted) / error);
  const double candidate = taken * factor;
  if (rejected) return clamp(std::min(candidate, 0.7 * std::min(trust, taken)));
  return clamp(std::clamp(candidate, 0.1 * trust, 2.0 * trust));
}

}  // namespace

Trah::Trah(FockModel& model, std::vector<int> nocc, double gradient_threshold, const Matrix* S, bool rohf)
    : model_(model), nocc_(std::move(nocc)), fac_(nocc_.size() == 1 ? 4.0 : 2.0), gtol_(gradient_threshold), rohf_(rohf), S_(S) {
  if (rohf_ && nocc_.size() != 2) throw std::invalid_argument("TRAH: ROHF needs the occupations of both spins");
  reset();
}

void Trah::recall(Memory m) {
  Q_ = std::move(m.Q), W_ = std::move(m.W), Cq_ = std::move(m.C);
  if (m.trust > 0) trust_ = std::clamp(m.trust, kTrustMin, kTrustFirst);
}

double Trah::reference_gradient() const { return norm(g_); }

void Trah::reset() {
  trust_ = kTrustFirst;
  pred_ = 0;
  boundary_ = false;
  floored_ = 0;
  kappa_.clear(), B_.clear(), HB_.clear();
}

Vec Trah::gradient(const std::vector<Matrix>& C, const std::vector<Matrix>& F, Vec* hdiag) const {
  Vec g;
  if (hdiag) hdiag->clear();
  for (std::size_t s = 0; s < nocc_.size(); ++s) {
    const std::size_t no = nocc_[s], nmo = C[s].cols;
    const Matrix M = la::gemm(la::gemm(C[s], true, F[s], false), false, C[s], false);
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t a = no; a < nmo; ++a) {
        g.push_back(fac_ * M(a, i));
        // floored so that a near-degenerate pair cannot blow up the step
        if (hdiag) hdiag->push_back(fac_ * std::max(M(a, a) - M(i, i), 0.02));
      }
  }
  // ROHF (experimental, see rohf.hpp): P^T of the unrestricted gradient and of its diagonal
  if (rohf_) {
    if (hdiag) *hdiag = rohf::project(*hdiag, nocc_[0], nocc_[1], C[0].cols);
    g = rohf::project(g, nocc_[0], nocc_[1], C[0].cols);
  }
  return g;
}

std::vector<Matrix> Trah::rotate(const std::vector<Matrix>& C, const Vec& kappa) const {
  std::vector<Matrix> out(C.size());
  std::size_t at = 0;
  // ROHF (experimental, see rohf.hpp): one K over c, o, v for both spin blocks
  const Matrix Kr = rohf_ ? rohf::rotation(kappa, nocc_[0], nocc_[1], C[0].cols) : Matrix();
  for (std::size_t s = 0; s < nocc_.size(); ++s) {
    const std::size_t no = nocc_[s], n = C[s].cols;
    Matrix A(n, n), B(n, n);  // Cayley: U = (1 - K/2)^-1 (1 + K/2)
    for (std::size_t i = 0; i < n; ++i) A(i, i) = B(i, i) = 1.0;
    if (rohf_)
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) A(i, j) -= 0.5 * Kr(i, j), B(i, j) += 0.5 * Kr(i, j);
    for (std::size_t i = 0; i < no && !rohf_; ++i)
      for (std::size_t a = no; a < n; ++a, ++at) {
        const double k = 0.5 * kappa[at];
        A(a, i) = -k, A(i, a) = k, B(a, i) = k, B(i, a) = -k;
      }
    std::vector<lapack_int> piv(n);
    if (n > 0 && LAPACKE_dgesv(LAPACK_ROW_MAJOR, (lapack_int)n, (lapack_int)n, A.data(), (lapack_int)n, piv.data(),
                               B.data(), (lapack_int)n) != 0)
      throw std::runtime_error("TRAH: Cayley transform failed");
    out[s] = la::gemm(C[s], false, B, false);
  }
  return out;
}

void Trah::set_reference(const std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F) {
  Cref_ = C, Dref_ = D;
  if (rohf_) Fref_ = F;
  Foo_.resize(C.size()), Fvv_.resize(C.size());
  for (std::size_t s = 0; s < nocc_.size(); ++s) {
    const Matrix Co = columns(C[s], 0, nocc_[s]), Cv = columns(C[s], nocc_[s], C[s].cols);
    Foo_[s] = la::gemm(la::gemm(Co, true, F[s], false), false, Co, false);
    Fvv_[s] = la::gemm(la::gemm(Cv, true, F[s], false), false, Cv, false);
  }
  g_ = gradient(C, F, &hdiag_);
  model_terms_ = true;
  // the memory to these orbitals: V' = U_v V U_o^T with U = C^T S C_old per block (a projection where the occupied
  // spaces differ), then orthonormalised again
  // ROHF: the memory is not carried (its parameters are not the occupied-virtual blocks moved here)
  bool fits = !rohf_ && S_ && Cq_.size() == C.size() && !Q_.empty() && Q_[0].size() == g_.size();
  for (std::size_t s = 0; fits && s < C.size(); ++s) fits = Cq_[s].rows == C[s].rows && Cq_[s].cols == C[s].cols;
  std::vector<Vec> Q, W;
  if (fits) {
    std::vector<Matrix> Uo, Uv;
    for (std::size_t s = 0; s < C.size(); ++s) {
      const std::size_t no = nocc_[s], n = C[s].cols;
      const Matrix U = la::gemm(C[s], true, la::gemm(*S_, false, Cq_[s], false), false);
      Uo.push_back(Matrix(no, no)), Uv.push_back(Matrix(n - no, n - no));
      for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j) {
          if (i < no && j < no) Uo[s](i, j) = U(i, j);
          if (i >= no && j >= no) Uv[s](i - no, j - no) = U(i, j);
        }
    }
    auto move = [&](const Vec& v) {
      Vec out;
      out.reserve(v.size());
      std::size_t at = 0;
      for (std::size_t s = 0; s < C.size(); ++s) {
        const std::size_t no = nocc_[s], nv = C[s].cols - no;
        Matrix V(nv, no);
        for (std::size_t i = 0; i < no; ++i)
          for (std::size_t a = 0; a < nv; ++a) V(a, i) = v[at++];
        const Matrix Vn = la::gemm(la::gemm(Uv[s], false, V, false), false, Uo[s], true);
        for (std::size_t i = 0; i < no; ++i)
          for (std::size_t a = 0; a < nv; ++a) out.push_back(Vn(a, i));
      }
      return out;
    };
    for (std::size_t k = 0; k < Q_.size(); ++k) Q.push_back(move(Q_[k])), W.push_back(move(W_[k]));
  }
  Q_ = std::move(Q), W_ = std::move(W);
  orthonormalise();
  Cq_ = C;
}

// Gram-Schmidt of Q_ newest first, W_ following (W = (H - H0) Q is linear in Q). A vector that keeps less than half
// its norm is dropped, not normalised: that would amplify the error of an older product by the inverse.
void Trah::orthonormalise() {
  constexpr std::size_t kMemory = 40;
  std::vector<Vec> Q, W;
  for (std::size_t k = 0; k < Q_.size() && Q.size() < kMemory; ++k) {
    Vec& b = Q_[k];
    Vec& w = W_[k];
    const double n0 = norm(b);
    for (int pass = 0; pass < 2; ++pass)
      for (std::size_t l = 0; l < Q.size(); ++l) {
        const double c = dot(Q[l], b);
        for (std::size_t i = 0; i < b.size(); ++i) b[i] -= c * Q[l][i], w[i] -= c * W[l][i];
      }
    const double nb = norm(b);
    if (!(nb > 0.5 * n0) || nb < 1e-12) continue;
    scale(b, 1.0 / nb), scale(w, 1.0 / nb);
    Q.push_back(std::move(b)), W.push_back(std::move(w));
  }
  Q_ = std::move(Q), W_ = std::move(W);
}

void Trah::remember(Vec b, Vec w) {
  Q_.insert(Q_.begin(), std::move(b)), W_.insert(W_.begin(), std::move(w));
  orthonormalise();
}

void Trah::learn(const Vec& b, const Vec& Hb) {
  Vec w = hessian_vector(b, false);
  for (std::size_t i = 0; i < w.size(); ++i) w[i] = Hb[i] - w[i];
  remember(b, std::move(w));
}

// H0 v + Q W^T v + W Q^T v - Q (Q^T W) Q^T v: exact on span Q where the memory is exact (QW = Q^T W, symmetrised)
Vec Trah::model_product(const Vec& v, const Matrix& QW) {
  Vec Hv = hessian_vector(v, false);
  const std::size_t m = Q_.size();
  Vec c(m), d(m);
  for (std::size_t k = 0; k < m; ++k) c[k] = dot(Q_[k], v), d[k] = dot(W_[k], v);
  for (std::size_t k = 0; k < m; ++k) {
    double e = d[k];
    for (std::size_t l = 0; l < m; ++l) e -= QW(k, l) * c[l];
    for (std::size_t i = 0; i < v.size(); ++i) Hv[i] += e * Q_[k][i] + c[k] * W_[k][i];
  }
  return Hv;
}

Vec Trah::hessian_vector(const Vec& v, bool two_electron) {
  if (rohf_) return rohf_hessian_vector(v, two_electron);
  const std::size_t ns = nocc_.size();
  std::vector<Matrix> V(ns), Co(ns), Cv(ns), dD(ns), dF;
  std::size_t at = 0;
  for (std::size_t s = 0; s < ns; ++s) {
    const std::size_t no = nocc_[s], nv = Cref_[s].cols - no;
    Co[s] = columns(Cref_[s], 0, no), Cv[s] = columns(Cref_[s], no, Cref_[s].cols);
    V[s] = Matrix(nv, no);
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t a = 0; a < nv; ++a) V[s](a, i) = v[at++];
    const Matrix X = la::gemm(la::gemm(Cv[s], false, V[s], false), false, Co[s], true);
    dD[s] = X;
    for (std::size_t i = 0; i < X.rows; ++i)
      for (std::size_t j = 0; j < X.cols; ++j) dD[s](i, j) += X(j, i);
  }
  if (two_electron) model_.response(Dref_, dD, dF);
  else {
    dF.assign(ns, Matrix(Dref_[0].rows, Dref_[0].cols));
    model_terms_ = model_.term_response(Dref_, dD, dF);
  }
  Vec Hv;
  Hv.reserve(v.size());
  for (std::size_t s = 0; s < ns; ++s) {
    Matrix M = la::gemm(la::gemm(Cv[s], true, dF[s], false), false, Co[s], false);
    la::axpy(M, 1.0, la::gemm(Fvv_[s], false, V[s], false));
    la::axpy(M, -1.0, la::gemm(V[s], false, Foo_[s], false));
    for (std::size_t i = 0; i < M.cols; ++i)
      for (std::size_t a = 0; a < M.rows; ++a) Hv.push_back(fac_ * M(a, i));
  }
  return Hv;
}

Vec Trah::diagonal() const {
  Vec diag;
  for (std::size_t s = 0; s < nocc_.size(); ++s)
    for (std::size_t i = 0; i < Foo_[s].rows; ++i)
      for (std::size_t a = 0; a < Fvv_[s].rows; ++a) diag.push_back(fac_ * (Fvv_[s](a, a) - Foo_[s](i, i)));
  return rohf_ ? rohf::project(diag, nocc_[0], nocc_[1], Cref_[0].cols) : diag;
}

// ROHF (experimental, see rohf.hpp; NoSpherA2's hessian_vector under rohf): dC = C K with the whole shared K. Its (o,c)
// and (v,o) parts leave the density of one spin alone but enter the F terms, since F(v,c) of one spin alone does not
// vanish at an ROHF solution. H v = P^T of the unrestricted products fac (dC_v^T F C_o + C_v^T dF C_o + C_v^T F dC_o)
Vec Trah::rohf_hessian_vector(const Vec& v, bool two_electron) {
  const std::size_t n = Cref_[0].cols;
  const Matrix dC = la::gemm(Cref_[0], false, rohf::rotation(v, nocc_[0], nocc_[1], n), false);
  std::vector<Matrix> dD(2), dF;
  for (int s = 0; s < 2; ++s) {
    const Matrix X = la::gemm(columns(dC, 0, nocc_[s]), false, columns(Cref_[s], 0, nocc_[s]), true);
    dD[s] = X;
    for (std::size_t i = 0; i < X.rows; ++i)
      for (std::size_t j = 0; j < X.cols; ++j) dD[s](i, j) += X(j, i);
  }
  if (two_electron) model_.response(Dref_, dD, dF);
  else {
    dF.assign(2, Matrix(Dref_[0].rows, Dref_[0].cols));
    model_terms_ = model_.term_response(Dref_, dD, dF);
  }
  Vec Hv;
  for (int s = 0; s < 2; ++s) {
    const std::size_t no = nocc_[s];
    const Matrix Co = columns(Cref_[s], 0, no), Cv = columns(Cref_[s], no, n), dCo = columns(dC, 0, no), dCv = columns(dC, no, n);
    const Matrix FCo = la::gemm(Fref_[s], false, Co, false);
    Matrix M = la::gemm(dCv, true, FCo, false);
    Matrix T = la::gemm(dF[s], false, Co, false);
    la::axpy(T, 1.0, la::gemm(Fref_[s], false, dCo, false));
    la::axpy(M, 1.0, la::gemm(Cv, true, T, false));
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t a = 0; a < n - no; ++a) Hv.push_back(fac_ * M(a, i));
  }
  return rohf::project(Hv, nocc_[0], nocc_[1], n);
}

// NoSpherA2's trah_precondition: the diagonal, refined by up to kPcg conjugate-gradient steps on the Hessian without
// its two-electron part, whose products cost a perturbation response instead of a J/K build. That part is what the
// diagonal misses: a term like XCW's chi^2 is stiff along few directions. Davidson takes the exact product of
// whatever comes back, so this only decides how many J/K builds a step costs.
Vec Trah::precondition(const Vec& r, double shift, bool refine) {
  constexpr int kPcg = 10;
  constexpr double kPcgTol = 1e-2;
  Vec d(r.size()), x(r.size());
  for (std::size_t i = 0; i < r.size(); ++i) d[i] = std::max(hdiag_[i] - shift, 1e-2), x[i] = r[i] / d[i];
  if (!refine || (!model_terms_ && Q_.empty())) return x;
  const std::size_t m = Q_.size();
  Matrix QW(m, m);
  for (std::size_t k = 0; k < m; ++k)
    for (std::size_t l = 0; l <= k; ++l) QW(k, l) = QW(l, k) = 0.5 * (dot(Q_[k], W_[l]) + dot(Q_[l], W_[k]));
  Vec Ax = model_product(x, QW);
  // no response and no memory: the model Hessian is the orbital part the diagonal holds
  if (!model_terms_ && Q_.empty()) return x;
  Vec res(r.size()), z(r.size());
  for (std::size_t i = 0; i < r.size(); ++i) res[i] = r[i] - (Ax[i] - shift * x[i]), z[i] = res[i] / d[i];
  Vec p = z;
  double rz = dot(res, z);
  const double stop = kPcgTol * norm(r);
  for (int k = 0; k < kPcg && norm(res) > stop; ++k) {
    Vec Ap = model_product(p, QW);
    for (std::size_t i = 0; i < p.size(); ++i) Ap[i] -= shift * p[i];
    const double pAp = dot(p, Ap);
    if (!(pAp > 0)) break;
    const double a = rz / pAp;
    for (std::size_t i = 0; i < p.size(); ++i) x[i] += a * p[i], res[i] -= a * Ap[i], z[i] = res[i] / d[i];
    const double rzn = dot(res, z);
    for (std::size_t i = 0; i < p.size(); ++i) p[i] = z[i] + (rzn / rz) * p[i];
    rz = rzn;
  }
  return x;
}

Trah::Outcome Trah::step(double E, std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F) {
  const bool stepped = !kappa_.empty();
  // a step predicted to gain less than the noise of a Fock build cannot be judged by the energy: it keeps the
  // radius and is taken unless the rise is beyond any noise; the noise grows with the size of the energy
  const double noise = std::max(kNoise, 1e-10 * std::abs(E));
  const bool judged = -pred_ > noise;
  if (stepped && judged) trust_ = trust_update(trust_, norm(kappa_), pred_, E - Eref_, boundary_, noise);
  double kmax = 0;
  for (double k : kappa_) kmax = std::max(kmax, std::abs(k));
  if (stepped && E > Eref_ + (judged ? noise : kUnjudgedRise) && kmax > 1e-6) {
    ++rejected;
    model_.restore_terms();
    // a radius this small says the model is worthless at these orbitals: twice in a row and DIIS gets them back
    floored_ = trust_ <= kTrustMin * 1.000001 ? floored_ + 1 : 0;
    if (floored_ >= 2) {
      C = Cref_;
      reset();
      return Outcome::GiveUp;
    }
    // re-solved in the retained subspace: the Fock matrix now belongs to the rejected orbitals, no new products
    solve(false);
    C = rotate(Cref_, kappa_);
    model_.save_terms();
    return Outcome::Rejected;
  }
  floored_ = 0;
  Eref_ = E;
  set_reference(C, D, F);
  B_.clear(), HB_.clear();
  solve(true);
  C = rotate(Cref_, kappa_);
  model_.save_terms();
  return Outcome::Stepped;
}

// The lowest eigenvector of the augmented Hessian [[0, a g^T], [a g, H]] in the Davidson subspace B_ (H B_ in HB_),
// kappa = x / (a x0), with a >= 1 raised by bisection until |kappa| fits the trust radius. With `extend` the subspace
// grows by the preconditioned residual of (H - shift) kappa = -g until it is below a fraction of |g| that shrinks
// with it, or kMicroMax products; without, the retained subspace is re-solved at the current radius.
void Trah::solve(bool extend) {
  const Vec& g = g_;
  const double gnorm = norm(g);
  const double tol = std::max(gnorm * std::min(0.1, std::max(1e-3, std::sqrt(gnorm))), gtol_);
  auto add = [&](Vec b) {
    for (int pass = 0; pass < 2; ++pass)
      for (const Vec& Bk : B_) {
        const double c = dot(Bk, b);
        for (std::size_t i = 0; i < b.size(); ++i) b[i] -= c * Bk[i];
      }
    const double nb = norm(b);
    if (nb < 1e-10) return false;
    scale(b, 1.0 / nb);
    HB_.push_back(hessian_vector(b));
    learn(b, HB_.back());
    B_.push_back(std::move(b));
    return true;
  };
  // a gradient below the threshold only needs the step that settles the density (no Fock build); likewise a
  // re-solve without a subspace
  if (B_.empty() && (!extend || gnorm < tol)) {
    kappa_ = precondition(g, 0);
    scale(kappa_, -1.0);
    const double kn = norm(kappa_);
    if (kn > trust_) scale(kappa_, trust_ / kn);
    pred_ = 0;
    for (std::size_t i = 0; i < g.size(); ++i) pred_ += g[i] * kappa_[i] + 0.5 * hdiag_[i] * kappa_[i] * kappa_[i];
    boundary_ = false;
    return;
  }
  if (extend && B_.empty()) {
    Vec x = precondition(g, 0, true);
    scale(x, -1.0);
    add(std::move(x));
  }
  Matrix Hs;
  Vec gs, xs;
  double shift = 0, x0 = 1, alpha = 1;
  auto reduced = [&](double a) {
    const std::size_t m = gs.size();
    Matrix A(m + 1, m + 1);
    for (std::size_t i = 0; i < m; ++i) {
      A(0, i + 1) = A(i + 1, 0) = a * gs[i];
      for (std::size_t j = 0; j < m; ++j) A(i + 1, j + 1) = Hs(i, j);
    }
    Vec w;
    const Matrix U = la::eigh(A, w);
    shift = w[0], x0 = U(0, 0);
    xs.resize(m);
    for (std::size_t i = 0; i < m; ++i) xs[i] = U(i + 1, 0);
    return std::abs(x0) > 1e-14 ? norm(xs) / (a * std::abs(x0)) : std::numeric_limits<double>::infinity();
  };
  int micro = 0;
  Vec kappa, Hk;
  for (;;) {
    const std::size_t m = B_.size();
    Hs = Matrix(m, m), gs.assign(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
      gs[i] = dot(B_[i], g);
      for (std::size_t j = 0; j <= i; ++j) Hs(i, j) = Hs(j, i) = 0.5 * (dot(B_[i], HB_[j]) + dot(B_[j], HB_[i]));
    }
    alpha = 1;
    double knorm = reduced(alpha);
    boundary_ = knorm > trust_;
    if (boundary_) {  // |kappa| falls monotonically with a: bracket, then bisect on log a
      double lo = 1, hi = 1;
      while (hi < 1e8 && reduced(hi) > trust_) lo = hi, hi *= 2;
      for (int it = 0; it < 60 && hi / lo > 1 + 1e-6; ++it) {
        const double mid = std::sqrt(lo * hi);
        if (reduced(mid) > trust_) lo = mid; else hi = mid;
      }
      alpha = hi;
      knorm = reduced(alpha);
    }
    kappa.assign(g.size(), 0.0), Hk.assign(g.size(), 0.0);
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t k = 0; k < g.size(); ++k) kappa[k] += xs[i] * B_[i][k], Hk[k] += xs[i] * HB_[i][k];
    if (std::isfinite(knorm)) {
      double f = 1.0 / (alpha * x0);
      if (knorm > trust_) f *= trust_ / knorm;  // the bisection tolerance may leave the step a hair outside
      scale(kappa, f), scale(Hk, f);
    } else {
      // no finite step from the subspace: the preconditioned gradient scaled into the radius; its curvature from
      // a product only while the Fock matrix belongs to the reference orbitals
      kappa = precondition(g, 0);
      scale(kappa, -trust_ / norm(kappa));
      if (extend) Hk = hessian_vector(kappa);
      else for (std::size_t i = 0; i < g.size(); ++i) Hk[i] = hdiag_[i] * kappa[i];
      boundary_ = true;
    }
    Vec r(g.size());
    for (std::size_t i = 0; i < g.size(); ++i) r[i] = g[i] + Hk[i] - shift * kappa[i];
    if (!extend || norm(r) < tol || micro >= kMicroMax) break;
    scale(r, -1.0);
    if (!add(precondition(r, shift, true))) break;
    ++micro;
  }
  kappa_ = std::move(kappa);
  pred_ = dot(g, kappa_) + 0.5 * dot(kappa_, Hk);
}

std::vector<Matrix> Trah::preview(const std::vector<Matrix>& C, const std::vector<Matrix>& F) const {
  Vec hd;
  Vec k = gradient(C, F, &hd);
  for (std::size_t i = 0; i < k.size(); ++i) k[i] = -k[i] / hd[i];
  const double kn = norm(k);
  if (kn > trust_) scale(k, trust_ / kn);
  const std::vector<Matrix> Cn = rotate(C, k);
  std::vector<Matrix> D(C.size());
  for (std::size_t s = 0; s < C.size(); ++s) {
    const Matrix Co = columns(Cn[s], 0, nocc_[s]);
    D[s] = la::gemm(Co, false, Co, true);
  }
  return D;
}

double Trah::lowest_eigenvalue() {
  const std::size_t nrot = g_.size();
  if (nrot == 0) return std::numeric_limits<double>::quiet_NaN();
  const Vec diag = diagonal();
  std::vector<Vec> B, HB;
  std::mt19937 rng(7);
  std::normal_distribution<double> gauss;
  Vec b(nrot);
  for (double& x : b) x = 1e-2 * gauss(rng);  // off the symmetry of the lowest diagonal element
  b[std::min_element(diag.begin(), diag.end()) - diag.begin()] += 1.0;
  double theta = 0;
  for (int it = 0; it < 60; ++it) {
    for (int pass = 0; pass < 2; ++pass)
      for (const Vec& Bk : B) {
        const double c = dot(Bk, b);
        for (std::size_t i = 0; i < nrot; ++i) b[i] -= c * Bk[i];
      }
    const double nb = norm(b);
    if (nb < 1e-10) break;
    scale(b, 1.0 / nb);
    HB.push_back(hessian_vector(b));
    learn(b, HB.back());
    B.push_back(b);
    const std::size_t m = B.size();
    Matrix Hs(m, m);
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t j = 0; j <= i; ++j) Hs(i, j) = Hs(j, i) = 0.5 * (dot(B[i], HB[j]) + dot(B[j], HB[i]));
    Vec w;
    const Matrix U = la::eigh(Hs, w);
    theta = w[0];
    Vec r(nrot, 0.0);
    for (std::size_t j = 0; j < m; ++j)
      for (std::size_t i = 0; i < nrot; ++i) r[i] += U(j, 0) * (HB[j][i] - theta * B[j][i]);
    if (norm(r) < 1e-5) break;
    for (std::size_t i = 0; i < nrot; ++i) {
      const double d = diag[i] - theta;
      b[i] = -r[i] / (std::abs(d) > 1e-2 ? d : (d < 0 ? -1e-2 : 1e-2));
    }
  }
  return theta;
}

Trah::Mode Trah::lowest_mode(int starts, double tol, int max_products, bool saddle_stop) {
  Mode out;
  const std::size_t nrot = g_.size();
  if (nrot == 0) return out;
  std::vector<Vec> B, HB;
  auto add = [&](Vec b) {
    for (int pass = 0; pass < 2; ++pass)
      for (const Vec& Bk : B) {
        const double c = dot(Bk, b);
        for (std::size_t i = 0; i < nrot; ++i) b[i] -= c * Bk[i];
      }
    const double nb = norm(b);
    if (nb < 1e-10) return false;
    scale(b, 1.0 / nb);
    HB.push_back(hessian_vector(b));
    learn(b, HB.back());
    B.push_back(std::move(b));
    ++out.products;
    return true;
  };
  // the starts at the smallest diagonal elements, unfloored: an orbital pair out of aufbau order comes first
  const Vec diag = diagonal();
  std::vector<std::size_t> order(nrot);
  std::iota(order.begin(), order.end(), std::size_t(0));
  const std::size_t k0 = std::min<std::size_t>(std::max(starts, 1), nrot);
  std::partial_sort(order.begin(), order.begin() + k0, order.end(), [&](std::size_t a, std::size_t b) { return diag[a] < diag[b]; });
  std::mt19937 rng(7);
  std::normal_distribution<double> gauss;
  for (std::size_t k = 0; k < k0; ++k) {
    Vec b(nrot);
    for (double& x : b) x = 1e-2 * gauss(rng) / std::sqrt(double(nrot));
    b[order[k]] += 1.0;
    add(std::move(b));
  }
  while (!B.empty()) {
    const std::size_t m = B.size();
    Matrix Hs(m, m);
    for (std::size_t i = 0; i < m; ++i)
      for (std::size_t j = 0; j <= i; ++j) Hs(i, j) = Hs(j, i) = 0.5 * (dot(B[i], HB[j]) + dot(B[j], HB[i]));
    Vec w;
    const Matrix U = la::eigh(Hs, w);
    const double theta = w[0];
    Vec x(nrot, 0.0), r(nrot, 0.0);
    for (std::size_t j = 0; j < m; ++j)
      for (std::size_t i = 0; i < nrot; ++i) x[i] += U(j, 0) * B[j][i], r[i] += U(j, 0) * (HB[j][i] - theta * B[j][i]);
    out.value = theta, out.residual = norm(r), out.vector = std::move(x);
    if (out.residual < tol || (saddle_stop && theta < -1e-4 && out.residual < -0.25 * theta) || out.products >= max_products) break;
    // Jacobi on the diagonal: the refined preconditioner would not do here, every Davidson vector is learned into the
    // J/K memory, so the model is exact on span B and (H_model - theta)^-1 r returns the Ritz vector itself
    for (std::size_t i = 0; i < nrot; ++i) {
      const double d = diag[i] - theta;
      r[i] = -r[i] / (std::abs(d) > 1e-2 ? d : (d < 0 ? -1e-2 : 1e-2));
    }
    if (!add(std::move(r))) break;
  }
  return out;
}

}  // namespace dusk
