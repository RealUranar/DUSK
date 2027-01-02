#include "scf/trah.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "scf/rohf.hpp"

namespace dusk {
namespace {

// occ::qm::SecondOrderSettings
constexpr double kTrustMax = 1.0, kTrustFirst = 0.5, kTrustMin = 1e-4, kModelErrorShare = 0.1, kNoise = 1e-8;
constexpr double kUnjudgedRise = 1e-6;  // NoSpherA2: a step predicted to gain less than the noise is taken unless E rises this much
constexpr int kMicroMax = 100;  // 30 never resolved the soft orbital rotation (curvature ~1e-6) of open-shell CoF, TiBr, CrS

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

// C_o^T F C and, in e, the diagonal of C^T F C
Matrix occupied_rows(const Matrix& C, const Matrix& F, std::size_t no, Vec& e) {
  const Matrix FC = la::gemm(F, false, C, false);
  e.assign(C.cols, 0.0);
  for (std::size_t i = 0; i < C.rows; ++i)
    for (std::size_t j = 0; j < C.cols; ++j) e[j] += C(i, j) * FC(i, j);
  return la::gemm(columns(C, 0, no), true, FC, false);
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
  kappa_.clear(), B_.clear(), HB_.clear(), H0B_.clear();
}

Vec Trah::gradient(const std::vector<Matrix>& C, const std::vector<Matrix>& F, Vec* hdiag, std::vector<Matrix>* Foo, std::vector<Vec>* eps) const {
  Vec g;
  if (hdiag) hdiag->clear();
  for (std::size_t s = 0; s < nocc_.size(); ++s) {
    const std::size_t no = nocc_[s], nmo = C[s].cols;
    Vec e;
    const Matrix M = occupied_rows(C[s], F[s], no, e);
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t a = no; a < nmo; ++a) {
        g.push_back(fac_ * M(i, a));
        // floored so that a near-degenerate pair cannot blow up the step
        if (hdiag) hdiag->push_back(fac_ * std::max(e[a] - e[i], 0.02));
      }
    if (Foo) Foo->push_back(columns(M, 0, no)), eps->push_back(std::move(e));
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
    // Cayley: U = (1 - K/2)^-1 (1 + K/2)
    if (!rohf_) {  // = 2 (1 - K/2)^-1 - 1, K/2 = [0 -x; x^T 0]: Z = (C_o + C_v x^T) (1 + x x^T)^-1 gives 2 Z - C_o, C_v - 2 Z x
      Matrix x(no, n - no), W(no, no), Z = columns(C[s], 0, no);
      for (double& k : x.a) k = 0.5 * kappa[at++];
      Matrix A = la::gemm(x, false, x, true);
      for (std::size_t i = 0; i < no; ++i) A(i, i) += 1.0, W(i, i) = 1.0;
      blas::gesv((int)no, A.data(), W.data());  // positive definite
      la::axpy(Z, 1.0, la::gemm(columns(C[s], no, n), false, x, true));
      Z = la::gemm(Z, false, W, false);
      const Matrix Zx = la::gemm(Z, false, x, false);
      out[s] = C[s];
      for (std::size_t i = 0; i < Z.rows; ++i) {
        for (std::size_t j = 0; j < no; ++j) out[s](i, j) = 2 * Z(i, j) - C[s](i, j);
        for (std::size_t a = no; a < n; ++a) out[s](i, a) -= 2 * Zx(i, a - no);
      }
      continue;
    }
    Matrix A(n, n), B(n, n);
    for (std::size_t i = 0; i < n; ++i) A(i, i) = B(i, i) = 1.0;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) A(i, j) -= 0.5 * Kr(i, j), B(i, j) += 0.5 * Kr(i, j);
    if (blas::gesv((int)n, A.data(), B.data()) != 0)
      throw std::runtime_error("TRAH: Cayley transform failed");
    out[s] = la::gemm(C[s], false, B, false);
  }
  return out;
}

void Trah::set_reference(const std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F) {
  Cref_ = C, Dref_ = D, Fref_ = F;
  Foo_.clear(), eps_.clear();
  g_ = gradient(C, F, &hdiag_, &Foo_, &eps_);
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

namespace {
constexpr std::size_t kPanel = 512;

// V_j <- sum_k V_(keep[k]) T(k, j), the other vectors dropped; in panels, so in place. Cut independently of the threads
void combine(std::vector<Vec>& V, const std::vector<std::size_t>& keep, const Matrix& T, int threads) {
  const std::size_t m = T.rows, c = T.cols, n = c ? V[0].size() : 0;
  const blas::Aligned space(threads * (m + c) * kPanel);  // here, not in the region: an exception must not leave it
#pragma omp parallel num_threads(threads) if (n * m > 50000)
  {
    blas::ThreadScope serial_blas(1);
    double *in = space.p + omp_get_thread_num() * (m + c) * kPanel, *out = in + m * kPanel;
#pragma omp for schedule(static)
    for (std::size_t at = 0; at < n; at += kPanel) {
      const std::size_t len = std::min(kPanel, n - at);
      for (std::size_t k = 0; k < m; ++k) std::copy_n(V[keep[k]].data() + at, len, in + k * len);
      cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)c, (int)len, (int)m, 1.0, T.data(), (int)c, in, (int)len, 0.0, out, (int)len);
      for (std::size_t j = 0; j < c; ++j) std::copy_n(out + j * len, len, V[keep[j]].data() + at);
    }
  }
  for (std::size_t j = 0; j < c; ++j)
    if (keep[j] != j) V[j] = std::move(V[keep[j]]);
  V.resize(c);
}

// Upper triangle of V_i . V_j. Summed in a fixed number of parts: the same bits with any number of threads
Matrix gram(const std::vector<Vec>& V, int threads) {
  const std::size_t n = V[0].size(), m = V.size(), panels = (n + kPanel - 1) / kPanel, parts = std::min<std::size_t>(panels, 64);
  std::vector<Matrix> G(parts, Matrix(m, m));
  const blas::Aligned space(threads * m * kPanel);
#pragma omp parallel num_threads(threads) if (n * m > 50000)
  {
    blas::ThreadScope serial_blas(1);
    double* in = space.p + omp_get_thread_num() * m * kPanel;
#pragma omp for schedule(static)
    for (std::size_t q = 0; q < parts; ++q) {
      for (std::size_t at = q * panels / parts * kPanel; at < std::min(n, (q + 1) * panels / parts * kPanel); at += kPanel) {
        const std::size_t len = std::min(kPanel, n - at);
        for (std::size_t k = 0; k < m; ++k) std::copy_n(V[k].data() + at, len, in + k * len);
        cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans, (int)m, (int)len, 1.0, in, (int)len, 1.0, G[q].data(), (int)m);
      }
    }
  }
  Matrix S(m, m);
  for (const Matrix& g : G) la::axpy(S, 1.0, g);
  return S;
}

}  // namespace

// Gram-Schmidt of Q_ newest first, W_ following (W = (H - H0) Q is linear in Q). A vector that keeps less than half
// its norm is dropped, not normalised: that would amplify the error of an older product by the inverse.
// Done on the matrix G of the scalar products (Cholesky, G = R^T R with a dropped vector left out), then all vectors at once
// with T = R^-1. Repeated until the vectors came in orthonormal to 1e-8, which leaves rounding: twice as a rule.
void Trah::orthonormalise() {
  constexpr std::size_t kMemory = 40;
  if (Q_.empty()) return;
  Timer tm("trah_orthonormalise");
  const int threads = model_.threads();
  std::vector<std::size_t> kept;  // Q_ = (the vectors kept of those that came in) Tw: W_ is transformed once, at the end
  Matrix Tw;
  for (int pass = 0; pass < 5 && !Q_.empty(); ++pass) {
    const Matrix G = gram(Q_, threads);
    const std::size_t m = Q_.size();
    double off = 0;
    for (std::size_t k = 0; k < m; ++k)
      for (std::size_t l = 0; l <= k; ++l) off = std::max(off, std::abs(G(l, k) - (l == k ? 1.0 : 0.0)));
    std::vector<std::size_t> keep;
    Matrix R(m, m), T(m, m);  // R(l, k), T(l, k): l-th kept vector, k-th kept vector
    for (std::size_t k = 0; k < m && keep.size() < kMemory; ++k) {
      const std::size_t c = keep.size();
      double d = G(k, k);
      for (std::size_t l = 0; l < c; ++l) {
        double r = G(keep[l], k);
        for (std::size_t j = 0; j < l; ++j) r -= R(j, l) * R(j, c);
        R(l, c) = r / R(l, l);
        d -= R(l, c) * R(l, c);
      }
      const double nb = std::sqrt(std::max(d, 0.0));
      if (!(d > 0.25 * G(k, k)) || nb < 1e-12 || !std::isfinite(nb)) continue;
      R(c, c) = nb;
      for (std::size_t j = 0; j < c; ++j) {
        double t = 0;
        for (std::size_t l = j; l < c; ++l) t -= T(j, l) * R(l, c);
        T(j, c) = t / nb;
      }
      T(c, c) = 1.0 / nb;
      keep.push_back(k);
    }
    const std::size_t c = keep.size();
    Matrix Tc(c, c);
    for (std::size_t j = 0; j < c; ++j)
      for (std::size_t k = j; k < c; ++k) Tc(j, k) = T(j, k);
    combine(Q_, keep, Tc, threads);
    if (pass == 0) {
      kept = keep, Tw = std::move(Tc);
    } else {
      Matrix B(Tw.rows, c);
      for (std::size_t i = 0; i < Tw.rows; ++i)
        for (std::size_t j = 0; j < c; ++j) B(i, j) = Tw(i, keep[j]);
      Tw = la::gemm(B, false, Tc, false);
    }
    if (off < 1e-8) break;
  }
  combine(W_, kept, Tw, threads);
}

void Trah::remember(Vec b, Vec w) {
  Q_.insert(Q_.begin(), std::move(b)), W_.insert(W_.begin(), std::move(w));
  orthonormalise();
}

Vec Trah::learn(const Vec& b, Vec H0b) {
  Vec w = hessian_vector(b, TwoElectron::Full, false);
  for (std::size_t i = 0; i < w.size(); ++i) H0b[i] += w[i];
  remember(b, std::move(w));
  return H0b;
}

// H0 v + Q W^T v + W Q^T v - Q (Q^T W) Q^T v: exact on span Q where the memory is exact (QW = Q^T W, symmetrised)
Vec Trah::model_product(const Vec& v, const Matrix& QW, Vec& H0v) {
  Vec Hv = H0v = hessian_vector(v, TwoElectron::None);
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

Vec Trah::hessian_vector(const Vec& v, TwoElectron kind, bool model) {
  const bool two_electron = kind == TwoElectron::Full;
  if (rohf_) return rohf_hessian_vector(v, two_electron, model);
  const std::size_t ns = nocc_.size();
  std::vector<Matrix> V(ns), Co(ns), Cv(ns), Y(ns), dD(ns), dF;
  std::size_t at = 0;
  for (std::size_t s = 0; s < ns; ++s) {
    const std::size_t no = nocc_[s], nv = Cref_[s].cols - no;
    Co[s] = columns(Cref_[s], 0, no), Cv[s] = columns(Cref_[s], no, Cref_[s].cols);
    V[s] = Matrix(no, nv);
    std::copy_n(v.begin() + at, no * nv, V[s].a.begin()), at += no * nv;
    Y[s] = la::gemm(Cv[s], false, V[s], true);
    const Matrix X = la::gemm(Y[s], false, Co[s], true);
    dD[s] = X;
    la::add_transposed(dD[s], 1.0, X);
  }
  if (kind == TwoElectron::Model) model_.model_response(Co, Y, dD, dF);
  else if (two_electron) model_.response(Dref_, dD, dF, false, 0, &Co, &Y, model);
  else {
    dF.assign(ns, Matrix(Dref_[0].rows, Dref_[0].cols));
    model_terms_ = model_.term_response(Dref_, dD, dF);
  }
  Vec Hv;
  Hv.reserve(v.size());
  for (std::size_t s = 0; s < ns; ++s) {
    if (kind != TwoElectron::Model) dF[s] = la::gemm(dF[s], false, Co[s], false);  // as model_response gives it
    if (model) la::axpy(dF[s], 1.0, la::gemm(Fref_[s], false, Y[s], false));
    Matrix M = la::gemm(dF[s], true, Cv[s], false);
    if (model) la::axpy(M, -1.0, la::gemm(Foo_[s], false, V[s], false));
    for (double m : M.a) Hv.push_back(fac_ * m);
  }
  return Hv;
}

Vec Trah::diagonal() const {
  Vec diag;
  for (std::size_t s = 0; s < nocc_.size(); ++s)
    for (std::size_t i = 0; i < Foo_[s].rows; ++i)
      for (std::size_t a = Foo_[s].rows; a < eps_[s].size(); ++a) diag.push_back(fac_ * (eps_[s][a] - eps_[s][i]));
  return rohf_ ? rohf::project(diag, nocc_[0], nocc_[1], Cref_[0].cols) : diag;
}

// ROHF (experimental, see rohf.hpp; NoSpherA2's hessian_vector under rohf): dC = C K with the whole shared K. Its (o,c)
// and (v,o) parts leave the density of one spin alone but enter the F terms, since F(v,c) of one spin alone does not
// vanish at an ROHF solution. H v = P^T of the unrestricted products fac (dC_v^T F C_o + C_v^T dF C_o + C_v^T F dC_o)
Vec Trah::rohf_hessian_vector(const Vec& v, bool two_electron, bool model) {
  const std::size_t n = Cref_[0].cols;
  const Matrix dC = la::gemm(Cref_[0], false, rohf::rotation(v, nocc_[0], nocc_[1], n), false);
  std::vector<Matrix> dD(2), dF, Co(2), Y(2);
  for (int s = 0; s < 2; ++s) {
    Co[s] = columns(Cref_[s], 0, nocc_[s]), Y[s] = columns(dC, 0, nocc_[s]);
    const Matrix X = la::gemm(Y[s], false, Co[s], true);
    dD[s] = X;
    for (std::size_t i = 0; i < X.rows; ++i)
      for (std::size_t j = 0; j < X.cols; ++j) dD[s](i, j) += X(j, i);
  }
  if (two_electron) model_.response(Dref_, dD, dF, false, 0, &Co, &Y, model);
  else {
    dF.assign(2, Matrix(Dref_[0].rows, Dref_[0].cols));
    model_terms_ = model_.term_response(Dref_, dD, dF);
  }
  Vec Hv;
  for (int s = 0; s < 2; ++s) {
    const std::size_t no = nocc_[s];
    const Matrix Co = columns(Cref_[s], 0, no), Cv = columns(Cref_[s], no, n), dCo = columns(dC, 0, no), dCv = columns(dC, no, n);
    const Matrix FCo = la::gemm(Fref_[s], false, Co, false);
    Matrix M(n - no, no);
    if (model) M = la::gemm(dCv, true, FCo, false);
    Matrix T = la::gemm(dF[s], false, Co, false);
    if (model) la::axpy(T, 1.0, la::gemm(Fref_[s], false, dCo, false));
    la::axpy(M, 1.0, la::gemm(Cv, true, T, false));
    for (std::size_t i = 0; i < no; ++i)
      for (std::size_t a = 0; a < n - no; ++a) Hv.push_back(fac_ * M(a, i));
  }
  return rohf::project(Hv, nocc_[0], nocc_[1], n);
}

// NoSpherA2's trah_precondition: the diagonal, refined by up to refine_steps_ (Options::trah_refine_steps, 10)
// conjugate-gradient steps on the Hessian without its two-electron part, whose products cost a perturbation response instead of a J/K build. That part is what the
// diagonal misses: a term like XCW's chi^2 is stiff along few directions. Davidson takes the exact product of
// whatever comes back, so this only decides how many J/K builds a step costs.
// With an XC functional and no perturbation response the refinement would rest on the memory alone, and there it costs
// products: the XC kernel depends on the density, so the memory carried from earlier references is stale. Solver
// response builds with it / with the diagonal (second_order = On from SAD, RI): alanine def2-SVP r2SCAN 41/24, PBE 50/27,
// B3LYP 27/24, def2-TZVP r2SCAN 40/26, gly3 r2SCAN 19/12; small molecules lose a few (water 7/9-10, benzene 9/10)
// where the memory spans much of the rotation space (docs/performance.md, U10). HF keeps it (J/K do not depend on the
// density; alanine 11 against 13).
Vec Trah::precondition(const Vec& r, double shift, bool refine, Vec* H0x) {
  if (refine && refine_steps_ > 0 && model_.has_model()) {
    if (H0x) H0x->clear();
    return model_solve(r, shift);
  }
  constexpr double kPcgTol = 1e-2;
  Vec d(r.size()), x(r.size());
  for (std::size_t i = 0; i < r.size(); ++i) d[i] = std::max(hdiag_[i] - shift, 1e-2), x[i] = r[i] / d[i];
  // model_terms_ is known after the first model product at a reference (set_reference assumes terms)
  const bool memory_only = !model_terms_ && (Q_.empty() || model_.has_xc());
  if (!refine || refine_steps_ == 0 || memory_only) return x;
  Timer tm("trah_precondition");
  const std::size_t m = Q_.size();
  Matrix QW(m, m);
  for (std::size_t k = 0; k < m; ++k)
    for (std::size_t l = 0; l <= k; ++l) QW(k, l) = QW(l, k) = 0.5 * (dot(Q_[k], W_[l]) + dot(Q_[l], W_[k]));
  Vec h, Ax = model_product(x, QW, h);
  // no response and no memory (or, with XC, a stale one): the diagonal, as above
  if (!model_terms_ && (Q_.empty() || model_.has_xc())) return x;
  if (H0x) *H0x = h;
  Vec res(r.size()), z(r.size());
  for (std::size_t i = 0; i < r.size(); ++i) res[i] = r[i] - (Ax[i] - shift * x[i]), z[i] = res[i] / d[i];
  Vec p = z;
  double rz = dot(res, z);
  const double stop = kPcgTol * norm(r);
  for (int k = 0; k < refine_steps_ && norm(res) > stop; ++k) {
    Vec Ap = model_product(p, QW, h);
    for (std::size_t i = 0; i < p.size(); ++i) Ap[i] -= shift * p[i];
    const double pAp = dot(p, Ap);
    if (!(pAp > 0)) break;
    const double a = rz / pAp;
    for (std::size_t i = 0; i < p.size(); ++i) x[i] += a * p[i], res[i] -= a * Ap[i], z[i] = res[i] / d[i];
    for (std::size_t i = 0; H0x && i < p.size(); ++i) (*H0x)[i] += a * h[i];
    const double rzn = dot(res, z);
    for (std::size_t i = 0; i < p.size(); ++i) p[i] = z[i] + (rzn / rz) * p[i];
    rz = rzn;
  }
  return x;
}

// Preconditioned conjugate gradients, the residual in the norm of the inverse diagonal (|r| itself is all core orbitals for a
// rough gradient). The model is rough: kTol 0.05 to 0.2 and more steps gave the same iteration counts (56 cases)
Vec Trah::model_solve(const Vec& r, double shift) {
  constexpr int kSteps = 10;
  constexpr double kTol = 0.1;
  Timer tm("trah_precondition");
  Vec d(r.size()), x(r.size(), 0.0), res = r, z(r.size());
  for (std::size_t i = 0; i < r.size(); ++i) d[i] = std::max(hdiag_[i] - shift, 1e-2), z[i] = res[i] / d[i];
  Vec p = z;
  double rz = dot(res, z);
  const double stop = kTol * kTol * rz;
  for (int k = 0; k < kSteps && rz > stop; ++k) {
    Vec Ap = hessian_vector(p, TwoElectron::Model);
    for (std::size_t i = 0; i < p.size(); ++i) Ap[i] -= shift * p[i];
    const double pAp = dot(p, Ap);
    if (!(pAp > 0)) {
      if (k == 0) x = z;
      break;
    }
    const double a = rz / pAp;
    for (std::size_t i = 0; i < p.size(); ++i) x[i] += a * p[i], res[i] -= a * Ap[i], z[i] = res[i] / d[i];
    const double rzn = dot(res, z);
    for (std::size_t i = 0; i < p.size(); ++i) p[i] = z[i] + (rzn / rz) * p[i];
    rz = rzn;
  }
  if (!model_.symmetric_steps() || !S_) return x;
  // the products above are in single precision, and their rounding takes x out of the invariant rotations. An energy from
  // skeleton matrices is linear in the density's asymmetry (1.4e-8 Eh for benzene HF without this), and above
  // kDensityAsymmetry the run would lose the symmetry
  std::size_t at = 0;
  for (std::size_t s = 0; s < nocc_.size(); ++s) {
    const Matrix &C = Cref_[s], Co = columns(C, 0, nocc_[s]), Cv = columns(C, nocc_[s], C.cols);
    Matrix V(Cv.cols, Co.cols);
    std::size_t from = at;
    for (std::size_t i = 0; i < V.cols; ++i)
      for (std::size_t a = 0; a < V.rows; ++a) V(a, i) = x[from++];
    Matrix X = la::gemm(la::gemm(Cv, false, V, false), false, Co, true);
    model_.invariant_step(X);
    V = la::gemm(la::gemm(la::gemm(*S_, false, Cv, false), true, X, false), false, la::gemm(*S_, false, Co, false), false);
    for (std::size_t i = 0; i < V.cols; ++i)
      for (std::size_t a = 0; a < V.rows; ++a) x[at++] = V(a, i);
  }
  return x;
}

Trah::Outcome Trah::step(double E, std::vector<Matrix>& C, const std::vector<Matrix>& D, const std::vector<Matrix>& F, double floor) {
  const bool stepped = !kappa_.empty();
  // a step predicted to gain less than the noise of a Fock build cannot be judged by the energy: it keeps the
  // radius and is taken unless the rise is beyond any noise; the noise grows with the size of the energy
  const double noise = std::max({kNoise, 1e-10 * std::abs(E), floor});
  const bool judged = -pred_ > noise;
  if (stepped && judged) trust_ = trust_update(trust_, norm(kappa_), pred_, E - Eref_, boundary_, noise);
  double kmax = 0;
  for (double k : kappa_) kmax = std::max(kmax, std::abs(k));
  if (stepped && E > Eref_ + (judged ? noise : kUnjudgedRise) && kmax > 1e-6) {
    ++rejected;
    // trust_update only sees judged steps: without this the re-solve below repeats the rejected step forever
    if (!judged) trust_ = std::max(kTrustMin, 0.25 * std::min(trust_, norm(kappa_)));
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
  // taken although E rose: a smaller radius, or along a flat direction (the hole of OH about the axis) the same step
  // goes back and forth until the iterations run out
  if (stepped && !judged && E > Eref_ + noise) trust_ = std::max(kTrustMin, 0.5 * std::min(trust_, norm(kappa_)));
  floored_ = 0;
  Eref_ = E;
  set_reference(C, D, F);
  B_.clear(), HB_.clear(), H0B_.clear();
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
  // h = H0 b where the preconditioner knows it: linear in b, so it follows b through the orthogonalisation without
  // another perturbation response
  auto add = [&](Vec b, Vec h) {
    const double n0 = norm(b);
    for (int pass = 0; pass < 2; ++pass)
      for (std::size_t k = 0; k < B_.size(); ++k) {
        const double c = dot(B_[k], b);
        for (std::size_t i = 0; i < b.size(); ++i) b[i] -= c * B_[k][i];
        for (std::size_t i = 0; i < h.size(); ++i) h[i] -= c * H0B_[k][i];
      }
    const double nb = norm(b);
    if (nb < 1e-10) return false;
    if (nb < 0.5 * n0) h.clear();  // mostly cancelled: its error would grow by n0 / nb
    scale(b, 1.0 / nb), scale(h, 1.0 / nb);
    if (h.empty()) h = hessian_vector(b, TwoElectron::None);
    HB_.push_back(learn(b, h));
    H0B_.push_back(std::move(h));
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
    Vec h, x = precondition(g, 0, true, &h);
    scale(x, -1.0), scale(h, -1.0);
    add(std::move(x), std::move(h));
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
    Vec h, x = precondition(r, shift, true, &h);
    if (!add(std::move(x), std::move(h))) break;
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

double Trah::lowest_eigenvalue(bool* converged, int max_products) {
  if (converged) *converged = false;
  const std::size_t nrot = g_.size();
  if (nrot == 0) {
    if (converged) *converged = true;  // nothing to rotate: no value, nothing to flag
    return std::numeric_limits<double>::quiet_NaN();
  }
  const Vec diag = diagonal();
  std::vector<Vec> B, HB;
  std::mt19937 rng(7);
  std::normal_distribution<double> gauss;
  Vec b(nrot);
  // off the symmetry of the lowest diagonal element by noise of norm ~1e-2 (as lowest_mode). Not 1e-2 per element: on
  // alanine def2-SVP (2280 rotations) that was norm 0.48 over all pairs, the first Ritz value 4.5 against a smallest
  // diagonal element of 0.36 (PBE), the Jacobi corrections amplified the pairs near it, and the Davidson ended at its
  // 60 products with residual 1.8 and a reported eigenvalue of 4.0 (U10)
  for (double& x : b) x = 1e-2 * gauss(rng) / std::sqrt(double(nrot));
  b[std::min_element(diag.begin(), diag.end()) - diag.begin()] += 1.0;
  double theta = 0;
  for (int it = 0; it < max_products; ++it) {
    for (int pass = 0; pass < 2; ++pass)
      for (const Vec& Bk : B) {
        const double c = dot(Bk, b);
        for (std::size_t i = 0; i < nrot; ++i) b[i] -= c * Bk[i];
      }
    const double nb = norm(b);
    if (nb < 1e-10) {
      if (converged) *converged = true;  // the subspace is invariant under H
      break;
    }
    scale(b, 1.0 / nb);
    HB.push_back(learn(b, hessian_vector(b, TwoElectron::None)));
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
    if (norm(r) < 1e-5) {
      if (converged) *converged = true;
      break;
    }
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
    HB.push_back(learn(b, hessian_vector(b, TwoElectron::None)));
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
