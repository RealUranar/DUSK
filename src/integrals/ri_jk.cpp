#include <mkl_cblas.h>
#include <mkl_service.h>
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <optional>

#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "integrals/jk_builders.hpp"

namespace molscf {
namespace {

constexpr double kMB = 1048576.0;
constexpr double kRankCut = 1e-13;  // relative eigenvalue of D below which a direction is dropped

gtoint::FitOptions fit_options(const Options& opt, double omega) {
  gtoint::FitOptions f;
  f.exec.nthreads = opt.threads;
  f.exec.omega = omega;
  f.exec.screening.threshold = opt.integral_threshold;
  return f;
}

gtoint::DensityFitter make_fitter(const gtoint::Basis& aux, const Options& opt, double omega) {
  Timer tm("ri_fitter");  // metric and its factorisation
  return gtoint::DensityFitter(aux, fit_options(opt, omega));
}

// Threaded MKL is called from serial code only; this sets the thread count of the calling thread for its scope.
struct MklThreads {
  int old = 0;
  explicit MklThreads(int n) { if (n > 0) old = mkl_set_num_threads_local(n); }
  ~MklThreads() { if (old > 0) mkl_set_num_threads_local(old); }
};

}  // namespace

RIBuilder::RIBuilder(const gtoint::Basis& basis, const gtoint::Basis& aux, const Options& opt, double omega,
                     std::unique_ptr<JKBuilder> exact)
    : basis_(basis), threads_(opt.threads), temp_bytes_(static_cast<std::size_t>(std::min(opt.memory_mb / 4, 256.0) * kMB)),
      fitter_(make_fitter(aux, opt, omega)), exact_(std::move(exact)) {
  const double n = static_cast<double>(basis.nbf());
  const double bytes = 8.0 * n * (n + 1) / 2 * static_cast<double>(fitter_.naux());
  // shortcut: B must fit in core; for larger systems J stays on the fitter and K exact (in_core() is false), upgrade:
  // build B in batches of shell pairs with DensityFitter::b_tensor_pairs and run the half-transform per batch
  if (bytes <= 0.75 * opt.memory_mb * kMB) {
    Timer tm("ri_btensor");
    B_ = fitter_.b_tensor_packed(basis);
  }
}

void RIBuilder::coulomb(const Matrix& D, Matrix& J) const {
  Timer tm("ri_j");
  const std::size_t n = basis_.nbf(), np = n * (n + 1) / 2, na = fitter_.naux();
  std::vector<double> d(np), gamma(na), j(np);
  for (std::size_t m = 0, p = 0; m < n; ++m)
    for (std::size_t v = 0; v <= m; ++v, ++p) d[p] = m == v ? D(m, m) : D(m, v) + D(v, m);
  cblas_dgemv(CblasRowMajor, CblasTrans, (MKL_INT)np, (MKL_INT)na, 1.0, B_.data(), (MKL_INT)na, d.data(), 1, 0.0, gamma.data(), 1);
  cblas_dgemv(CblasRowMajor, CblasNoTrans, (MKL_INT)np, (MKL_INT)na, 1.0, B_.data(), (MKL_INT)na, gamma.data(), 1, 0.0, j.data(), 1);
  J = Matrix(n, n);
  for (std::size_t m = 0, p = 0; m < n; ++m)
    for (std::size_t v = 0; v <= m; ++v, ++p) J(m, v) = J(v, m) = j[p];
}

void RIBuilder::exchange(const Matrix& D, Matrix& K) const {
  Timer tm("ri_k");
  std::optional<Timer> tfac(std::in_place, "ri_k_factor");  // symmetrise, eigh, scaled occupied-like vectors
  const std::size_t n = basis_.nbf(), na = fitter_.naux(), q0 = fitter_.info().ndropped;
  Matrix Ds = D;
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < n; ++j) Ds(i, j) = 0.5 * (D(i, j) + D(j, i));
  std::vector<double> lam;
  const Matrix V = la::eigh(Ds, lam);
  double lmax = 0;
  for (double l : lam) lmax = std::max(lmax, std::abs(l));
  // columns V sqrt|lam| of the kept directions, split by the sign of lam
  Matrix W[2];
  std::size_t r[2] = {0, 0};
  for (int sgn = 0; sgn < 2; ++sgn) {
    std::vector<std::size_t> idx;
    for (std::size_t i = 0; i < n; ++i)
      if (std::abs(lam[i]) > kRankCut * lmax && (lam[i] > 0) == (sgn == 0)) idx.push_back(i);
    r[sgn] = idx.size();
    W[sgn] = Matrix(n, idx.size());
    for (std::size_t c = 0; c < idx.size(); ++c)
      for (std::size_t i = 0; i < n; ++i) W[sgn](i, c) = V(i, idx[c]) * std::sqrt(std::abs(lam[idx[c]]));
  }
  tfac.reset();
  K = Matrix(n, n);
  const std::size_t rmax = std::max(r[0], r[1]);
  if (rmax == 0) return;
  const std::size_t nq = std::clamp<std::size_t>(temp_bytes_ / (8 * n * (n + rmax)), 1, na - q0);

  std::vector<double> Bf(n * nq * n), Z(n * nq * rmax);  // Bf[mu][q][nu], Z[mu][q][i]
  for (std::size_t qb = q0; qb < na; qb += nq) {
    const std::size_t q = std::min(nq, na - qb);
    {
      Timer tm("ri_k_unpack");
#pragma omp parallel for schedule(dynamic, 4) num_threads(threads_ > 0 ? threads_ : omp_get_max_threads())
      for (std::ptrdiff_t m = 0; m < (std::ptrdiff_t)n; ++m)
        for (std::size_t v = 0; v <= (std::size_t)m; ++v) {
          const double* src = &B_[((std::size_t)m * (m + 1) / 2 + v) * na + qb];
          for (std::size_t c = 0; c < q; ++c) Bf[(m * q + c) * n + v] = Bf[(v * q + c) * n + m] = src[c];
        }
    }
    for (int sgn = 0; sgn < 2; ++sgn) {
      if (r[sgn] == 0) continue;
      {
        Timer tm("ri_k_dgemm");
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (MKL_INT)(n * q), (MKL_INT)r[sgn], (MKL_INT)n, 1.0, Bf.data(),
                    (MKL_INT)n, W[sgn].data(), (MKL_INT)r[sgn], 0.0, Z.data(), (MKL_INT)r[sgn]);
      }
      {
        Timer tm("ri_k_dsyrk");
        cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans, (MKL_INT)n, (MKL_INT)(q * r[sgn]), sgn ? -1.0 : 1.0, Z.data(),
                    (MKL_INT)(q * r[sgn]), 1.0, K.data(), (MKL_INT)n);
      }
    }
  }
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = 0; j < i; ++j) K(i, j) = K(j, i);
}

void RIBuilder::build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  const std::size_t n = basis_.nbf(), nd = D.size(), nn = n * n;
  if (B_.empty()) {
    if (J) {
      std::vector<double> d(nd * nn), j(nd * nn);
      for (std::size_t s = 0; s < nd; ++s) std::copy(D[s].a.begin(), D[s].a.end(), d.begin() + s * nn);
      Timer tm("ri_fit_coulomb");  // B not in core: J by the fitter
      fitter_.coulomb_matrix(basis_, nd, d.data(), j.data());
      J->assign(nd, Matrix(n, n));
      for (std::size_t s = 0; s < nd; ++s) std::copy(j.begin() + s * nn, j.begin() + (s + 1) * nn, (*J)[s].a.begin());
    }
    if (K) {
      Timer tm("exact_k");
      exact_->build(D, nullptr, K);
    }
    return;
  }
  const MklThreads guard(threads_);
  if (J) J->assign(nd, Matrix());
  if (K) K->assign(nd, Matrix());
  for (std::size_t s = 0; s < nd; ++s) {
    if (J) coulomb(D[s], (*J)[s]);
    if (K) exchange(D[s], (*K)[s]);
  }
}

}  // namespace molscf
