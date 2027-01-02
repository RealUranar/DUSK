#include "core/linalg.hpp"

#include "core/blas.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>

namespace dusk::la {
namespace {

// The eigensolvers (dsyevd, dgelss) of the SCF step run serial up to this dimension: threaded, MKL's dsyevd waits at
// every barrier for little work (sucrose, nbf 432, 8 threads on a loaded host: 1.84 s threaded, 0.14 s serial for the
// diagonalisations of one run; NoSpherA2's SCF runs it serial too). The gemms stay threaded, they gain from it (0.18 s
// against 0.30 s). DUSK_SERIAL_DENSE overrides the dimension (0 = always threaded), for measurements.
std::size_t serial_dim() {
  static const std::size_t d = [] {
    const char* e = std::getenv("DUSK_SERIAL_DENSE");
    return e ? (std::size_t)std::atoll(e) : (std::size_t)kSerialDim;
  }();
  return d;
}
struct Serial {
  int old = 0;
  bool on;
  explicit Serial(std::size_t dim) : on(dim <= serial_dim()) {
    if (on) old = blas::set_num_threads_local(1);
  }
  ~Serial() {
    if (on) blas::set_num_threads_local(old);
  }
};

}  // namespace

Matrix gemm(const Matrix& A, bool tA, const Matrix& B, bool tB) {
  const std::size_t m = tA ? A.cols : A.rows, k = tA ? A.rows : A.cols, n = tB ? B.rows : B.cols;
  if (k != (tB ? B.cols : B.rows)) throw std::invalid_argument("gemm: shape mismatch");
  Matrix C(m, n);
  if (m == 0 || n == 0 || k == 0) return C;
  cblas_dgemm(CblasRowMajor, tA ? CblasTrans : CblasNoTrans, tB ? CblasTrans : CblasNoTrans, (int)m, (int)n,
              (int)k, 1.0, A.data(), (int)A.cols, B.data(), (int)B.cols, 0.0, C.data(), (int)n);
  return C;
}

void add_transposed(Matrix& R, double a, const Matrix& A) {
  constexpr std::size_t kBlock = 32;
#pragma omp parallel for schedule(static) if (A.a.size() >= 1 << 18)
  for (std::ptrdiff_t i0 = 0; i0 < (std::ptrdiff_t)R.rows; i0 += kBlock)
    for (std::size_t j0 = 0; j0 < R.cols; j0 += kBlock)
      for (std::size_t i = i0; i < std::min(i0 + kBlock, R.rows); ++i)
        for (std::size_t j = j0; j < std::min(j0 + kBlock, R.cols); ++j) R(i, j) += a * A(j, i);
}

Matrix eigh(Matrix A, std::vector<double>& w) {
  const int n = (int)A.rows;
  w.assign(n, 0.0);
  // LAPACK does not report a NaN or Inf in the input (dsyevd can return NaN eigenvalues with info = 0): one O(n^2) pass,
  // against the O(n^3) solve, rejects it
  const double* a = A.data();
  for (std::size_t i = 0, N = (std::size_t)n * (std::size_t)n; i < N; ++i)
    if (!std::isfinite(a[i])) throw std::runtime_error("eigh: the matrix has a NaN or infinite element");
  const Serial serial((std::size_t)n);
  if (const int info = blas::syevd('V', n, A.data(), w.data()); info != 0)
    throw std::runtime_error("eigh: dsyevd failed, info = " + std::to_string(info));
  return A;
}

Matrix orthogonalizer(const Matrix& S, double threshold, double* smallest_kept) {
  std::vector<double> w;
  const Matrix U = eigh(S, w);
  const std::size_t n = S.rows;
  std::size_t first = 0;
  while (first < n && w[first] < threshold) ++first;
  if (first == n) throw std::runtime_error("orthogonalizer: no overlap eigenvalue above the threshold");
  if (smallest_kept) *smallest_kept = w[first];
  Matrix X(n, n - first);
  for (std::size_t i = 0; i < n; ++i)
    for (std::size_t j = first; j < n; ++j) X(i, j - first) = U(i, j) / std::sqrt(w[j]);
  return X;
}

void solve_fock(const Matrix& F, const Matrix& X, std::vector<double>& eps, Matrix& C) {
  const Matrix Fo = gemm(gemm(X, true, F, false), false, X, false);
  C = gemm(X, false, eigh(Fo, eps), false);
}

std::vector<double> lstsq(Matrix A, std::vector<double> b) {
  const int m = (int)A.rows, n = (int)A.cols;
  // dgelss does not accept a NaN or Inf (MKL prints "Parameter 4 was incorrect" to stderr, other LAPACKs return garbage):
  // refuse here, before the call, with one message for every BLAS.
  for (const double v : A.a)
    if (!std::isfinite(v)) throw std::runtime_error("lstsq: the matrix has a NaN or infinite element");
  b.resize(std::max(A.rows, A.cols));  // dgelss returns the n solution entries in the right-hand side
  const Serial serial((std::size_t)std::max(m, n));
  if (blas::gelss(m, n, A.data(), b.data(), 1e-12) != 0)
    throw std::runtime_error("dgelss failed");
  b.resize(n);
  return b;
}

}  // namespace dusk::la
