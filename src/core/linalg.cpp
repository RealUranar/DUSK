#include "core/linalg.hpp"

#include <mkl_cblas.h>
#include <mkl_lapacke.h>
#include <mkl_service.h>

#include <cstdlib>
#include <stdexcept>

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
    if (on) old = mkl_set_num_threads_local(1);
  }
  ~Serial() {
    if (on) mkl_set_num_threads_local(old);
  }
};

}  // namespace

Matrix gemm(const Matrix& A, bool tA, const Matrix& B, bool tB) {
  const std::size_t m = tA ? A.cols : A.rows, k = tA ? A.rows : A.cols, n = tB ? B.rows : B.cols;
  if (k != (tB ? B.cols : B.rows)) throw std::invalid_argument("gemm: shape mismatch");
  Matrix C(m, n);
  if (m == 0 || n == 0 || k == 0) return C;
  cblas_dgemm(CblasRowMajor, tA ? CblasTrans : CblasNoTrans, tB ? CblasTrans : CblasNoTrans, (MKL_INT)m, (MKL_INT)n,
              (MKL_INT)k, 1.0, A.data(), (MKL_INT)A.cols, B.data(), (MKL_INT)B.cols, 0.0, C.data(), (MKL_INT)n);
  return C;
}

Matrix eigh(Matrix A, std::vector<double>& w) {
  const lapack_int n = (lapack_int)A.rows;
  w.assign(n, 0.0);
  const Serial serial((std::size_t)n);
  if (LAPACKE_dsyevd(LAPACK_ROW_MAJOR, 'V', 'U', n, A.data(), n, w.data()) != 0)
    throw std::runtime_error("dsyevd failed");
  return A;
}

Matrix orthogonalizer(const Matrix& S, double threshold) {
  std::vector<double> w;
  const Matrix U = eigh(S, w);
  const std::size_t n = S.rows;
  std::size_t first = 0;
  while (first < n && w[first] < threshold) ++first;
  if (first == n) throw std::runtime_error("orthogonalizer: no overlap eigenvalue above the threshold");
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
  const lapack_int m = (lapack_int)A.rows, n = (lapack_int)A.cols, rank = 0;
  std::vector<double> s(std::min(m, n));
  lapack_int r = rank;
  const Serial serial((std::size_t)std::max(m, n));
  if (LAPACKE_dgelss(LAPACK_ROW_MAJOR, m, n, 1, A.data(), n, b.data(), 1, s.data(), 1e-12, &r) != 0)
    throw std::runtime_error("dgelss failed");
  b.resize(n);
  return b;
}

}  // namespace dusk::la
