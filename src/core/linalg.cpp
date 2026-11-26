#include "core/linalg.hpp"

#include <mkl_cblas.h>
#include <mkl_lapacke.h>

#include <stdexcept>

namespace molscf::la {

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
  if (LAPACKE_dgelss(LAPACK_ROW_MAJOR, m, n, 1, A.data(), n, b.data(), 1, s.data(), 1e-12, &r) != 0)
    throw std::runtime_error("dgelss failed");
  b.resize(n);
  return b;
}

}  // namespace molscf::la
