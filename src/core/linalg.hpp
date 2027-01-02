// Internal: thin wrappers over cblas and LAPACK (core/blas.hpp) on dusk::Matrix (row-major).
#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

#include "dusk/matrix.hpp"

namespace dusk::la {

/// eigh (also inside solve_fock and orthogonalizer) and lstsq up to this dimension run with one MKL thread (linalg.cpp).
inline constexpr std::size_t kSerialDim = 1000;

/// op(A) op(B), op = transpose when the flag is set.
Matrix gemm(const Matrix& A, bool transA, const Matrix& B, bool transB);

/// Eigen-decomposition of a symmetric matrix (dsyevd): returns the eigenvectors in columns, w ascending.
Matrix eigh(Matrix A, std::vector<double>& w);

/// Canonical orthogonaliser X (nbf x nmo), X^T S X = 1; eigenvalues of S below `threshold` are dropped.
/// `smallest_kept` (optional) receives the smallest eigenvalue that is kept.
Matrix orthogonalizer(const Matrix& S, double threshold, double* smallest_kept = nullptr);

/// F C = S C eps through X: eps ascending (nmo), C is nbf x nmo.
void solve_fock(const Matrix& F, const Matrix& X, std::vector<double>& eps, Matrix& C);

/// Minimum-norm least-squares solution of A x = b (dgelss, small singular values cut), A is m x n.
std::vector<double> lstsq(Matrix A, std::vector<double> b);

/// R += a A^T, in blocks: a column of a large row-major matrix costs a cache and a TLB miss per element.
void add_transposed(Matrix& R, double a, const Matrix& A);

inline void axpy(Matrix& A, double a, const Matrix& B) {
  for (std::size_t i = 0; i < A.a.size(); ++i) A.a[i] += a * B.a[i];
}
/// sum_ij A_ij B_ij (= Tr(A B) for symmetric B).
inline double dot(const Matrix& A, const Matrix& B) {
  double s = 0;
  for (std::size_t i = 0; i < A.a.size(); ++i) s += A.a[i] * B.a[i];
  return s;
}
inline double maxabs(const Matrix& A) {
  double m = 0;
  for (double v : A.a) m = std::max(m, std::abs(v));
  return m;
}
/// max|A - A^T| <= 1e-12 max|A|: symmetric up to the rounding of a product built in two halves (C_o U C_v^T + its
/// transpose); the antisymmetric rest then changes K by less than 1e-12 relative.
inline bool nearly_symmetric(const Matrix& A) {
  double d = 0;
  for (std::size_t i = 0; i < A.rows; ++i)
    for (std::size_t j = 0; j < i; ++j) d = std::max(d, std::abs(A(i, j) - A(j, i)));
  return d <= 1e-12 * maxabs(A);
}

}  // namespace dusk::la
