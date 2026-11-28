#pragma once
#include <algorithm>
#include <cstddef>
#include <new>
#include <vector>

#if defined(DUSK_BLAS_MKL)
#include <mkl.h>
#define DUSK_LAPACK(name) name##_
namespace dusk::blas {
/// Thread count of the calling thread only; returns the value to hand back to restore it.
inline int set_num_threads_local(int n) { return mkl_set_num_threads_local(n); }
inline void set_num_threads(int n) { mkl_set_num_threads(n); }
}  // namespace dusk::blas
#elif defined(DUSK_BLAS_ACCELERATE)
#include <Accelerate/Accelerate.h>
#define DUSK_LAPACK(name) name##_
namespace dusk::blas {
// shortcut: Accelerate's thread count is left alone (never built or timed on macOS), revisit with the first macOS timing
inline int set_num_threads_local(int) { return 0; }
inline void set_num_threads(int) {}
}  // namespace dusk::blas
#else
#include <cblas.h>
#include <lapack.h>
#define DUSK_LAPACK(name) LAPACK_##name  // lapack.h's macros append the hidden string lengths
#include <omp.h>
namespace dusk::blas {
// OpenBLAS's setter is neither per-thread nor thread-safe (heap corruption when a team calls it at once), and inside
// a parallel region its OpenMP build runs sequentially anyway: a no-op there, and for the 0 such a call returned.
inline int set_num_threads_local(int n) { return (n <= 0 || omp_in_parallel()) ? 0 : openblas_set_num_threads_local(n); }
inline void set_num_threads(int n) { openblas_set_num_threads(n); }
}  // namespace dusk::blas
#endif

// LAPACK by its Fortran symbols, the one interface MKL, OpenBLAS and Accelerate share (Accelerate has no LAPACKE).
// Matrices are row-major like the rest of DUSK; every function returns LAPACK's info (0 = success).
namespace dusk::blas {

// 64-byte aligned scratch memory for the column-major copies and the work space, as LAPACKE does it: MKL is
// bit-identical from run to run only when the alignment of its arguments stays the same.
struct Aligned {
  double* p;
  explicit Aligned(std::size_t n)
      : p(static_cast<double*>(::operator new(std::max<std::size_t>(n, 1) * sizeof(double), std::align_val_t(64)))) {}
  ~Aligned() { ::operator delete(p, std::align_val_t(64)); }
  Aligned(const Aligned&) = delete;
  Aligned& operator=(const Aligned&) = delete;
};

/// Eigenvalues of the symmetric n x n matrix a, ascending in w; for jobz 'V' the eigenvectors replace a (columns).
inline int syevd(char jobz, int n, double* a, double* w) {
  const std::size_t N = (std::size_t)n;
  const int ld = std::max(1, n);
  Aligned t(N * N);
  std::copy(a, a + N * N, t.p);  // read as column-major, the row-major upper triangle is "L"
  int info = 0, lwork = -1, liwork = -1, iq = 0;
  double q = 0.0;
  DUSK_LAPACK(dsyevd)(&jobz, "L", &n, t.p, &ld, w, &q, &lwork, &iq, &liwork, &info);
  if (info != 0) return info;
  lwork = (int)q, liwork = iq;
  Aligned work((std::size_t)lwork);
  std::vector<int> iwork(liwork);
  DUSK_LAPACK(dsyevd)(&jobz, "L", &n, t.p, &ld, w, work.p, &lwork, iwork.data(), &liwork, &info);
  if (jobz == 'V' && info == 0)
    for (std::size_t i = 0; i < N; ++i)
      for (std::size_t j = 0; j < N; ++j) a[i * N + j] = t.p[j * N + i];
  return info;
}

/// Minimum-norm least squares min |a x - b| for the m x n matrix a; b has max(m, n) entries, x is its first n.
inline int gelss(int m, int n, const double* a, double* b, double rcond) {
  const std::size_t M = (std::size_t)m, N = (std::size_t)n, nb = std::max(M, N);
  Aligned at(M * N), bt(nb), s(std::min(M, N));
  for (std::size_t i = 0; i < M; ++i)
    for (std::size_t j = 0; j < N; ++j) at.p[j * M + i] = a[i * N + j];
  std::copy(b, b + nb, bt.p);
  const int one = 1, lda = std::max(1, m), ldb = std::max(1, (int)nb);
  int rank = 0, info = 0, lwork = -1;
  double q = 0.0;
  DUSK_LAPACK(dgelss)(&m, &n, &one, at.p, &lda, bt.p, &ldb, s.p, &rcond, &rank, &q, &lwork, &info);
  if (info != 0) return info;
  lwork = (int)q;
  Aligned work((std::size_t)lwork);
  DUSK_LAPACK(dgelss)(&m, &n, &one, at.p, &lda, bt.p, &ldb, s.p, &rcond, &rank, work.p, &lwork, &info);
  std::copy(bt.p, bt.p + nb, b);
  return info;
}

/// Solves a x = b for n x n matrices; x replaces b, a is left alone.
inline int gesv(int n, const double* a, double* b) {
  if (n == 0) return 0;
  const std::size_t N = (std::size_t)n;
  Aligned at(N * N), bt(N * N);
  for (std::size_t i = 0; i < N; ++i)
    for (std::size_t j = 0; j < N; ++j) at.p[j * N + i] = a[i * N + j], bt.p[j * N + i] = b[i * N + j];
  std::vector<int> piv(N);
  int info = 0;
  DUSK_LAPACK(dgesv)(&n, &n, at.p, &n, piv.data(), bt.p, &n, &info);
  for (std::size_t i = 0; i < N; ++i)
    for (std::size_t j = 0; j < N; ++j) b[i * N + j] = bt.p[j * N + i];
  return info;
}

}  // namespace dusk::blas
