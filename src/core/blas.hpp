// Internal: the one include for cblas, LAPACKE and the BLAS thread count. MKL where BITE was built with it,
// otherwise OpenBLAS, which has the same cblas / LAPACKE interface (CMake defines DUSK_BLAS_MKL).
#pragma once

#if defined(DUSK_BLAS_MKL)
#include <mkl.h>
namespace dusk::blas {
/// Thread count of the calling thread only; returns the value to hand back to restore it.
inline int set_num_threads_local(int n) { return mkl_set_num_threads_local(n); }
inline void set_num_threads(int n) { mkl_set_num_threads(n); }
}  // namespace dusk::blas
#else
#include <cblas.h>
#include <lapacke.h>
#include <omp.h>
namespace dusk::blas {
// OpenBLAS's setter is neither per-thread nor thread-safe (heap corruption when a team calls it at once), and inside
// a parallel region its OpenMP build runs sequentially anyway: a no-op there, and for the 0 such a call returned.
inline int set_num_threads_local(int n) { return (n <= 0 || omp_in_parallel()) ? 0 : openblas_set_num_threads_local(n); }
inline void set_num_threads(int n) { openblas_set_num_threads(n); }
}  // namespace dusk::blas
#endif
