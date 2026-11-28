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
namespace dusk::blas {
inline int set_num_threads_local(int n) { return openblas_set_num_threads_local(n); }
inline void set_num_threads(int n) { openblas_set_num_threads(n); }
}  // namespace dusk::blas
#endif
