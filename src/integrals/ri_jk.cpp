#include "core/blas.hpp"
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <optional>
#include <random>
#include <stdexcept>

#include <bite/drivers.hpp>

#include "core/omp_exceptions.hpp"
#include "core/linalg.hpp"
#include "core/symmetry.hpp"
#include "core/timer.hpp"
#include "integrals/jk_builders.hpp"

namespace dusk {
namespace {

constexpr double kMB = 1048576.0;
constexpr double kFitError = 1e-8;  // make_fitter: largest fit_error() of a Cholesky fit
constexpr double kRankCut = 1e-13;  // relative eigenvalue of D below which a direction is dropped
// RiExchangeOptions::threshold / Options::integral_threshold (default 1e-12). K is screened to this bound per element and
// orbital; the error always lowers |E_x| and grows with the number of atoms (3e-12 Eh per atom with def2-SVP), so above
// kKFunctions functions the bound falls as their number grows
constexpr double kKThreshold = 10, kKFunctions = 1000;
#if defined(DUSK_BITE_NO_BLAS)
constexpr bool kBiteK = false;  // BITE's K would run on its scalar loops there, DUSK's runs on OpenBLAS
#else
constexpr bool kBiteK = true;
#endif
constexpr std::size_t kQSub = 512;  // columns of B gathered at a time per function (L2-sized buffer)

bite::FitOptions fit_options(const Options& opt, double omega) {
  bite::FitOptions f;
  f.exec.nthreads = opt.threads;
  f.exec.omega = omega;
  f.exec.screening.threshold = opt.integral_threshold;
  f.exec.far_field = std::min(1e3 * opt.integral_threshold, 1e-3);  // BITE refuses 1 and more
  return f;
}

// How well the fitter returns a density it can represent: coefficients c0 (fixed random numbers), gamma = M c0, c = solve(gamma);
// the Coulomb norm of the error density, |c - c0|_M / |c0|_M.
double fit_error(const bite::DensityFitter& fit) {
  const int n = (int)fit.naux();
  std::vector<double> c0(n), g(n), c(n), r(n);
  std::mt19937 rng(1);
  for (double& x : c0) x = (double)rng() / 4294967296.0 - 0.5;
  const double* M = fit.metric().data();
  cblas_dsymv(CblasRowMajor, CblasLower, n, 1.0, M, n, c0.data(), 1, 0.0, g.data(), 1);
  const double norm = cblas_ddot(n, c0.data(), 1, g.data(), 1);
  fit.solve(1, g.data(), c.data());
  cblas_daxpy(n, -1.0, c0.data(), 1, c.data(), 1);
  cblas_dsymv(CblasRowMajor, CblasLower, n, 1.0, M, n, c.data(), 1, 0.0, r.data(), 1);
  return std::sqrt(std::abs(cblas_ddot(n, c.data(), 1, r.data(), 1)) / norm);
}

bite::DensityFitter make_fitter(const bite::Basis& aux, const Options& opt, double omega) {
  Timer tm("ri_fitter");  // metric and its factorisation
  // bite leaves Cholesky for the eigen-decomposition at a condition estimate of 1e12. The 1-norm of the Coulomb metric grows
  // with the molecule: 23452 functions of 476 atoms gave 1.4e12, 358 s instead of 15 and the less accurate fit (fit_error
  // 2.7e-10 against 7.7e-11). So above 1000 functions the limit grows with their number, and past bite's limit fit_error has
  // to confirm the Cholesky fit. Nearly coincident functions reach 1e10 per function and more and go to the eigen path as
  // before; the range-separated metrics, ill-conditioned for real, keep bite's rule.
  bite::FitOptions f = fit_options(opt, omega);
  const double limit = f.max_condition;
  if (omega == 0) f.max_condition = std::max(limit, limit / 1000 * (double)aux.nbf());
  bite::DensityFitter fit(aux, f);
  if (fit.info().method == bite::FitInfo::Method::Cholesky && fit.info().condition <= limit) return fit;
  if (fit.info().method == bite::FitInfo::Method::Cholesky) {
    const double e = fit_error(fit);
    if (opt.verbosity >= 2) std::printf("     fitting metric: condition %.1e, error of a fit %.1e\n", fit.info().condition, e);
    if (e < kFitError) return fit;
  }
  fit = bite::DensityFitter(aux, fit_options(opt, omega));
  return fit;
}

// Threaded MKL is called from serial code only; this sets the thread count of the calling thread for its scope.
struct MklThreads {
  int old = 0;
  bool set = false;
  explicit MklThreads(int n) { if (n > 0) old = dusk::blas::set_num_threads_local(n), set = true; }
  // old == 0 means "no local setting": 0 restores that. (Skipping it left the caller's thread at n for good, so the thread count of
  // every later dgemm, and with it the last bits of the energy, depended on whether an RI build had run before.)
  ~MklThreads() { if (set) dusk::blas::set_num_threads_local(old); }
};

int team(int threads) { return threads > 0 ? threads : omp_get_max_threads(); }

// Shell pairs split into batches of at most max_rows B rows (at least one pair each), with their row tables.
std::vector<RIBuilder::Batch> make_batches(const bite::Basis& basis, const std::vector<bite::ShellPair>& pairs,
                                           std::size_t max_rows) {
  std::vector<RIBuilder::Batch> out;
  for (const auto& p : pairs) {
    const std::size_t rows = (std::size_t)basis.shell(p.i).nfunc * basis.shell(p.j).nfunc;
    if (out.empty() || (out.back().nrow + rows > max_rows && out.back().nrow > 0)) out.emplace_back();
    out.back().pairs.push_back(p);
    out.back().nrow += rows;
  }
  const std::size_t n = basis.nbf();
  for (auto& b : out) {
    RIBuilder::Rows& r = b.rows;
    r.ptr.assign(n + 1, 0);
    auto each = [&](auto&& f) {  // (target, source, row) for both triangles; diagonal blocks hold both already
      std::size_t o = 0;
      for (const auto& p : b.pairs) {
        const auto si = basis.shell(p.i), sj = basis.shell(p.j);
        for (int a = 0; a < si.nfunc; ++a)
          for (int c = 0; c < sj.nfunc; ++c, ++o) {
            f(si.offset + a, sj.offset + c, o);
            if (p.i != p.j) f(sj.offset + c, si.offset + a, o);
          }
      }
    };
    each([&](std::size_t t, std::size_t, std::size_t) { ++r.ptr[t + 1]; });
    for (std::size_t t = 0; t < n; ++t) r.ptr[t + 1] += r.ptr[t];
    r.row.resize(r.ptr[n]);
    r.src.resize(r.ptr[n]);
    std::vector<std::size_t> fill(r.ptr.begin(), r.ptr.end() - 1);
    each([&](std::size_t t, std::size_t s, std::size_t o) {
      r.row[fill[t]] = o;
      r.src[fill[t]++] = (std::uint32_t)s;
    });
  }
  return out;
}

// Z[t][c][q] += sum over the rows (t s) of the batch: W[s][c] B[row][q0 + q], c < rw, q < nq (Z leading dim nq per c).
// OpenMP over t with sequential MKL (sucrose def2-SVP: 1.6x / 2.6x faster than a serial loop of threaded dgemms at
// 8 / 24 threads); each t is written by one thread, Z does not depend on the thread count. zero: Z[t] is cleared by its
// thread first (a serial clear of Z, up to temp_bytes_, was 2 to 4 ms per build of alanine def2-TZVP at 16 threads).
// R = float: the single-precision K of RIBuilder::set_low_precision (B rows rounded to float in the gather, sgemm).
inline void gemm_tn(int m, int n, int k, const double* a, int lda, const double* b, int ldb, double* c, int ldc, double beta = 1) {
  cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, m, n, k, 1.0, a, lda, b, ldb, beta, c, ldc);
}
inline void gemm_tn(int m, int n, int k, const float* a, int lda, const float* b, int ldb, float* c, int ldc, double beta = 1) {
  cblas_sgemm(CblasRowMajor, CblasTrans, CblasNoTrans, m, n, k, 1.0f, a, lda, b, ldb, (float)beta, c, ldc);
}
inline void gemm_nt(int m, int n, int k, const double* a, int lda, const double* b, int ldb, double* c, int ldc) {
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, m, n, k, 1.0, a, lda, b, ldb, 1.0, c, ldc);
}
inline void gemm_nt(int m, int n, int k, const float* a, int lda, const float* b, int ldb, float* c, int ldc) {
  cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasTrans, m, n, k, 1.0f, a, lda, b, ldb, 1.0f, c, ldc);
}
template <class T, class R>
void half_transform(const T* B, std::size_t naux, const RIBuilder::Rows& rows, std::size_t q0, std::size_t nq,
                    const R* W, std::size_t ldw, std::size_t rw, R* Z, int nt,
                    std::vector<std::vector<R>>& work, bool zero = false) {
  const std::ptrdiff_t n = (std::ptrdiff_t)rows.ptr.size() - 1;
  work.resize(std::max<std::size_t>(work.size(), nt));
  OmpExceptions ex;  // bad_alloc of a work buffer ends the build with the exception, not the process
  // OpenBLAS (pthreads build) threads even inside a parallel region; with the OpenMP callback every such dgemm took the
  // callback's lock and started its own std::threads (config B sucrose RI-HF 1.5x slower than without the callback,
  // 176x with OMP_PROC_BIND, where those threads share the pinned caller's core): sequential BLAS for the region
  dusk::blas::ThreadScope serial_blas(1);
#pragma omp parallel num_threads(nt)
  {
    const int old = dusk::blas::set_num_threads_local(1);
    std::vector<R>& w = work[omp_get_thread_num()];
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t t = 0; t < n; ++t) ex.run([&] {
      const std::size_t j0 = rows.ptr[t], k = rows.ptr[t + 1] - j0;
      if (zero) std::fill_n(Z + t * rw * nq, rw * nq, R(0));
      if (k == 0) return;
      omp_fault_point(1);
      const std::size_t qs = std::min(kQSub, nq);
      if (w.size() < k * (qs + rw)) w.resize(k * (qs + rw));
      R *Wt = w.data(), *Bt = Wt + k * rw;
      for (std::size_t j = 0; j < k; ++j) std::memcpy(Wt + j * rw, W + rows.src[j0 + j] * ldw, rw * sizeof(R));
      for (std::size_t qa = 0; qa < nq; qa += qs) {
        const std::size_t m = std::min(qs, nq - qa);
        for (std::size_t j = 0; j < k; ++j) {
          const T* src = B + rows.row[j0 + j] * naux + q0 + qa;
          R* dst = Bt + j * m;
          for (std::size_t q = 0; q < m; ++q) dst[q] = (R)src[q];
        }
        gemm_tn((int)rw, (int)m, (int)k, Wt, (int)rw, Bt, (int)m, Z + t * rw * nq + qa, (int)nq);
      }
    });
    dusk::blas::set_num_threads_local(old);
  }
  ex.rethrow();
}

// V[mu][i] += sum_{nu Q} B[mu nu][Q] X[nu][i][Q] for the columns [c0, c1) of X, whose rows have r columns of q values; B has na
// values a row, of which q from qb on are used
template <class T, class R>
void contract_rows(const T* B, std::size_t na, const RIBuilder::Rows& rows, const R* X, std::size_t r, std::size_t qb, std::size_t q,
                   std::size_t c0, std::size_t c1, dusk::Matrix& V, int nt) {
  const std::size_t n = V.rows, o = c1 - c0;
  // groups of g target functions share one read of X[nu]
  const std::size_t g = std::clamp<std::size_t>(n / (4 * (std::size_t)nt), 8, 48);
  OmpExceptions ex;
  dusk::blas::ThreadScope serial_blas(1);
#pragma omp parallel num_threads(nt)
  {
    const int old = dusk::blas::set_num_threads_local(1);
    std::vector<R> b, v;
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t m0 = 0; m0 < (std::ptrdiff_t)n; m0 += g) ex.run([&] {
      const std::size_t m = std::min(g, n - m0);
      b.resize(m * q), v.assign(m * o, R(0));
      std::vector<std::vector<std::pair<std::uint32_t, std::size_t>>> of(n);  // nu -> (mu - m0, row of B)
      for (std::size_t x = 0; x < m; ++x)
        for (std::size_t j = rows.ptr[m0 + x]; j < rows.ptr[m0 + x + 1]; ++j) of[rows.src[j]].emplace_back((std::uint32_t)x, rows.row[j]);
      std::size_t terms = 0;
      const auto flush = [&] {
        for (std::size_t x = 0; x < m; ++x)
          for (std::size_t i = 0; i < o; ++i) V(m0 + x, i) += v[x * o + i];
        std::fill(v.begin(), v.end(), R(0)), terms = 0;
      };
      for (std::size_t nu = 0; nu < n; ++nu) {
        if (of[nu].empty()) continue;
        std::fill(b.begin(), b.end(), R(0));
        for (const auto& [x, row] : of[nu]) {
          std::copy_n(B + row * na + qb, q, b.data() + x * q);
        }
        gemm_nt((int)m, (int)o, (int)q, b.data(), (int)q, X + (nu * r + c0) * q, (int)q, v.data(), (int)o);
        if ((terms += q) >= 4096) flush();  // sums in single precision stay short (see exchange_occ)
      }
      flush();
    });
    dusk::blas::set_num_threads_local(old);
  }
  ex.rethrow();
}

// float B: the rows in kJBlocks fixed blocks (a rule of nrow alone, not of the thread count), each block's partial gamma
// summed in row order, the partials added in block order: gamma is the same bit for bit run to run and for every thread
// count. (Per-thread partials merged under omp critical in arrival order made ri_single_precision energies differ from
// run to run at > 1 thread, Y6.) The partials take kJBlocks x naux doubles (64 x 8 bytes per auxiliary function).
constexpr std::size_t kJBlocks = 64;
// gamma := X X^T gamma
void metric_step(const double* X, std::size_t naux, double* gamma) {
  std::vector<double> t(naux);
  cblas_dgemv(CblasRowMajor, CblasTrans, (int)naux, (int)naux, 1.0, X, (int)naux, gamma, 1, 0.0, t.data(), 1);
  cblas_dgemv(CblasRowMajor, CblasNoTrans, (int)naux, (int)naux, 1.0, X, (int)naux, t.data(), 1, 0.0, gamma, 1);
}
// gamma[q] = sum_row d[row] B[row][q], then metric(gamma) (raw integrals and the short range: the metric; else nothing), then
// j[row] = sum_q B[row][q] gamma[q]. Sequential dgemv per block of rows on the thread that touched them first (static)
template <class Metric>
void coulomb_rows(const double* B, std::size_t nrow, std::size_t naux, const double* d, double* gamma, double* j, int nt,
                  Metric&& metric) {
  const std::size_t nb = std::clamp<std::size_t>(nrow, 1, kJBlocks);
  auto row = [&](std::size_t b) { return b * nrow / nb; };
  std::vector<double> part(nb * naux);
  dusk::blas::ThreadScope serial_blas(1);
#pragma omp parallel num_threads(nt)
  {
    const int old = dusk::blas::set_num_threads_local(1);
#pragma omp for schedule(static)
    for (std::ptrdiff_t b = 0; b < (std::ptrdiff_t)nb; ++b)
      cblas_dgemv(CblasRowMajor, CblasTrans, (int)(row(b + 1) - row(b)), (int)naux, 1.0, B + row(b) * naux, (int)naux, d + row(b), 1,
                  0.0, part.data() + b * naux, 1);
#pragma omp single
    {
      std::fill_n(gamma, naux, 0.0);
      for (std::size_t b = 0; b < nb; ++b) cblas_daxpy((int)naux, 1.0, part.data() + b * naux, 1, gamma, 1);
      metric(gamma);
    }
#pragma omp for schedule(static)
    for (std::ptrdiff_t b = 0; b < (std::ptrdiff_t)nb; ++b)
      cblas_dgemv(CblasRowMajor, CblasNoTrans, (int)(row(b + 1) - row(b)), (int)naux, 1.0, B + row(b) * naux, (int)naux, gamma, 1, 0.0,
                  j + row(b), 1);
    dusk::blas::set_num_threads_local(old);
  }
}
template <class Metric>
void coulomb_rows(const float* B, std::size_t nrow, std::size_t naux, const double* d, double* gamma, double* j, int nt,
                  Metric&& metric) {
  const std::size_t nb = std::clamp<std::size_t>(nrow, 1, kJBlocks), per = (nrow + nb - 1) / nb;
  std::vector<double> part(nb * naux);
#pragma omp parallel for schedule(dynamic, 1) num_threads(nt)
  for (std::ptrdiff_t b = 0; b < (std::ptrdiff_t)nb; ++b) {
    double* g = part.data() + b * naux;  // zeroed by the vector
    for (std::size_t r = b * per, e = std::min(nrow, r + per); r < e; ++r)
      for (std::size_t q = 0; q < naux; ++q) g[q] += d[r] * B[r * naux + q];
  }
#pragma omp parallel for schedule(static) num_threads(nt)
  for (std::ptrdiff_t q = 0; q < (std::ptrdiff_t)naux; ++q) {
    double s = 0;
    for (std::size_t b = 0; b < nb; ++b) s += part[b * naux + q];
    gamma[q] = s;
  }
  metric(gamma);
#pragma omp parallel for schedule(static) num_threads(nt)
  for (std::ptrdiff_t r = 0; r < (std::ptrdiff_t)nrow; ++r) {
    double s = 0;
    for (std::size_t q = 0; q < naux; ++q) s += B[r * naux + q] * gamma[q];
    j[r] = s;
  }
}

// Rows out[row][P] -> sum_P out[row][P] X[P][Q] as BITE's apply_inverse_root does it: blocks of the nonzero rows that do not
// depend on the thread count, one sequential dtrmm / dgemm each, OpenMP over the blocks: the same B for every thread count.
// Rows that are exact zeros (screened pairs) stay zeros. tri: X is upper triangular; else its first nd columns are zero.
// Up to 512 rows a block: X is streamed once per block, and with BITE's 128 the threads wait for it (i7-4790K, 4 threads,
// 4316 auxiliary functions: 102 GFlop/s, with 512 179; BITE's column tiles 160).
void apply_root(const double* X, bool tri, std::size_t nd, std::size_t n, std::size_t nrow, double* out, int nt) {
  std::vector<std::size_t> rows;
  rows.reserve(nrow);
  for (std::size_t r = 0; r < nrow; ++r)
    if (std::any_of(out + r * n, out + (r + 1) * n, [](double v) { return v != 0.0; })) rows.push_back(r);
  const std::size_t bs = std::clamp<std::size_t>(rows.size() / 256, 64, 512);
  const std::ptrdiff_t nb = (std::ptrdiff_t)((rows.size() + bs - 1) / bs);
  OmpExceptions ex;  // bad_alloc of a block buffer ends the build with the exception, not the process
  dusk::blas::ThreadScope serial_blas(1);  // sequential BLAS per block (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
  {
    const int old = dusk::blas::set_num_threads_local(1);
    std::vector<double> t, r;
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t b = 0; b < nb; ++b) ex.run([&] {
      const std::size_t k0 = (std::size_t)b * bs, m = std::min(bs, rows.size() - k0);
      if (tri && rows[k0 + m - 1] - rows[k0] == m - 1) {  // consecutive: in place
        cblas_dtrmm(CblasRowMajor, CblasRight, CblasUpper, CblasNoTrans, CblasNonUnit, (int)m, (int)n, 1.0, X, (int)n,
                    out + rows[k0] * n, (int)n);
        return;
      }
      t.resize(m * n);
      for (std::size_t k = 0; k < m; ++k) std::copy_n(out + rows[k0 + k] * n, n, t.data() + k * n);
      const double* res = t.data();
      if (tri) {
        cblas_dtrmm(CblasRowMajor, CblasRight, CblasUpper, CblasNoTrans, CblasNonUnit, (int)m, (int)n, 1.0, X, (int)n,
                    t.data(), (int)n);
      } else {  // eigen path: the first nd columns of X (dropped modes) are zero
        r.assign(m * n, 0.0);
        if (nd < n)
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)m, (int)(n - nd), (int)n, 1.0, t.data(), (int)n,
                      X + nd, (int)n, 0.0, r.data() + nd, (int)n);
        res = r.data();
      }
      for (std::size_t k = 0; k < m; ++k) std::copy_n(res + k * n, n, out + rows[k0 + k] * n);
    });
    dusk::blas::set_num_threads_local(old);
  }
  ex.rethrow();
}

#if defined(DUSK_BITE_NO_BLAS)
// X = L^-T (Cholesky path) with DUSK's LAPACK: BITE without BLAS forms it by scalar forward substitution (1 s of a
// config-B sucrose run, serial). Another Cholesky of the same metric, so the same X to rounding; sequential, so the same
// for every thread count. Kept in x (naux^2 doubles, as BITE would keep its own). Eigen path or a failure: BITE's X.
const double* inverse_root(const bite::DensityFitter& fit, std::vector<double>& x) {
  const std::size_t n = fit.naux();
  if (fit.info().method != bite::FitInfo::Method::Cholesky) return fit.inverse_root().data();
  if (x.size() == n * n) return x.data();
  const auto M = fit.metric();
  x.assign(M.begin(), M.end());
  lapack_int nn = (lapack_int)n, info = 0;
  {
    dusk::blas::ThreadScope serial_blas(1);
    // column-major lower L L^T = M, then L^-1 in place: read row-major, that is L^-T (upper)
    DUSK_LAPACK(dpotrf)("L", &nn, x.data(), &nn, &info);
    if (info == 0) DUSK_LAPACK(dtrtri)("L", "N", &nn, x.data(), &nn, &info);
  }
  if (info != 0) {
    x = std::vector<double>();
    return fit.inverse_root().data();
  }
  for (std::size_t r = 0; r < n; ++r) std::fill_n(x.data() + r * n, r, 0.0);  // M's other triangle
  return x.data();
}
#endif

// B rows of a list of shell pairs, as bite::DensityFitter::b_tensor_pairs (xu: with this in place of X). A BITE built without BLAS (BITE_BLAS=NONE,
// config B: DUSK's cblas is OpenBLAS) multiplies by the inverse root X with its own scalar loops (one row at a time,
// 60 % of a config-B sucrose def2-SVP RI-HF run, 12 s of the 20 s; B tensor 8x config A): there BITE computes only the
// three-index integrals and X, and the product runs here with DUSK's cblas (apply_root).
void b_tensor_pairs(const bite::DensityFitter& fit, const bite::Basis& basis, const std::vector<bite::ShellPair>& pairs,
                    double* out, int nt, std::vector<double>& xroot, const std::vector<double>& xu) {
#if !defined(DUSK_BITE_NO_BLAS)
  (void)xroot;
  if (xu.empty()) return fit.b_tensor_pairs(basis, pairs, out);
#endif
  const std::size_t n = fit.naux(), len = bite::pair_blocks_size(basis, fit.aux(), pairs);
  if (n == 0 || len == 0) return;
  bite::coulomb_3c_pairs(basis, fit.aux(), pairs, out, fit.options().exec);
  const bool tri = fit.info().method == bite::FitInfo::Method::Cholesky;  // X = L^-T, upper triangular
#if defined(DUSK_BITE_NO_BLAS)
  const double* X = xu.empty() ? inverse_root(fit, xroot) : xu.data();
#else
  const double* X = xu.data();
#endif
  apply_root(X, tri, fit.info().ndropped, n, len / n, out, nt);
}

}  // namespace

RIBuilder::RIBuilder(const bite::Basis& basis, const bite::Basis& aux, const Options& opt, double omega,
                     bool single, const RISymmetry* sym, double sr, double omega_sr)
    : basis_(basis), threads_(opt.threads), nd_(opt.reference == Reference::Restricted ? 1 : 2),
      thread_bytes_(thread_buffer_bytes(basis.nbf(), aux.nbf(), nd_, opt.threads)),
      // the per-thread buffers come first; if they leave nothing, B is direct with one row per batch and one column of Z per pass
      budget_(std::max(0.0, 0.75 * opt.memory_mb * kMB - static_cast<double>(thread_bytes_))),
      temp_bytes_(static_cast<std::size_t>(std::min(opt.memory_mb / 4, 256.0) * kMB)), fitter_(make_fitter(aux, opt, omega)),
      sr_(sr), omega_sr_(omega_sr), scratch_dir_(opt.scratch_dir), meter_(opt.spill, opt.verbosity, "RI-K tensor B"),
      rik_allowed_(kBiteK && !single && !sym && opt.reference != Reference::RestrictedOpen),
      rik_threshold_(kKThreshold * opt.integral_threshold * std::min(1.0, kKFunctions / (double)basis.nbf())), verbosity_(opt.verbosity) {
  if (sr_ != 0 && sym) throw std::invalid_argument("RIBuilder: no short range in a builder of the unique auxiliary shells");
  if (sr_ != 0) short_range_metric(opt);
  Timer tm("ri_btensor");
  const auto pairs = bite::coulomb_3c_significant_pairs(basis, aux, fit_options(opt, omega).exec);
  std::size_t rows = 0;
  for (const auto& p : pairs) {
    const std::size_t a = basis.shell(p.i).nfunc, c = basis.shell(p.j).nfunc;
    rows += a * c;
    kept_ += p.i == p.j ? a * (a + 1) / 2 : a * c;
  }
  ncol_ = fitter_.naux(), q0_ = fitter_.info().ndropped;
  if (sym) {
    sym_ = sym->aux;
    const std::vector<std::size_t>& shells = sym_->unique_shells();
    for (std::size_t u = 0; u < shells.size(); ++u)
      for (int k = 0; k < aux.shell(shells[u]).nfunc; ++k)
        cols_.push_back(aux.offset(shells[u]) + k), mult_.push_back(static_cast<double>(sym_->orbit_sizes()[u]));
    ncol_ = cols_.size(), q0_ = 0;  // the symmetric root has no zero columns
  }
  const std::size_t na = ncol_, elem = single ? sizeof(float) : sizeof(double);
  // B's pages are touched first by the threads, rows split as the row loops of J (schedule static) split them: a
  // serial zero put the whole tensor on the memory of the calling thread's socket, so on two sockets RI-J (bound by
  // memory bandwidth) read half of it remotely, and the zeroing itself was serial
  auto first_touch = [&](auto* p) {
#pragma omp parallel for schedule(static) num_threads(team(threads_))
    for (std::ptrdiff_t r = 0; r < (std::ptrdiff_t)rows; ++r) std::fill_n(p + (std::size_t)r * na, na, 0);
  };
  if (sym_ && static_cast<double>(rows) * na * elem > budget_)
    throw std::runtime_error("RIBuilder: the tensor of the unique auxiliary shells does not fit memory_mb");
  if (static_cast<double>(rows) * na * elem <= budget_) {
    batches_ = make_batches(basis, pairs, rows);
    if (sym_) {
      if (single) B32_.resize(rows * na), first_touch(B32_.data());
      else B_.resize(rows * na), first_touch(B_.data());
      reduced_tensor(aux, pairs, sym->exchange);
    } else if (!single) {
      B_.resize(rows * na);
      first_touch(B_.data());
#if defined(DUSK_BITE_NO_BLAS)
      b_tensor_pairs(fitter_, basis, pairs, B_.data(), team(threads_), xroot_, xu_);
#else
      if (!B_.empty()) bite::coulomb_3c_pairs(basis, aux, pairs, B_.data(), fitter_.options().exec), raw_ = true;
#endif
    } else {  // through a double buffer of at most temp_bytes_, one batch of pairs at a time
      B32_.resize(rows * na);
      first_touch(B32_.data());
      std::size_t at = 0;
      for (const auto& b : make_batches(basis, pairs, std::max<std::size_t>(1, temp_bytes_ / (8 * na)))) {
        buf_.resize(b.nrow * na);
        b_tensor_pairs(fitter_, basis, b.pairs, buf_.data(), team(threads_), xroot_, xu_);
        std::copy(buf_.begin(), buf_.end(), B32_.begin() + at);
        at += buf_.size();
      }
      buf_ = {};
    }
    std::vector<double>().swap(xroot_);  // in core, B is built once: the inverse root (naux^2) is not kept (config B)
    if (!raw_) std::vector<double>().swap(xu_);
    // the temporary block of K (Z, or the float B build above) within the budget next to B, as long as that leaves it
    // 32 MB (Options::memory_mb is one budget, FockModel::MemoryPlan); the Q blocking of K changes only then
    const double left = budget_ - static_cast<double>(rows) * na * elem;
    temp_bytes_ = std::min(temp_bytes_, std::max(static_cast<std::size_t>(left), std::min<std::size_t>(temp_bytes_, 32u << 20)));
  } else {
    // direct: a quarter of the budget for one batch of B rows, half for Z (see exchange)
    batches_ = make_batches(basis, pairs, std::max<std::size_t>(1, static_cast<std::size_t>(budget_ / 4 / (8.0 * na))));
  }
}

// X[:, U] sqrt(m), naux x ncol, of a root X X^T = V^-1 of the averaged metric that commutes with the group (L^-T does not).
// J~ = (mu nu|P) c~, c~ = X[:, U] m b_U, where the sum over all columns has c = V^-1 gamma. The two differ by a vector that
// the group average removes, but not from the rounding noise of the integrals: with X = V^(-1/2) it lies along the near-null
// directions of V and is 1e3 times c (coronene: J wrong by 3e-9 Eh, C60 by 2e-7). So where the fitter takes Cholesky, X is
// block triangular: the shells orbit by orbit, compact ones first (`order`), V = L L^T, X = L^-T Q, Q^T the orthogonal
// factors of L's diagonal blocks. c~ is then about ten times c. L is returned and Q[:, U] sqrt(m) instead of X.
// Else L is empty and X = V^(-1/2), averaged. Eigenvalues are then dropped as the fitter did, a set of equal ones (to the
// noise of eigh, 5e-16 of the largest) as a whole.
std::vector<double> RIBuilder::symmetric_root(Matrix& L, std::vector<std::size_t>& order) const {
  Timer tm("ri_root");
  const std::size_t n = fitter_.naux(), nu = cols_.size();
  Matrix M(n, n);
  const auto metric = fitter_.metric();
  std::copy(metric.begin(), metric.end(), M.a.begin());
  M = sym_->average(M, threads_);
  std::vector<double> l, X(n * nu, 0.0);
  L = Matrix();
  if (fitter_.info().method == bite::FitInfo::Method::Cholesky) {
    const bite::Basis& aux = fitter_.aux();
    std::vector<std::pair<std::size_t, std::size_t>> unique;  // shell, its first column
    for (std::size_t u : sym_->unique_shells())
      unique.push_back({u, unique.empty() ? 0 : unique.back().second + aux.shell(unique.back().first).nfunc});
    std::stable_sort(unique.begin(), unique.end(), [&](const auto& a, const auto& b) {  // compact: small self-repulsion
      return M(cols_[a.second], cols_[a.second]) < M(cols_[b.second], cols_[b.second]);
    });
    std::vector<std::size_t> f;  // the function at each place of L
    for (const auto& [u, c] : unique) {
      std::vector<std::size_t> orbit;
      for (const auto& g : sym_->shell_image()) orbit.push_back(g[u]);
      std::sort(orbit.begin(), orbit.end());  // u, the lowest, comes first
      orbit.erase(std::unique(orbit.begin(), orbit.end()), orbit.end());
      for (std::size_t s : orbit) {
        order.push_back(s);
        for (int k = 0; k < aux.shell(s).nfunc; ++k) f.push_back(aux.offset(s) + k);
      }
    }
    L = Matrix(n, n);
    for (std::size_t p = 0; p < n; ++p)
      for (std::size_t q = 0; q <= p; ++q) L(p, q) = M(f[p], f[q]);
    const int nn = (int)n;
    int info = 0;
    DUSK_LAPACK(dpotrf)("U", &nn, L.data(), &nn, &info);  // column-major U^T U = row-major L L^T
    std::size_t at = 0;  // the block of the orbit of u
    for (const auto& [u, c] : unique) {
      if (info != 0) break;
      const std::size_t nf = aux.shell(u).nfunc, m = nf * (std::size_t)mult_[c];
      Matrix Qt(m, m);
      for (std::size_t p = 0; p < m; ++p) std::copy_n(L.data() + (at + p) * n + at, p + 1, Qt.data() + p * m);
      info = dusk::blas::polar((int)m, Qt.data());
      for (std::size_t p = 0; p < m; ++p)
        for (std::size_t k = 0; k < nf; ++k) X[(at + p) * nu + c + k] = Qt(k, p) * std::sqrt(mult_[c]);
      at += m;
    }
    if (info == 0) return X;
    L = Matrix(), order.clear(), std::fill(X.begin(), X.end(), 0.0);
  }
  const Matrix V = la::eigh(std::move(M), l);
  M = Matrix(n, n);
  std::size_t nd = fitter_.info().ndropped;
  while (nd < n && !(l[nd] > 0)) ++nd;
  while (nd > 0 && nd < n && l[nd] - l[nd - 1] <= 1e-6 * l[nd] + 4e-15 * l[n - 1]) ++nd;
  const std::size_t nk = n - nd;
  if (nk == 0) return X;
  Matrix A(n, nk);
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t k = 0; k < nk; ++k) A(p, k) = V(p, nd + k) / std::sqrt(std::sqrt(l[nd + k]));
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)n, (int)n, (int)nk, 1.0, A.data(), (int)nk, A.data(), (int)nk,
              0.0, M.data(), (int)n);
  M = sym_->average(M, threads_);
  for (std::size_t p = 0; p < n; ++p)
    for (std::size_t c = 0; c < nu; ++c) X[p * nu + c] = M(p, cols_[c]) * std::sqrt(mult_[c]);
  return X;
}

// B_ (or B32_) of a reduced builder. J only: the raw (mu nu|P) for P in U. With K: B_U = (mu nu|P) X[:, U] sqrt(m), the
// integrals over all P, one batch of pairs at a time.
void RIBuilder::reduced_tensor(const bite::Basis& aux, const std::vector<bite::ShellPair>& pairs, bool exchange) {
  const std::size_t nu = ncol_;
  const bool single = !B32_.empty();
  if (B_.empty() && B32_.empty()) return;
  // J only in single precision takes the fitted form too: the metric's inverse amplified the rounding of raw integrals
  // stored as float (H2O def2-SVP: J off by 9e-6 against 1e-7 of the whole builder)
  if (!exchange && !single) {
    // the auxiliary shells of the unique atoms as a basis of their own: the same functions, in the order of cols_
    std::vector<bite::Shell> shells;
    for (std::size_t s : sym_->unique_shells()) shells.push_back(aux.input_shells()[s]);
    const bite::Basis sub(std::move(shells), aux.angular(), aux.normalization());
    raw_ = true;
    bite::coulomb_3c_pairs(basis_, sub, pairs, B_.data(), fitter_.options().exec);
    return;
  }
  const MklThreads guard(threads_);
  const std::size_t na = fitter_.naux();
  Matrix L;
  std::vector<std::size_t> order;
  const std::vector<double> X = symmetric_root(L, order);
  std::vector<bite::Shell> shells;
  for (std::size_t s : order) shells.push_back(aux.input_shells()[s]);
  std::optional<bite::Basis> ordered;
  if (L.rows) ordered.emplace(std::move(shells), aux.angular(), aux.normalization());
  std::size_t at = 0;  // rows done
  constexpr std::size_t bs = 64;  // fixed blocks of rows: the same bits for every thread count
  for (const auto& b : make_batches(basis_, pairs, std::max<std::size_t>(1, temp_bytes_ / (8 * na)))) {
    buf_.resize(b.nrow * na);
    bite::coulomb_3c_pairs(basis_, ordered ? *ordered : aux, b.pairs, buf_.data(), fitter_.options().exec);
    const std::ptrdiff_t nb = (std::ptrdiff_t)((b.nrow + bs - 1) / bs);
    OmpExceptions ex;
    dusk::blas::ThreadScope serial_blas(1);
#pragma omp parallel num_threads(team(threads_))
    {
      const int old = dusk::blas::set_num_threads_local(1);
      std::vector<double> t;
#pragma omp for schedule(dynamic, 1)
      for (std::ptrdiff_t k = 0; k < nb; ++k) ex.run([&] {
        const std::size_t r0 = (std::size_t)k * bs, m = std::min(bs, b.nrow - r0);
        if (single) t.resize(m * nu);
        double* out = single ? t.data() : B_.data() + (at + r0) * nu;
        if (L.rows)
          cblas_dtrsm(CblasRowMajor, CblasRight, CblasLower, CblasTrans, CblasNonUnit, (int)m, (int)na, 1.0, L.data(), (int)na,
                      buf_.data() + r0 * na, (int)na);
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)m, (int)nu, (int)na, 1.0, buf_.data() + r0 * na, (int)na,
                    X.data(), (int)nu, 0.0, out, (int)nu);
        if (single) std::copy(t.begin(), t.end(), B32_.begin() + (at + r0) * nu);
      });
      dusk::blas::set_num_threads_local(old);
    }
    ex.rethrow();
    at += b.nrow;
  }
  buf_ = {};
}

std::size_t RIBuilder::thread_buffer_bytes(std::size_t nbf, std::size_t naux, std::size_t nd, int threads) {
  return static_cast<std::size_t>(team(threads)) * sizeof(double) * (nd * nbf * nbf + nbf * (std::min(kQSub, naux) + nd * nbf) + naux);
}

std::size_t RIBuilder::estimated_bytes() const {
  if (in_core())
    return B_.size() * sizeof(double) + B32_.size() * sizeof(float) + zo_.capacity() * sizeof(double) + zof_.capacity() * sizeof(float) +
           temp_bytes_ + thread_bytes_;
  std::size_t rows = 0;
  for (const Batch& b : batches_) rows = std::max(rows, b.nrow);
  return rows * fitter_.naux() * sizeof(double) + static_cast<std::size_t>(budget_ / 2) + thread_bytes_;
}

std::size_t RIBuilder::in_core_bytes(const bite::Basis& basis, const bite::Basis& aux, const Options& opt, double omega,
                                     std::size_t columns) {
  std::size_t rows = 0;
  for (const auto& p : bite::coulomb_3c_significant_pairs(basis, aux, fit_options(opt, omega).exec))
    rows += basis.shell(p.i).nfunc * basis.shell(p.j).nfunc;
  const bool single = opt.ri_single_precision || std::getenv("DUSK_RI_SINGLE") != nullptr;  // as make_jk
  const std::size_t nd = opt.reference == Reference::Restricted ? 1 : 2;
  return rows * (columns ? columns : aux.nbf()) * (single ? sizeof(float) : sizeof(double)) +
         static_cast<std::size_t>(std::min(opt.memory_mb / 4, 256.0) * kMB) +
         thread_buffer_bytes(basis.nbf(), aux.nbf(), nd, opt.threads);
}

std::size_t RIBuilder::memory_bytes(std::size_t response_columns) const {
  const std::size_t base = estimated_bytes();
  if (!in_core() || response_columns == 0) return base;
  // as build_response decides (B Co next to B within the budget); what zo_ holds already is in estimated_bytes()
  const double held = 8.0 * (double)B_.size() + 4.0 * (double)B32_.size() + (double)temp_bytes_;
  const double zo = 8.0 * (double)basis_.nbf() * (double)response_columns * (double)(ncol_ - q0_);
  if (held + zo > budget_) return base;
  return base + static_cast<std::size_t>(std::max(0.0, zo - 8.0 * (double)zo_.capacity() - 4.0 * (double)zof_.capacity()));
}

void RIBuilder::limit_memory(std::size_t bytes) {
  if (in_core()) budget_ = std::min(budget_, std::max(0.0, static_cast<double>(bytes) - static_cast<double>(thread_bytes_)));
}

void RIBuilder::fit_tensor() {
  if (sym_ && raw_) throw std::logic_error("RIBuilder: a builder of the unique auxiliary shells made for J only");
  if (!std::exchange(raw_, false)) return;
  Timer tm("ri_btensor");
  apply_root(xu_.empty() ? fitter_.inverse_root().data() : xu_.data(), fitter_.info().method == bite::FitInfo::Method::Cholesky, fitter_.info().ndropped, fitter_.naux(),
             batches_[0].nrow, B_.data(), team(threads_));
  std::vector<double>().swap(xu_);
}

void RIBuilder::short_range_metric(const Options& opt) {
  Timer tm("ri_fitter");
  const MklThreads guard(threads_);
  const std::size_t n = fitter_.naux();
  const int ni = (int)n;
  const double* X = fitter_.inverse_root().data();
  // H = X^T W X = 1 + sr X^T (P|erfc|Q) X; a dropped direction (zero column of X) keeps the 1
  std::vector<double> U = bite::coulomb_2c(fitter_.aux(), fit_options(opt, omega_sr_).exec);
  if (fitter_.info().method == bite::FitInfo::Method::Cholesky) {  // X upper triangular
    cblas_dtrmm(CblasRowMajor, CblasRight, CblasUpper, CblasNoTrans, CblasNonUnit, ni, ni, 1.0, X, ni, U.data(), ni);
    cblas_dtrmm(CblasRowMajor, CblasLeft, CblasUpper, CblasTrans, CblasNonUnit, ni, ni, sr_, X, ni, U.data(), ni);
  } else {
    const std::vector<double> M = U;
    std::vector<double> T(n * n);
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, ni, ni, ni, 1.0, M.data(), ni, X, ni, 0.0, T.data(), ni);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, ni, ni, ni, sr_, X, ni, T.data(), ni, 0.0, U.data(), ni);
  }
  for (std::size_t i = 0; i < n; ++i) U[i * n + i] += 1.0;
  // the lower factor of H with its rows and columns in reverse order, turned back, is U
  std::reverse(U.begin(), U.end());
  int nn = ni, info = 0;
  DUSK_LAPACK(dpotrf)("U", &nn, U.data(), &nn, &info);  // column-major upper = row-major lower
  if (info != 0) throw std::runtime_error("RI-K of a range-separated hybrid: its operator is not positive in the auxiliary basis (ri_rsh_one_tensor)");
  std::reverse(U.begin(), U.end());
  for (std::size_t i = 0; i < n; ++i) std::fill_n(U.begin() + i * n, i, 0.0);
  xu_.assign(X, X + n * n);
  cblas_dtrmm(CblasRowMajor, CblasRight, CblasUpper, CblasNoTrans, CblasNonUnit, ni, ni, 1.0, U.data(), ni, xu_.data(), ni);
  DUSK_LAPACK(dtrtri)("L", "N", &nn, U.data(), &nn, &info);  // column-major lower = row-major upper
  uinv_ = std::move(U);
}

double RIBuilder::b(std::size_t mu, std::size_t nu, std::size_t q) const {
  if (sym_) throw std::logic_error("RIBuilder::b: not for a builder of the unique auxiliary shells");
  const_cast<RIBuilder*>(this)->fit_tensor();
  const Rows& r = batches_.at(0).rows;
  for (std::size_t j = r.ptr[mu]; j < r.ptr[mu + 1]; ++j)
    if (r.src[j] == nu) return B_.empty() ? B32_[r.row[j] * fitter_.naux() + q] : B_[r.row[j] * fitter_.naux() + q];
  return 0.0;
}

std::vector<bite::ShellPair> RIBuilder::pairs() const {
  std::vector<bite::ShellPair> out;
  for (const Batch& b : batches_) out.insert(out.end(), b.pairs.begin(), b.pairs.end());
  return out;
}

void RIBuilder::fitted_pairs(const Matrix& V, const Matrix& W, std::vector<double>& b) {
  const MklThreads guard(threads_);
  const std::size_t n = basis_.nbf(), na = fitter_.naux(), l = V.cols, r = W.cols;
  const int nt = team(threads_);
  if (!sym_) fit_tensor();
  b.assign(l * r * na, 0.0);
  if (l == 0 || r == 0) return;
  // B batch by batch (read from disk or recomputed, as for K), all Q at once: Z is n r naux doubles. A reduced builder
  // holds other columns than the gradient differentiates: the whole B is recomputed here as well
  if (!in_core() || sym_) {
    std::vector<double> z(n * r * na, 0.0);
    std::vector<std::vector<double>> work;
    double read_seconds = 0;
    std::size_t read_batches = 0;
    const std::vector<Batch> own =
        sym_ ? make_batches(basis_, pairs(), std::max<std::size_t>(1, temp_bytes_ / (8 * na))) : std::vector<Batch>();
    const std::vector<Batch>& list = sym_ ? own : batches_;
    for (std::size_t i = 0; i < list.size(); ++i) {
      if (sym_) {
        buf_.resize(list[i].nrow * na);
        b_tensor_pairs(fitter_, basis_, list[i].pairs, buf_.data(), nt, xroot_, xu_);
      } else {
        load_batch(i, read_seconds, read_batches);
      }
      half_transform(buf_.data(), na, list[i].rows, 0, na, W.data(), r, r, z.data(), nt, work);
    }
    if (sym_) buf_ = {}, std::vector<double>().swap(xroot_);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)l, (int)(r * na), (int)n, 1.0, V.data(), (int)l, z.data(),
                (int)(r * na), 0.0, b.data(), (int)(r * na));  // [i][j][Q], the layout of b
    return;
  }
  // Z[mu][j][q] for a block of Q as in exchange(), then b[i][j][q] = sum_mu V(mu, i) Z[mu][j][q]
  const std::size_t nq = std::clamp<std::size_t>(temp_bytes_ / (8 * n * r), 1, na);
  std::vector<double> z(n * r * nq), t(l * r * nq);
  std::vector<std::vector<double>> work;
  for (std::size_t qb = 0; qb < na; qb += nq) {
    const std::size_t q = std::min(nq, na - qb);
    if (!B_.empty()) half_transform(B_.data(), na, batches_[0].rows, qb, q, W.data(), r, r, z.data(), nt, work, true);
    else half_transform(B32_.data(), na, batches_[0].rows, qb, q, W.data(), r, r, z.data(), nt, work, true);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)l, (int)(r * q), (int)n, 1.0, V.data(), (int)l, z.data(),
                (int)(r * q), 0.0, t.data(), (int)(r * q));
#pragma omp parallel for schedule(static) num_threads(nt)
    for (std::ptrdiff_t ij = 0; ij < (std::ptrdiff_t)(l * r); ++ij) std::copy_n(t.data() + ij * q, q, b.data() + ij * na + qb);
  }
}

void RIBuilder::set_symmetry(std::shared_ptr<const BasisSymmetry> orbital, std::shared_ptr<const BasisSymmetry> aux) {
  if (in_core() || sym_ || orbital == orb_sym_) return;
  orb_sym_ = std::move(orbital), aux_sym_ = std::move(aux);
  pair_orbit_ = orb_sym_->pair_orbits();
}

// From PR 52 (Florian Kleemiss): D on one shell pair per orbit times the orbit size (the others zero, so screened),
// gamma averaged over the group, the usual solve with the whole metric, J of the same pairs times the orbit size
void RIBuilder::skeleton_coulomb(std::size_t nd, std::vector<double>& d, std::vector<double>& j) {
  const std::size_t n = basis_.nbf(), na = fitter_.naux();
  std::vector<unsigned char> mask(pair_orbit_.size());
  for (std::size_t p = 0; p < mask.size(); ++p) mask[p] = pair_orbit_[p] != 0;
  const auto weigh = [&](std::vector<double>& m) {
    for (std::size_t i = 0, p = 0; i < basis_.nshell(); ++i)
      for (std::size_t k = 0; k <= i; ++k, ++p) {
        if (pair_orbit_[p] == 1) continue;
        const double w = static_cast<double>(pair_orbit_[p]);
        const auto a = basis_.shell(i), b = basis_.shell(k);
        for (std::size_t s = 0; s < nd; ++s)
          for (std::size_t x = a.offset; x < a.offset + static_cast<std::size_t>(a.nfunc); ++x)
            for (std::size_t y = b.offset; y < b.offset + static_cast<std::size_t>(b.nfunc); ++y) {
              m[(s * n + x) * n + y] *= w;
              if (i != k) m[(s * n + y) * n + x] *= w;
            }
      }
  };
  weigh(d);
  std::vector<double> g(nd * na), c(nd * na);
  bite::ExecOptions e = fitter_.options().exec;
  bite::contract_3c_density(basis_, fitter_.aux(), bite::FitMetric::Coulomb, nd, d.data(), g.data(), e);
  for (std::size_t s = 0; s < nd; ++s) aux_sym_->average_unique(g.data() + s * na), aux_sym_->expand(g.data() + s * na);
  fitter_.solve(nd, g.data(), c.data());
  e.pair_mask = mask;
  bite::contract_3c_coefficients(basis_, fitter_.aux(), bite::FitMetric::Coulomb, nd, c.data(), j.data(), e);
  weigh(j);
}

void RIBuilder::coulomb(const std::vector<Matrix>& D, std::vector<Matrix>& J) {
  const std::size_t n = basis_.nbf(), nd = D.size(), na = ncol_;
  J.assign(nd, Matrix(n, n));
  if (!in_core()) {
    std::vector<double> d(nd * n * n), j(nd * n * n);
    for (std::size_t s = 0; s < nd; ++s) std::copy(D[s].a.begin(), D[s].a.end(), d.begin() + s * n * n);
    Timer tm("ri_fit_coulomb");  // B not in core: J by the fitter
    if (skeleton_) skeleton_coulomb(nd, d, j);
    else fitter_.coulomb_matrix(basis_, nd, d.data(), j.data());
    for (std::size_t s = 0; s < nd; ++s) std::copy(j.begin() + s * n * n, j.begin() + (s + 1) * n * n, J[s].a.begin());
    return;
  }
  Timer tm("ri_j");
  const Batch& b = batches_[0];
  std::vector<double> d(b.nrow), gamma(na), j(b.nrow), full, c;
  // raw integrals: the metric. M^-1 = X X^T, B = (mu nu|P) X. Short range: (U^T U)^-1 between the two factors B.
  // Reduced: gamma of the unique shells gives the whole one by rotation, c = M^-1 gamma with the whole metric, and
  // J~ = sum_{P in U} m_P (mu nu|P) c_P
  const double* X = sym_ ? nullptr : raw_ ? fitter_.inverse_root().data() : uinv_.empty() ? nullptr : uinv_.data();
  if (raw_ && sym_) full.resize(fitter_.naux()), c.resize(fitter_.naux());
  auto metric = [&](double* g) {
    if (X) return metric_step(X, na, g);
    if (!raw_) return;
    for (std::size_t q = 0; q < na; ++q) full[cols_[q]] = g[q];
    sym_->expand(full.data());
    fitter_.solve(1, full.data(), c.data());
    // c onto the invariant vectors: its rounding noise along near-null directions of the metric (1.5e-7 in J of benzene
    // without this) is damped only in a sum over all shells, which the average of J~ stands for with an invariant c
    sym_->average_unique(c.data());
    for (std::size_t q = 0; q < na; ++q) g[q] = mult_[q] * c[cols_[q]];
  };
  for (std::size_t s = 0; s < nd; ++s) {
    auto each = [&](auto&& f) {
      std::size_t o = 0;
      for (const auto& p : b.pairs) {
        const auto si = basis_.shell(p.i), sj = basis_.shell(p.j);
        for (int a = 0; a < si.nfunc; ++a)
          for (int c = 0; c < sj.nfunc; ++c, ++o) f(si.offset + a, sj.offset + c, p.i == p.j, o);
      }
    };
    // diagonal shell blocks hold (mu nu) and (nu mu) as separate rows, off-diagonal blocks one row for both
    each([&](std::size_t m, std::size_t v, bool diag, std::size_t o) { d[o] = diag ? D[s](m, v) : D[s](m, v) + D[s](v, m); });
    if (!B_.empty()) coulomb_rows(B_.data(), b.nrow, na, d.data(), gamma.data(), j.data(), team(threads_), metric);
    else coulomb_rows(B32_.data(), b.nrow, na, d.data(), gamma.data(), j.data(), team(threads_), metric);
    each([&](std::size_t m, std::size_t v, bool, std::size_t o) { J[s](m, v) = J[s](v, m) = j[o]; });
  }
}

// K of the orbitals W by BITE's screened RI exchange; false (K as it was): nothing to screen, the loops of exchange()
// are the faster way. After two refusals in a row the builder does not ask again (the guess orbitals may be less local
// than the later ones; a refusal costs about as much as 1 % of a K build).
bool RIBuilder::screened_exchange(const Matrix& W, const std::vector<Seg>& seg, std::size_t nd, std::vector<Matrix>& K) {
  if (!rik_allowed_ || B_.empty() || low_) return false;
  const std::size_t n = basis_.nbf(), nt = (std::size_t)team(threads_);
  if (!rik_) {
    bite::RiExchangeOptions ro;
    ro.nthreads = threads_;
    ro.threshold = rik_threshold_;
    // Z gets temp_bytes_ less the norms, the row table, the copies of W, the contiguous K of two densities and (few
    // threads) the partial sums of K beyond the private K of the loops, which are released here
    const std::size_t sums = 3 * nd + nt + (nd > 1 ? nd : 0), priv = nd * nt;
    const std::size_t tables = B_.size() / 64 + 24 * batches_[0].nrow + 20 * n * W.cols + 8 * n * n * (sums - std::min(sums, priv));
    ro.buffer_bytes = std::max<std::size_t>(temp_bytes_ - std::min(temp_bytes_, tables), 8u << 20);
    rik_ = std::make_unique<bite::RiExchange>(basis_, fitter_, batches_[0].pairs, B_.data(), ro);
    if (!rik_->can_screen()) {  // compact molecule
      rik_.reset(), rik_allowed_ = false;
      return false;
    }
  }
  release_scratch();
  std::vector<std::size_t> ncol(nd, 0);
  std::vector<double> sign(W.cols);
  for (const Seg& g : seg) {  // in the order of the spins
    ncol[g.spin] += g.c1 - g.c0;
    std::fill(sign.begin() + g.c0, sign.begin() + g.c1, g.sign);
  }
  std::vector<double> k(nd > 1 ? nd * n * n : 0);
  Timer tm("ri_k_screened");
  if (!rik_->exchange_if_screened(nd, ncol.data(), W.data(), nd > 1 ? k.data() : K[0].data(), sign.data())) {
    if (++rik_refused_ == 2) rik_.reset(), rik_allowed_ = false;
    else rik_->release_buffers();
    return false;
  }
  rik_refused_ = 0;
  for (std::size_t s = 0; nd > 1 && s < nd; ++s) std::copy_n(k.data() + s * n * n, n * n, K[s].data());
  // operations per auxiliary function of this build and of exchange_occ() for the same orbitals
  const double full = (double)(n * n * W.cols), half = 2.0 * (double)batches_[0].rows.row.size() * (double)W.cols;
  double occ = half;
  for (std::size_t s = 0; s < nd; ++s) occ += 4.0 * (double)(n * ncol[s] * ncol[s]);
  rik_occ_ratio_ = (rik_->stats().half_fraction * half + rik_->stats().product_fraction * full) / occ;
  return true;
}

bool RIBuilder::prefers_screened() const {
  if (!screen_ || !rik_allowed_ || low_ || B_.empty()) return false;
  return rik_occ_ratio_ < 1;  // 0: no screened build yet, the next one tells
}

// K[spin] = sum over segments sign * Z_seg Z_seg^T, Z[mu][i][Q] = sum_nu W[nu][i] B[mu nu][Q]
void RIBuilder::exchange(const Matrix& W, const std::vector<Seg>& seg, std::size_t nd, std::vector<Matrix>& K,
                         const Matrix* Wo) {
  const std::size_t n = basis_.nbf(), na = ncol_, q0 = q0_, rtot = W.cols;
  const int nt = team(threads_);
  K.assign(nd, Matrix(n, n));
  last_passes_ = 0;
  if (rtot == 0) return;
  fit_tensor();
  if (screen_ && !Wo && screened_exchange(W, seg, nd, K)) return;
  if (rik_) rik_->release_buffers();  // the loops run now: only one set of buffers at a time
  drop_large_blocks();
  // per thread and density a private upper triangle of K, summed at the end (measured against one threaded dsyrk
  // per segment, sucrose def2-SVP: no difference at 8 threads, 1.2x faster at 24; docs\performance-rijk.md)
  kpriv_.resize((std::size_t)nt * nd * n * n);  // cleared by the threads in the first contract, not serially here
  bool clear = true;
  // set_low_precision: Z (and Zo) and its ssyrk (sgemm) in float, in core only, the slices of a thread in one Q block
  // accumulated in a per-thread float K that is then added to the double private K (an add per slice cost the whole gain
  // of the ssyrk on gly15: k = 4 columns x 127 Q per slice, nbf 1089). The buffers of one precision are released when the other
  // runs, so the two never add up (the float ones are within the gather-buffer share of thread_buffer_bytes).
  const bool low = low_ && in_core();
  if (low) {
    z_ = std::vector<double>(), work_ = std::vector<std::vector<double>>();
    kf_.resize((std::size_t)nt * nd * n * n);
  } else if (!zf_.empty() || !kf_.empty()) {
    zf_ = std::vector<float>(), kf_ = std::vector<float>(), workf_ = std::vector<std::vector<float>>();
  }
  // Z for a block of columns [c0, c1) of W and nq values of Q; dsyrk per slice of columns of a segment, or with zo
  // (the same layout for Wo) dgemm into the whole private K: sign Z Zo^T, K = that + its transpose
  auto contract = [&](std::size_t c0, std::size_t c1, std::size_t nq, const double* zo = nullptr, const float* zof = nullptr) {
    Timer tm("ri_k_dsyrk");
    const std::size_t rw = c1 - c0;
    struct Slice {
      std::size_t a, e;
      const Seg* g;
    };
    std::vector<Slice> sl;
    for (const Seg& g : seg) {
      const std::size_t a = std::max(g.c0, c0), e = std::min(g.c1, c1);
      if (a >= e) continue;
      const std::size_t len = std::max<std::size_t>(1, (e - a) / (4 * (std::size_t)nt) + 1);
      for (std::size_t x = a; x < e; x += len) sl.push_back({x, std::min(e, x + len), &g});
    }
    dusk::blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(nt)
    {
      const int old = dusk::blas::set_num_threads_local(1);
      const int tid = omp_get_thread_num(), nth = omp_get_num_threads();
      if (clear)  // every slice, also of threads a smaller team leaves out: the fold below reads all nt
        for (int u = tid; u < nt; u += nth) std::fill_n(kpriv_.data() + (std::size_t)u * nd * n * n, nd * n * n, 0.0);
      double* kp = kpriv_.data() + (std::size_t)tid * nd * n * n;
      float* kfs = low ? kf_.data() + (std::size_t)tid * nd * n * n : nullptr;
      bool used[2] = {false, false};  // low: this thread's float K of a spin holds slices of this call
      // static: slice x always goes to thread x % nt, accumulated in slice order, so the private K (and the fixed-order fold
      // below) do not depend on thread timing: bit-reproducible for a fixed thread count. The slices have equal length.
#pragma omp for schedule(static, 1)
      for (std::ptrdiff_t x = 0; x < (std::ptrdiff_t)sl.size(); ++x) {
        const std::size_t at = (sl[x].a - c0) * nq;
        const int k = (int)((sl[x].e - sl[x].a) * nq), ld = (int)(rw * nq);
        if (zo)  // the whole Z Zo^T, its transpose added in the fold below (dgemm: dsyr2k was 1.25x slower, one sucrose run)
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)n, (int)n, k, sl[x].g->sign, z_.data() + at, ld,
                      zo + at, ld, 1.0, kp + sl[x].g->spin * n * n, (int)n);
        else if (low) {
          const std::size_t sp = sl[x].g->spin;
          const float sg = (float)sl[x].g->sign, keep = used[sp] ? 1.0f : 0.0f;
          if (zof) cblas_sgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)n, (int)n, k, sg, zf_.data() + at, ld, zof + at, ld, keep, kfs + sp * n * n, (int)n);
          else cblas_ssyrk(CblasRowMajor, CblasUpper, CblasNoTrans, (int)n, k, sg, zf_.data() + at, ld, keep, kfs + sp * n * n, (int)n);
          used[sp] = true;
        } else
          cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans, (int)n, k, sl[x].g->sign, z_.data() + at, ld, 1.0,
                      kp + sl[x].g->spin * n * n, (int)n);
      }
      // low: the float K of this call (all its slices of a Q block) once into the double private K
      for (std::size_t sp = 0; sp < nd; ++sp)
        if (used[sp]) {
          const float* f = kfs + sp * n * n;
          double* d = kp + sp * n * n;
          for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = zof ? 0 : i; j < n; ++j) d[i * n + j] += f[i * n + j];
        }
      dusk::blas::set_num_threads_local(old);
    }
    clear = false;
  };
  if (low) {
    Timer tlow("ri_k_single");  // inclusive of its ri_k_dgemm / ri_k_dsyrk; calls = single-precision builds
    const std::size_t nq = std::clamp<std::size_t>(temp_bytes_ / (8 * n * rtot), 1, na - q0);
    zf_.resize(n * rtot * nq);
    const auto transform = [&](const std::vector<float>& w, std::size_t qb, std::size_t q, float* z) {
      Timer tm("ri_k_dgemm");
      if (!B_.empty()) half_transform(B_.data(), na, batches_[0].rows, qb, q, w.data(), rtot, rtot, z, nt, workf_, true);
      else half_transform(B32_.data(), na, batches_[0].rows, qb, q, w.data(), rtot, rtot, z, nt, workf_, true);
    };
    const std::vector<float> wf(W.a.begin(), W.a.end());
    std::vector<float> wo;
    if (Wo && !(!zof_.empty() && zo_nq_ == nq && zo_w_.rows == Wo->rows && zo_w_.cols == Wo->cols && zo_w_.a == Wo->a)) {
      zo_w_ = Matrix(), zo_ = std::vector<double>();  // invalid until every block is in
      wo.assign(Wo->a.begin(), Wo->a.end());
      zof_.resize(n * rtot * (na - q0));
    }
    for (std::size_t qb = q0; qb < na; qb += nq) {
      const std::size_t q = std::min(nq, na - qb);
      float* zo = Wo ? zof_.data() + n * rtot * (qb - q0) : nullptr;
      if (!wo.empty()) transform(wo, qb, q, zo);
      transform(wf, qb, q, zf_.data());
      contract(0, rtot, q, nullptr, zo);
    }
    if (!wo.empty()) zo_w_ = *Wo, zo_nq_ = nq;
  } else if (in_core()) {
    const std::size_t nq = std::clamp<std::size_t>(temp_bytes_ / (8 * n * rtot), 1, na - q0);
    z_.resize(n * rtot * nq);
    const auto transform = [&](const Matrix& w, std::size_t qb, std::size_t q, double* z) {
      Timer tm("ri_k_dgemm");
      if (!B_.empty()) half_transform(B_.data(), na, batches_[0].rows, qb, q, w.data(), rtot, rtot, z, nt, work_, true);
      else half_transform(B32_.data(), na, batches_[0].rows, qb, q, w.data(), rtot, rtot, z, nt, work_, true);
    };
    const bool fresh = Wo && !(!zo_.empty() && zo_nq_ == nq && zo_w_.rows == Wo->rows && zo_w_.cols == Wo->cols && zo_w_.a == Wo->a);
    if (fresh) {
      zo_w_ = Matrix(), zof_ = std::vector<float>();  // invalid until every block is in
      zo_.resize(n * rtot * (na - q0));
    }
    for (std::size_t qb = q0; qb < na; qb += nq) {
      const std::size_t q = std::min(nq, na - qb);
      double* zo = Wo ? zo_.data() + n * rtot * (qb - q0) : nullptr;
      if (fresh) transform(*Wo, qb, q, zo);
      transform(W, qb, q, z_.data());
      contract(0, rtot, q, zo);
    }
    if (fresh) zo_w_ = *Wo, zo_nq_ = nq;
  } else {
    // shortcut: B is recomputed once per block of W columns that fits half the budget as Z; with
    // nbf * rank * naux * 8 bytes above it the integrals are done several times per build. Upgrade: Q-blocked B batches.
    const std::size_t nq = na - q0, rb = direct_columns(rtot);
    last_passes_ = (rtot + rb - 1) / rb;
    // K stays RI-K however many passes (memory_mb and spill never change the result); recomputing B many times per build
    // is slow (sucrose def2-SVP HF, 8 threads, spill Never: 7 passes 1.5x, 46 passes > 13x the SCF time of the exact
    // K that used to take over here), so say once what would avoid it
    if (last_passes_ > 2 && !meter_.wanted() && !passes_noted_ && verbosity_ >= 1) {
      passes_noted_ = true;
      std::size_t rows = 0;
      for (const Batch& b : batches_) rows += b.nrow;
      const double tb = static_cast<double>(thread_bytes_), core = std::ceil((8.0 * rows * na + tb) / 0.75 / kMB),
                   once = std::ceil((2.0 * 8.0 * n * nq * rtot + tb) / 0.75 / kMB);  // Z gets half the budget
      char alt[64] = "";
      if (once < core) std::snprintf(alt, sizeof alt, ", %.0f: B once per build", once);
      std::printf("     RI-K tensor B (%.0f MB) does not fit memory_mb and is not on disk: computed %zu times per build "
                  "(memory_mb %.0f: B in memory%s; or spill Auto with a usable scratch_dir)\n",
                  8.0 * rows * na / kMB, last_passes_, core, alt);
    }
    z_.resize(n * rb * nq);
    double read_seconds = 0;
    std::size_t read_batches = 0;
    for (std::size_t c0 = 0; c0 < rtot; c0 += rb) {
      const std::size_t c1 = std::min(rtot, c0 + rb);
      std::fill(z_.begin(), z_.begin() + n * (c1 - c0) * nq, 0.0);
      for (std::size_t i = 0; i < batches_.size(); ++i) {
        load_batch(i, read_seconds, read_batches);
        Timer tm("ri_k_dgemm");
        half_transform(buf_.data(), na, batches_[i].rows, q0, nq, W.data() + c0, rtot, c1 - c0, z_.data(), nt, work_);
      }
      contract(c0, c1, nq);
    }
    if (read_batches > 0 && disk_) {
      if (!meter_.read(read_seconds * static_cast<double>(batches_.size()) / static_cast<double>(read_batches)))
        drop_disk("");
    }
  }
  if (clear) std::fill(kpriv_.begin(), kpriv_.end(), 0.0);  // no contract ran (every Q dropped)
  {
    Timer tm("ri_k_reduce");
#pragma omp parallel for schedule(static) num_threads(nt)
    for (std::ptrdiff_t i = 0; i < (std::ptrdiff_t)n; ++i)
      for (std::size_t s = 0; s < nd; ++s)
        for (int t = 0; t < nt; ++t) {
          const double* src = kpriv_.data() + ((std::size_t)t * nd + s) * n * n;
          double* dst = K[s].data() + i * n;
          if (Wo) for (std::size_t j = i; j < n; ++j) dst[j] += src[i * n + j] + src[j * n + i];
          else for (std::size_t j = i; j < n; ++j) dst[j] += src[i * n + j];
        }
  }
  for (auto& k : K)
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) k(i, j) = k(j, i);
}

void RIBuilder::release_scratch() {
  z_ = std::vector<double>(), kpriv_ = std::vector<double>(), work_ = std::vector<std::vector<double>>();
  zf_ = std::vector<float>(), kf_ = std::vector<float>(), workf_ = std::vector<std::vector<float>>();
}

void RIBuilder::drop_large_blocks() {
  if (!in_core()) return;  // there Z has half the budget
  if (sizeof(double) * z_.capacity() > temp_bytes_) z_ = std::vector<double>();
  if (sizeof(float) * zf_.capacity() > temp_bytes_) zf_ = std::vector<float>();
}

template <class R>
bool RIBuilder::exchange_occ(const Matrix& W, const std::vector<Seg>& seg, std::size_t nd, std::vector<Matrix>& K,
                             std::vector<R>& z, std::vector<std::vector<R>>& work) {
  const std::size_t n = basis_.nbf(), na = ncol_, q0 = q0_, rtot = W.cols;
  if (rtot == 0) return false;
  fit_tensor();
  if (rik_) rik_->release_buffers();
  // up to 1 GB for Z where build_response's B Co fits the budget, whose place it takes: at 256 MB 1700 functions and 164
  // orbitals leave 120 Q per block, and the half transform took 73 s instead of 60
  const double zo = 8.0 * (double)n * (double)rtot * (double)(na - q0);
  const bool room = 8.0 * (double)B_.size() + 4.0 * (double)B32_.size() + (double)temp_bytes_ + zo + (rik_ ? (double)rik_->bytes() : 0.0) <= budget_;
  const std::size_t tb = room ? std::max<std::size_t>(temp_bytes_, (std::size_t)std::min(zo, 1024.0 * kMB)) : temp_bytes_;
  const std::size_t nq = std::clamp<std::size_t>(tb / (sizeof(R) * n * rtot), 1, na - q0);
  z.resize(n * rtot * nq);
  const std::vector<R> w(W.a.begin(), W.a.end());
  std::vector<Matrix> V;
  std::vector<std::vector<R>> v, x;
  for (const Seg& g : seg) V.emplace_back(n, g.c1 - g.c0), v.emplace_back(n * (g.c1 - g.c0)), x.emplace_back((g.c1 - g.c0) * (g.c1 - g.c0) * nq);
  for (std::size_t qb = q0; qb < na; qb += nq) {
    const std::size_t q = std::min(nq, na - qb), ld = rtot * q;
    {
      Timer tm("ri_k_dgemm");
      if (!B_.empty()) half_transform(B_.data(), na, batches_[0].rows, qb, q, w.data(), rtot, rtot, z.data(), team(threads_), work, true);
      else half_transform(B32_.data(), na, batches_[0].rows, qb, q, w.data(), rtot, rtot, z.data(), team(threads_), work, true);
    }
    Timer tm("ri_k_occ");
    for (std::size_t k = 0; k < seg.size(); ++k) {  // X[i][j q] = sum_mu W[mu][i] Z[mu][j q], V[mu][i] += Z X^T
      const std::size_t r = seg[k].c1 - seg[k].c0, rq = r * q;
      const R* zs = z.data() + seg[k].c0 * q;
      std::fill(x[k].begin(), x[k].end(), R(0));
      gemm_tn((int)r, (int)rq, (int)n, w.data() + seg[k].c0, (int)rtot, zs, (int)ld, x[k].data(), (int)rq);
      // V in pieces summed in double: one sgemm over all r q terms (157,000 for 1700 functions) left K 1e-4 Eh off, and
      // HF stalled in its single-precision iterations (18 instead of 14)
      constexpr std::size_t chunk = 4096;
      for (std::size_t c = 0; c < rq; c += chunk) {
        std::fill(v[k].begin(), v[k].end(), R(0));
        gemm_nt((int)n, (int)r, (int)std::min(chunk, rq - c), zs + c, (int)ld, x[k].data() + c, (int)rq, v[k].data(), (int)r);
        for (std::size_t i = 0; i < v[k].size(); ++i) V[k].a[i] += v[k][i];
      }
    }
  }
  std::vector<Matrix> Kn(nd, Matrix(n, n));
  for (std::size_t k = 0; k < seg.size(); ++k) {
    const std::size_t r = seg[k].c1 - seg[k].c0;
    Matrix M(r, r);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)r, (int)r, (int)n, 1.0, W.data() + seg[k].c0, (int)rtot, V[k].data(), (int)r,
                0.0, M.data(), (int)r);
    for (std::size_t i = 0; i < r; ++i)
      for (std::size_t j = 0; j < i; ++j) M(i, j) = M(j, i) = 0.5 * (M(i, j) + M(j, i));
    int rr = (int)r, info = 0;
    DUSK_LAPACK(dpotrf)("U", &rr, M.data(), &rr, &info);  // column-major U^T U = row-major L L^T
    if (info != 0) return false;
    cblas_dtrsm(CblasRowMajor, CblasRight, CblasLower, CblasTrans, CblasNonUnit, (int)n, (int)r, 1.0, M.data(), (int)r, V[k].data(), (int)r);
    cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans, (int)n, (int)r, seg[k].sign, V[k].data(), (int)r, 1.0, Kn[seg[k].spin].data(), (int)n);
  }
  for (auto& k : Kn)
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < i; ++j) k(i, j) = k(j, i);
  K = std::move(Kn);
  return true;
}

void RIBuilder::load_batch(std::size_t i, double& read_seconds, std::size_t& read_batches) {
  using clock = std::chrono::steady_clock;
  const Batch& b = batches_[i];
  const std::size_t na = fitter_.naux();
  buf_.resize(b.nrow * na);
  if (disk_ && i < offset_.size()) {
    try {
      Timer tm("ri_btensor_read");
      const auto t0 = clock::now();
      disk_->read(offset_[i], buf_.data(), buf_.size());
      read_seconds += seconds_since(t0);
      ++read_batches;
      return;
    } catch (const std::runtime_error& e) {
      drop_disk(e.what());
    }
  }
  const bool first = meter_.wanted() && i == offset_.size();  // computed for the first time: timed and written
  {
    Timer tm("ri_btensor_direct");
    const auto t0 = clock::now();
    b_tensor_pairs(fitter_, basis_, b.pairs, buf_.data(), team(threads_), xroot_, xu_);
    if (first) meter_.add_compute(seconds_since(t0));
  }
  if (!first || !open_disk()) return;
  try {
    Timer tm("ri_btensor_write");
    offset_.push_back(disk_->append(buf_.data(), buf_.size()));
  } catch (const std::runtime_error& e) {
    drop_disk(e.what());
  }
}

bool RIBuilder::open_disk() {
  if (disk_ || !meter_.wanted()) return disk_ != nullptr;
  try {
    std::size_t rows = 0;
    for (const Batch& x : batches_) rows += x.nrow;
    disk_ = std::make_unique<ScratchFile>(scratch_dir_, rows * fitter_.naux() * sizeof(double));
  } catch (const std::runtime_error& e) {
    drop_disk(e.what());
  }
  return disk_ != nullptr;
}

void RIBuilder::drop_disk(const std::string& why) {
  if (!why.empty()) meter_.drop(why);  // empty: the meter dropped itself and said why
  disk_.reset();
  offset_.clear();
}

std::size_t RIBuilder::direct_columns(std::size_t r) const {
  const double z = 8.0 * basis_.nbf() * (ncol_ - q0_);
  return std::clamp<std::size_t>(static_cast<std::size_t>(budget_ / 2 / z), 1, std::max<std::size_t>(r, 1));
}

void RIBuilder::build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  if (K && D.size() > nd_) {  // the private K buffers of exchange() hold nd_ densities per thread (thread_bytes_)
    if (J) J->clear();
    K->clear();
    for (std::size_t i = 0; i < D.size(); i += nd_) {
      const std::vector<Matrix> part(D.begin() + i, D.begin() + std::min(D.size(), i + nd_));
      std::vector<Matrix> j, k;
      build(part, J ? &j : nullptr, &k);
      if (J) J->insert(J->end(), j.begin(), j.end());
      K->insert(K->end(), k.begin(), k.end());
    }
    return;
  }
  const MklThreads guard(threads_);
  if (K) fit_tensor();  // before J: the same J, bit for bit, in every build that has a K
  if (J) coulomb(D, *J);
  if (!K) return;
  Timer tm("ri_k");
  std::optional<Timer> tfac(std::in_place, "ri_k_factor");  // symmetrise, eigh, scaled vectors split by sign
  const std::size_t n = basis_.nbf();
  std::vector<std::vector<double>> cols;  // columns V sqrt|lam| per (density, sign)
  std::vector<Seg> seg;
  std::size_t rtot = 0;
  for (std::size_t s = 0; s < D.size(); ++s) {
    Matrix Ds = D[s];
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) Ds(i, j) = 0.5 * (D[s](i, j) + D[s](j, i));
    std::vector<double> lam;
    const Matrix V = la::eigh(Ds, lam);
    double lmax = 0;
    for (double l : lam) lmax = std::max(lmax, std::abs(l));
    for (int sgn = 0; sgn < 2; ++sgn) {
      const std::size_t c0 = rtot;
      for (std::size_t i = 0; i < n; ++i)
        if (std::abs(lam[i]) > kRankCut * lmax && (lam[i] > 0) == (sgn == 0)) {
          cols.emplace_back(n);
          for (std::size_t m = 0; m < n; ++m) cols.back()[m] = V(m, i) * std::sqrt(std::abs(lam[i]));
          ++rtot;
        }
      if (rtot > c0) seg.push_back({s, c0, rtot, sgn ? -1.0 : 1.0});
    }
  }
  Matrix W(n, rtot);
  for (std::size_t c = 0; c < rtot; ++c)
    for (std::size_t m = 0; m < n; ++m) W(m, c) = cols[c][m];
  tfac.reset();
  exchange(W, seg, D.size(), *K);
}

void RIBuilder::build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  if (sym_) throw std::logic_error("RIBuilder::build_nonsymmetric: not for a builder of the unique auxiliary shells");
  const std::size_t n = basis_.nbf(), na = fitter_.naux(), q0 = fitter_.info().ndropped, nq = na - q0;
  std::vector<bool> anti(D.size(), false);
  bool any = false;
  for (std::size_t s = 0; K && nq > 0 && s < D.size(); ++s) {
    anti[s] = !la::nearly_symmetric(D[s]);
    any = any || anti[s];
  }
  // shortcut: the antisymmetric part of K from the whole fitted tensor B[mu][nu][Q] (fitted_pairs of the identity) and
  // one copy contracted with D, 2 nbf^2 naux doubles; refused above the budget. Upgrade: Q blocks as in exchange(), when
  // non-symmetric RI-K is needed beyond small molecules.
  // Peak: those two copies, B held in core, and fitted_pairs' two blocks of temp_bytes_ (in core) or one batch of B
  // rows, at most budget_ / 4 (direct); z_ is released first. budget_ is 3/4 of memory_mb less the thread buffers.
  const double need = 16.0 * (double)n * (double)n * (double)na + 8.0 * (double)B_.size() + 4.0 * (double)B32_.size() +
                      (in_core() ? 2.0 * (double)temp_bytes_ : budget_ / 4);
  const auto check = [&] {
    if (need > budget_)
      throw std::invalid_argument("RI-K of a non-symmetric density needs " + std::to_string((long long)(need / kMB)) +
                                  " MB (the fitted three-index tensor, twice, next to B), more than 3/4 of "
                                  "Options::memory_mb allows: raise memory_mb, or use JKMethod::Direct or Stored");
  };
  if (any && in_core()) check();  // before the symmetric build, so that a refusal costs nothing
  // J and the K of the symmetric parts (build symmetrises), nd_ densities at a time
  if (J) J->clear();
  if (K) K->clear();
  bool fit = false;  // an antisymmetric part is left for the fitted tensor
  for (std::size_t i = 0; i < D.size(); i += nd_) {
    const std::size_t e = std::min(D.size(), i + nd_);
    const std::vector<Matrix> part(D.begin() + i, D.begin() + e);
    std::vector<Matrix> j, k;
    build(part, J ? &j : nullptr, K ? &k : nullptr);
    if (J) J->insert(J->end(), j.begin(), j.end());
    if (!K) continue;
    for (std::size_t s = i; s < e; ++s) fit = fit || anti[s];
    K->insert(K->end(), k.begin(), k.end());
  }
  if (!fit) return;
  if (!in_core()) check();
  z_ = {};  // scratch of exchange(), refilled by the next build
  Timer tm("ri_k_nonsymmetric");
  const MklThreads guard(threads_);
  Matrix I(n, n);
  for (std::size_t i = 0; i < n; ++i) I(i, i) = 1;
  std::vector<double> b;
  fitted_pairs(I, b);  // b[(mu n + nu) na + Q] = B[mu nu][Q]
  for (std::size_t r = 0; r < n * n; ++r) std::copy_n(b.data() + r * na + q0, nq, b.data() + r * nq);  // drop the dropped Q
  b.resize(n * n * nq);
  std::vector<double> t(n * n * nq);
  Matrix A(n, n), Ka(n, n);
  for (std::size_t s = 0; s < D.size(); ++s) {
    if (!anti[s]) continue;
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j) A(i, j) = 0.5 * (D[s](i, j) - D[s](j, i));
    // t[mu][k][Q] = sum_l A[l][k] B[mu l][Q], then Ka[mu][nu] = sum_{k Q} t[mu][k][Q] B[nu k][Q]
    for (std::size_t m = 0; m < n; ++m)
      cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)n, (int)nq, (int)n, 1.0, A.data(), (int)n,
                  b.data() + m * n * nq, (int)nq, 0.0, t.data() + m * n * nq, (int)nq);
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)n, (int)n, (int)(n * nq), 1.0, t.data(), (int)(n * nq),
                b.data(), (int)(n * nq), 0.0, Ka.data(), (int)n);
    for (std::size_t i = 0; i < n; ++i)  // exactly antisymmetric, as bite's
      for (std::size_t j = 0; j < i; ++j) {
        const double v = 0.5 * (Ka(i, j) - Ka(j, i));
        (*K)[s](i, j) += v, (*K)[s](j, i) -= v;
      }
  }
}

void RIBuilder::build_occ(const std::vector<Matrix>& C, const std::vector<Matrix>& D, std::vector<Matrix>* J,
                          std::vector<Matrix>* K) {
  const MklThreads guard(threads_);
  if (K) fit_tensor();  // before J: the same J, bit for bit, in every build that has a K
  if (J) coulomb(D, *J);
  if (!K) return;
  Timer tm("ri_k");
  const std::size_t n = basis_.nbf();
  std::size_t rtot = 0;
  std::vector<Seg> seg;
  for (std::size_t s = 0; s < C.size(); ++s) {
    if (C[s].cols) seg.push_back({s, rtot, rtot + C[s].cols, 1.0});
    rtot += C[s].cols;
  }
  Matrix W(n, rtot);
  for (const Seg& g : seg)
    for (std::size_t m = 0; m < n; ++m)
      std::copy_n(C[g.spin].data() + m * C[g.spin].cols, g.c1 - g.c0, &W(m, g.c0));
  if (occ_only_ && (low_ ? exchange_occ(W, seg, C.size(), *K, zf_, workf_) : exchange_occ(W, seg, C.size(), *K, z_, work_))) return;
  exchange(W, seg, C.size(), *K);
}

template <class R>
void RIBuilder::exchange_columns(const std::vector<Matrix>& Co, const std::vector<Matrix>& D, const std::vector<Matrix>* Y,
                                 std::vector<Matrix>& V, std::vector<R>* keep, std::vector<R>& z) {
  const std::size_t n = basis_.nbf(), na = fitter_.naux(), q0 = fitter_.info().ndropped;
  std::size_t r = 0;
  for (const Matrix& c : Co) r += c.cols;
  const auto join = [&](const std::vector<Matrix>& c) {
    std::vector<R> w(n * r);
    for (std::size_t s = 0, c0 = 0; s < c.size(); c0 += c[s++].cols)
      for (std::size_t m = 0; m < n; ++m) std::copy_n(c[s].data() + m * c[s].cols, c[s].cols, w.data() + m * r + c0);
    return w;
  };
  Matrix key(n, r);
  const std::vector<R> wo = join(Co), wy = Y ? join(*Y) : std::vector<R>();
  std::copy(wo.begin(), wo.end(), key.a.begin());
  // Q blocks of a fixed size, so that a kept Z is laid out alike in every call; all Q when B comes in batches
  const std::size_t nq = in_core() ? std::clamp<std::size_t>(temp_bytes_ / (sizeof(R) * n * r), 1, na - q0) : na - q0;
  const bool have = keep && !keep->empty() && zv_w_.rows == n && zv_w_.cols == r && zv_w_.a == key.a;
  if (keep && !have) zv_w_ = Matrix(), keep->resize(n * r * (na - q0));
  std::vector<R> zb(keep ? 0 : n * r * nq);
  z.resize(n * r * nq);
  std::vector<std::vector<R>> work;
  double read_seconds = 0;
  std::size_t read_batches = 0;
  const int nt = team(threads_);
  // f(B, rows): the tensor in core, or batch by batch
  const auto each_batch = [&](auto&& f) {
    if (!B_.empty()) return f(B_.data(), batches_[0].rows);
    if (!B32_.empty()) return f(B32_.data(), batches_[0].rows);
    for (std::size_t i = 0; i < batches_.size(); ++i) load_batch(i, read_seconds, read_batches), f(buf_.data(), batches_[i].rows);
  };
  // Zy, and Z of the first call, in one pass
  const auto transform = [&](std::size_t qb, std::size_t q, R* zo, R* zy) {
    bool first = true;
    each_batch([&](const auto* B, const Rows& rows) {
      Timer tm("ri_k_dgemm");
      if (zo) half_transform(B, na, rows, qb, q, wo.data(), r, r, zo, nt, work, first);
      if (zy) half_transform(B, na, rows, qb, q, wy.data(), r, r, zy, nt, work, first);
      first = false;
    });
  };
  V.clear();
  for (const Matrix& c : Co) V.emplace_back(n, c.cols);
  std::vector<R> x, v;
  for (std::size_t qb = q0; qb < na; qb += nq) {
    const std::size_t q = std::min(nq, na - qb), ld = r * q;
    R* zo = keep ? keep->data() + n * r * (qb - q0) : zb.data();
    if (!have || Y) transform(qb, q, have ? nullptr : zo, Y ? z.data() : nullptr);
    Timer tm("ri_k_occ");
    for (std::size_t s = 0, c0 = 0; s < Co.size(); c0 += Co[s++].cols) {
      const std::size_t o = Co[s].cols, oq = o * q;
      if (o == 0) continue;
      if (!Y) {  // z = D Z
        const std::vector<R> d(D[s].a.begin(), D[s].a.end());
        gemm_tn((int)n, (int)oq, (int)n, d.data(), (int)n, zo + c0 * q, (int)ld, z.data() + c0 * q, (int)ld, 0);
        each_batch([&](const auto* B, const Rows& rows) { contract_rows(B, na, rows, z.data(), r, qb, q, c0, c0 + o, V[s], nt); });
        continue;
      }
      // V += A (B^T Co)^T for (A, B) = (Z, Zy) and (Zy, Z), in pieces summed in double as in exchange_occ
      const std::pair<const R*, const R*> ab[2] = {{zo, z.data()}, {z.data(), zo}};
      for (const auto& [A, B] : ab) {
        x.resize(o * oq);
        gemm_tn((int)o, (int)oq, (int)n, wo.data() + c0, (int)r, B + c0 * q, (int)ld, x.data(), (int)oq, 0);
        constexpr std::size_t chunk = 4096;
        for (std::size_t c = 0; c < oq; c += chunk) {
          v.assign(n * o, R(0));
          gemm_nt((int)n, (int)o, (int)std::min(chunk, oq - c), A + c0 * q + c, (int)ld, x.data() + c, (int)oq, v.data(), (int)o);
          for (std::size_t i = 0; i < v.size(); ++i) V[s].a[i] += v[i];
        }
      }
    }
  }
  if (keep && !have) zv_w_ = std::move(key);
}

bool RIBuilder::exchange_occupied(const std::vector<Matrix>& Co, const std::vector<Matrix>& D, const std::vector<Matrix>* Y, bool low,
                                  std::vector<Matrix>& V) {
  if (sym_) return false;
  std::size_t r = 0;
  for (const Matrix& c : Co) r += c.cols;
  const double zb = (low ? 4.0 : 8.0) * (double)basis_.nbf() * (double)r * (double)(fitter_.naux() - fitter_.info().ndropped);
  if (r == 0 || (!in_core() && 2 * zb > 0.75 * budget_)) return false;
  const MklThreads guard(threads_);
  // one block Z, that of the other builds in this precision
  drop_large_blocks();
  if (rik_) rik_->release_buffers();
  if (low) z_ = std::vector<double>();
  else zf_ = std::vector<float>();
  fit_tensor();
  Timer tm("ri_k");
  if (!low) return exchange_columns<double>(Co, D, Y, V, nullptr, z_), true;
  const bool room = !in_core() || 8.0 * (double)B_.size() + 4.0 * (double)B32_.size() + (double)temp_bytes_ + zb <= budget_;
  if (!room) zv_ = std::vector<float>();
  exchange_columns<float>(Co, D, Y, V, room ? &zv_ : nullptr, zf_);
  return true;
}

std::size_t RIBuilder::response_exchange_bytes(std::size_t columns) const {
  if (response_options(columns)) return 0;        // in the place of the buffers of exchange()
  return memory_bytes(columns) - memory_bytes();  // B Co, 0 where it does not fit
}

std::optional<bite::RiExchangeOptions> RIBuilder::response_options(std::size_t r) const {
  if (!kBiteK || !response_bite_ || B_.empty()) return std::nullopt;
  bite::RiExchangeOptions ro;
  ro.nthreads = threads_;
  ro.threshold = 0;
  // its thread buffers are larger than those of exchange(): the half-transformed integrals get what they leave
  const bite::RiExchange probe(basis_, fitter_, batches_[0].pairs, B_.data(), ro);
  const std::size_t have = temp_bytes_ + thread_bytes_, take = (std::size_t)team(threads_) * probe.response_thread_bytes(r) + probe.bytes();
  ro.buffer_bytes = have - std::min(have, take);
  // the least it takes, whatever buffer_bytes says
  if (16.0 * 8.0 * (double)(basis_.nbf() + r) * (double)r > (double)ro.buffer_bytes) return std::nullopt;
  return ro;
}

bool RIBuilder::response_exchange_occ(const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, std::vector<Matrix>& V) {
  const std::size_t n = basis_.nbf(), ns = Co.size();
  if (sym_ || !in_core() || ns == 0) return false;
  if (Y.size() % ns != 0) throw std::invalid_argument("RIBuilder::response_exchange_occ: Y needs one matrix per spin and perturbation");
  for (std::size_t t = 0; t < Y.size(); ++t)
    if (Y[t].rows != n || Y[t].cols != Co[t % ns].cols || Co[t % ns].rows != n)
      throw std::invalid_argument("RIBuilder::response_exchange_occ: Co and Y must both be nbf x nocc per spin");
  std::size_t r = 0;
  for (const Matrix& c : Co) r += c.cols;
  if (r == 0) return false;
  if (const auto ro = response_options(r)) {
    Timer tm("ri_k_response");
    const MklThreads guard(threads_);
    release_response();
    release_scratch();  // the buffers of exchange() and of the screened K go first
    if (rik_) rik_->release_buffers();
    fit_tensor();
    const std::size_t np = Y.size() / ns;
    const auto join = [&](const Matrix* c) {  // the spins side by side
      Matrix w(n, r);
      for (std::size_t s = 0, c0 = 0; s < ns; c0 += c[s++].cols)
        for (std::size_t m = 0; m < n; ++m) std::copy_n(c[s].data() + m * c[s].cols, c[s].cols, w.data() + m * r + c0);
      return w;
    };
    std::vector<Matrix> joined;
    if (ns > 1)
      for (std::size_t p = 0; p <= np; ++p) joined.push_back(join(p == 0 ? Co.data() : &Y[(p - 1) * ns]));
    std::vector<std::size_t> ncol;
    for (const Matrix& c : Co) ncol.push_back(c.cols);
    std::vector<const double*> y;
    for (std::size_t p = 0; p < np; ++p) y.push_back(ns > 1 ? joined[p + 1].data() : Y[p].data());
    V.clear();
    std::vector<double*> v;
    for (std::size_t t = 0; t < Y.size(); ++t) V.emplace_back(n, ncol[t % ns]);
    for (Matrix& m : V) v.push_back(m.data());
    bite::RiExchange rik(basis_, fitter_, batches_[0].pairs, B_.data(), *ro);
    rik.exchange_response(ns, ncol.data(), ns > 1 ? joined[0].data() : Co[0].data(), np, y.data(), v.data());
    return true;
  }
  // the limit of build_response()
  const double held = 8.0 * (double)B_.size() + 4.0 * (double)B32_.size() + (double)temp_bytes_;
  if (held + 8.0 * (double)n * (double)r * (double)(ncol_ - q0_) > budget_) return false;
  Timer tm("ri_k_response");
  const MklThreads guard(threads_);
  release_response();  // B Co of other products: its place is taken here
  drop_large_blocks();
  if (rik_) rik_->release_buffers();  // of the screened K of the last Fock build
  zf_ = std::vector<float>();
  fit_tensor();
  std::vector<double> zo;
  std::vector<Matrix> v;
  V.clear();
  for (std::size_t p = 0; p < Y.size(); p += ns) {
    const std::vector<Matrix> y(Y.begin() + p, Y.begin() + p + ns);
    exchange_columns<double>(Co, {}, &y, v, &zo, z_);
    for (Matrix& m : v) V.push_back(std::move(m));
  }
  release_response();  // the orbitals exchange_columns() noted for zo
  return true;
}

void RIBuilder::build_response(const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, const std::vector<Matrix>& dD,
                               std::vector<Matrix>* J, std::vector<Matrix>* K) {
  const std::size_t n = basis_.nbf(), nq = ncol_ - q0_;
  std::size_t r = 0;
  for (const Matrix& c : Co) r += c.cols;
  const double held = 8.0 * (double)B_.size() + 4.0 * (double)B32_.size() + (double)temp_bytes_;
  // shortcut: the factored K needs B in core and B Co (nbf nocc naux doubles) next to it in the budget; otherwise the
  // eigen-decomposition of dD (the same rank 2 nocc, twice the half-transform). Upgrade: Zo per batch for direct RI.
  if (!K || !in_core() || r == 0 || dD.size() > nd_ || Co.size() != dD.size() || Y.size() != dD.size() ||
      held + (low_ ? 4.0 : 8.0) * (double)n * (double)r * (double)nq > budget_) {
    release_response();
    return build(dD, J, K);
  }
  const MklThreads guard(threads_);
  drop_large_blocks();
  if (rik_) rik_->release_buffers();
  zf_ = std::vector<float>();
  fit_tensor();
  if (J) coulomb(dD, *J);
  Timer tm("ri_k");
  std::vector<Seg> seg;
  Matrix Wo(n, r), Wy(n, r);
  std::size_t c0 = 0;
  for (std::size_t s = 0; s < Co.size(); ++s) {
    const std::size_t no = Co[s].cols;
    if (Y[s].rows != n || Y[s].cols != no || Co[s].rows != n)
      throw std::invalid_argument("RIBuilder::build_response: Co and Y must both be nbf x nocc per spin");
    if (no) seg.push_back({s, c0, c0 + no, 1.0});
    for (std::size_t m = 0; m < n; ++m) {
      std::copy_n(Co[s].data() + m * no, no, &Wo(m, c0));
      std::copy_n(Y[s].data() + m * no, no, &Wy(m, c0));
    }
    c0 += no;
  }
  exchange(Wy, seg, dD.size(), *K, &Wo);
}

}  // namespace dusk
