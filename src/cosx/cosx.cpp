#include "cosx/cosx.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <cstdio>
#include <stdexcept>
#include <string>

#include <omp.h>

#include <bite/grid.hpp>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/omp_exceptions.hpp"
#include "core/symmetry.hpp"
#include "core/timer.hpp"
#include "dft/grid.hpp"

namespace dusk {
namespace {

bite::ExecOptions cosx_exec(const Options& opt, double omega) {
  bite::ExecOptions e;
  e.nthreads = opt.threads;
  e.screening.threshold = opt.integral_threshold;
  e.omega = omega;
  return e;
}

// the plan's pair data within a quarter of memory_mb (bite rebuilds the pairs beyond it per call, same results)
std::size_t plan_budget(const Options& opt) { return static_cast<std::size_t>(0.25 * opt.memory_mb * 1048576.0); }

// points per batch: F and G (npts x nbf each) within an eighth of memory_mb, 128 .. 32768, whole windows (the threads
// wait for each other after every batch: 8192 points are 4 windows for each of 16 threads)
std::size_t batch_points(const Options& opt, std::size_t nbf) {
  const double per_point = 2.0 * 8.0 * (double)std::max<std::size_t>(nbf, 1);
  const double n = 0.125 * opt.memory_mb * 1048576.0 / per_point;
  return static_cast<std::size_t>(std::clamp(n, 128.0, 32768.0)) / 128 * 128;
}

// The functions that can reach np points with the radii of bite::ao_shell_radii, and their values there in X (np rows)
std::vector<std::size_t> near_functions(const bite::Basis& basis, const std::vector<double>& radii, const double* xyz, std::size_t np, double* X) {
  const std::vector<std::size_t> shells = bite::ao_shells_in_block(basis, radii, {xyz, 3 * np});
  bite::ao_values(basis, shells, np, xyz, 0, X);
  std::vector<std::size_t> f;
  for (std::size_t s : shells)
    for (int k = 0; k < (int)basis.shell(s).nfunc; ++k) f.push_back(basis.offset(s) + k);
  return f;
}

// A window of 128 consecutive points with the functions that reach it: |chi| > kAoZero at one of its points at least.
// Grid points come in compact blocks, so most functions vanish there (476 atoms def2-SVP: 7 % are left).
struct AoWindow {
  std::size_t np = 0;            // points
  std::vector<std::size_t> col;  // the functions, ascending
  std::vector<double> x;         // np x col.size(), row-major
  std::vector<float> xf;         // x for the products in single precision (else empty), each point divided by its largest |x|,
  std::vector<double> s;         // whose square s goes to the weights: bite then screens with the bound of K's elements
  const float* data(float) const { return xf.data(); }
  const double* data(double) const { return x.data(); }
};
inline void gemm(CBLAS_TRANSPOSE ta, std::size_t m, std::size_t n, std::size_t k, const double* a, std::size_t lda, const double* b,
                 std::size_t ldb, double* c, std::size_t ldc) {
  cblas_dgemm(CblasRowMajor, ta, CblasNoTrans, (int)m, (int)n, (int)k, 1.0, a, (int)lda, b, (int)ldb, 0.0, c, (int)ldc);
}
inline void gemm(CBLAS_TRANSPOSE ta, std::size_t m, std::size_t n, std::size_t k, const float* a, std::size_t lda, const float* b,
                 std::size_t ldb, float* c, std::size_t ldc) {
  cblas_sgemm(CblasRowMajor, ta, CblasNoTrans, (int)m, (int)n, (int)k, 1.0f, a, (int)lda, b, (int)ldb, 0.0f, c, (int)ldc);
}
constexpr std::size_t kWindow = 128;
constexpr double kAoZero = 1e-9;

void ao_windows(const bite::Basis& basis, const double* xyz, std::size_t np, std::vector<AoWindow>& win, int threads,
                bool single = false) {
  win.resize((np + kWindow - 1) / kWindow);
  const std::vector<double> radii = bite::ao_shell_radii(basis, kAoZero);
  OmpExceptions ex;
#pragma omp parallel num_threads(threads)
  {
    std::vector<double> buf(kWindow * basis.nbf()), mx;
    std::vector<std::size_t> in;
#pragma omp for schedule(dynamic)
    for (std::ptrdiff_t c = 0; c < (std::ptrdiff_t)win.size(); ++c)
      ex.run([&] {
        AoWindow& w = win[c];
        w.np = std::min(kWindow, np - (std::size_t)c * kWindow);
        const std::vector<std::size_t> f = near_functions(basis, radii, xyz + 3 * (std::size_t)c * kWindow, w.np, buf.data());
        const std::size_t n = f.size();
        mx.assign(n, 0.0), in.clear(), w.col.clear();
        for (std::size_t g = 0; g < w.np; ++g)
          for (std::size_t u = 0; u < n; ++u) mx[u] = std::max(mx[u], std::abs(buf[g * n + u]));
        for (std::size_t u = 0; u < n; ++u)
          if (mx[u] > kAoZero) in.push_back(u), w.col.push_back(f[u]);
        const std::size_t m = w.col.size();
        w.x.resize(w.np * m);
        for (std::size_t g = 0; g < w.np; ++g)
          for (std::size_t k = 0; k < m; ++k) w.x[g * m + k] = buf[g * n + in[k]];
        w.s.assign(w.np, 1.0), w.xf.clear();
        for (std::size_t g = 0; single && m && g < w.np; ++g) {
          const double* x = &w.x[g * m];
          double top = 1e-30;
          for (std::size_t k = 0; k < m; ++k) top = std::max(top, std::abs(x[k]));
          w.s[g] = top * top;
          for (std::size_t k = 0; k < m; ++k) w.xf.push_back((float)(x[k] / top));
        }
      });
  }
  ex.rethrow();
}

// AO values and their gradients (with respect to the point) of points [p0, p0 + np) into X: [component][point][bf],
// components chi, d/dx, d/dy, d/dz (bite's layout for the whole batch), threads over chunks of 64 points
void ao_rows_d1(const bite::Basis& basis, const double* xyz, std::size_t np, double* X, int threads) {
  constexpr std::size_t kChunk = 64;
  const std::size_t n = basis.nbf(), nc = (np + kChunk - 1) / kChunk;
  OmpExceptions ex;
#pragma omp parallel num_threads(threads)
  {
    std::vector<double> buf(4 * kChunk * n);
#pragma omp for schedule(dynamic)
    for (std::ptrdiff_t c = 0; c < (std::ptrdiff_t)nc; ++c)
      ex.run([&] {
        const std::size_t a = (std::size_t)c * kChunk, m = std::min(kChunk, np - a);
        bite::ao_values(basis, m, xyz + 3 * a, 1, buf.data());
        for (int k = 0; k < 4; ++k) std::copy_n(buf.data() + k * m * n, m * n, X + k * np * n + a * n);
      });
  }
  ex.rethrow();
}

// F = W X Dl, rows of X in chunks of 64 (w null: W = 1): sequential dgemms in our own parallel region, as the XC code
// does. A threaded BLAS call between the OpenMP regions of ao_windows and bite made the COSX tests 10x slower with
// OpenBLAS + libgomp (config B) in a 16-cpu job (threads contending); fixed block sizes also make the result
// independent of the thread count.
void weighted_rows(const double* X, const double* Dl, const double* w, std::size_t nb, std::size_t n, double* F,
                   int threads) {
  constexpr std::size_t kChunk = 64;
  const std::ptrdiff_t nc = (std::ptrdiff_t)((nb + kChunk - 1) / kChunk);
  blas::ThreadScope serial_blas(1);  // BLAS sequential in our region (OpenBLAS: one global count)
#pragma omp parallel num_threads(threads)
  {
    const int saved = blas::set_num_threads_local(1);
#pragma omp for schedule(static)
    for (std::ptrdiff_t c = 0; c < nc; ++c) {
      const std::size_t a = (std::size_t)c * kChunk, m = std::min(kChunk, nb - a);
      cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)m, (int)n, (int)n, 1.0, X + a * n, (int)n, Dl, (int)n,
                  0.0, F + a * n, (int)n);
      if (w)
        for (std::size_t g = a; g < a + m; ++g)
          for (std::size_t k = 0; k < n; ++k) F[g * n + k] *= w[g];
    }
    blas::set_num_threads_local(saved);
  }
}

// F = W X Dl with X in windows, the products in the precision of Dl
template <class R>
void weighted_rows(const std::vector<AoWindow>& win, const R* Dl, const double* w, std::size_t n, double* F, int threads) {
  blas::ThreadScope serial_blas(1);
#pragma omp parallel num_threads(threads)
  {
    const int saved = blas::set_num_threads_local(1);
    std::vector<R> d, f(kWindow * n);
#pragma omp for schedule(dynamic)
    for (std::ptrdiff_t c = 0; c < (std::ptrdiff_t)win.size(); ++c) {
      const AoWindow& a = win[c];
      const std::size_t m = a.col.size(), g0 = (std::size_t)c * kWindow;
      std::fill(f.begin(), f.end(), R(0));
      d.resize(m * n);
      for (std::size_t k = 0; k < m; ++k) std::copy_n(Dl + a.col[k] * n, n, d.data() + k * n);
      if (m) gemm(CblasNoTrans, a.np, n, m, a.data(R()), m, d.data(), n, f.data(), n);
      for (std::size_t g = 0; g < a.np; ++g)
        for (std::size_t k = 0; k < n; ++k) F[(g0 + g) * n + k] = w[g0 + g] * a.s[g] * f[g * n + k];
    }
    blas::set_num_threads_local(saved);
  }
}

// K~ += X^T G: blocks of columns of K~ over the threads, the windows in order within each (no K~ per thread, and the
// sum does not depend on the thread count). A window's part of G is zero where screening left no pair. R: the precision
// of the products, their sum is double
template <class R>
void add_xt_g(const std::vector<AoWindow>& win, const double* G, std::size_t n, double* Kt, int threads) {
  const std::size_t cols = n < 2048 ? 32 : 64;
  blas::ThreadScope serial_blas(1);
#pragma omp parallel num_threads(threads)
  {
    const int saved = blas::set_num_threads_local(1);
    std::vector<R> t, gc(kWindow * cols);
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t b = 0; b < (std::ptrdiff_t)((n + cols - 1) / cols); ++b) {
      const std::size_t c0 = (std::size_t)b * cols, nc = std::min(cols, n - c0);
      t.resize(n * nc);
      for (std::size_t c = 0; c < win.size(); ++c) {
        const AoWindow& a = win[c];
        const std::size_t m = a.col.size();
        const double* gw = G + c * kWindow * n + c0;
        double mx = 0;
        for (std::size_t g = 0; g < a.np; ++g)
          for (std::size_t v = 0; v < nc; ++v) gc[g * nc + v] = (R)gw[g * n + v], mx = std::max(mx, std::abs(gw[g * n + v]));
        if (!m || mx == 0) continue;
        gemm(CblasTrans, m, nc, a.np, a.data(R()), m, gc.data(), nc, t.data(), nc);
        for (std::size_t k = 0; k < m; ++k) {
          double* r = Kt + a.col[k] * n + c0;
          for (std::size_t v = 0; v < nc; ++v) r[v] += t[k * nc + v];
        }
      }
    }
    blas::set_num_threads_local(saved);
  }
}

// S_n += X^T W X, blocks of 64 columns as in add_xt_g
void add_xt_w_x(const std::vector<AoWindow>& win, const double* w, std::size_t n, double* Sn, int threads) {
  constexpr std::size_t kCols = 64;
  blas::ThreadScope serial_blas(1);
#pragma omp parallel num_threads(threads)
  {
    const int saved = blas::set_num_threads_local(1);
    std::vector<double> wx, t;
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t b = 0; b < (std::ptrdiff_t)((n + kCols - 1) / kCols); ++b) {
      const std::size_t c0 = (std::size_t)b * kCols;
      for (std::size_t c = 0; c < win.size(); ++c) {
        const AoWindow& a = win[c];
        const std::size_t m = a.col.size();
        const std::size_t k0 = std::lower_bound(a.col.begin(), a.col.end(), c0) - a.col.begin();
        const std::size_t nk = std::lower_bound(a.col.begin(), a.col.end(), c0 + kCols) - a.col.begin() - k0;
        if (!nk) continue;
        wx.resize(a.np * nk), t.resize(m * nk);
        for (std::size_t g = 0; g < a.np; ++g)
          for (std::size_t k = 0; k < nk; ++k) wx[g * nk + k] = w[c * kWindow + g] * a.x[g * m + k0 + k];
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)m, (int)nk, (int)a.np, 1.0, a.x.data(), (int)m, wx.data(),
                    (int)nk, 0.0, t.data(), (int)nk);
        for (std::size_t i = 0; i < m; ++i)
          for (std::size_t k = 0; k < nk; ++k) Sn[a.col[i] * n + a.col[k0 + k]] += t[i * nk + k];
      }
    }
    blas::set_num_threads_local(saved);
  }
}

}  // namespace

CosxBuilder::CosxBuilder(const bite::Basis& basis, std::vector<double> points, std::vector<double> weights,
                         const Options& opt, double omega, std::shared_ptr<JKBuilder> j,
                         std::shared_ptr<const bite::PointPotentialPlan> plan, const BasisSymmetry* sym, const KOperator& op)
    : basis_(basis),
      xyz_(std::move(points)),
      w_(std::move(weights)),
      exec_(cosx_exec(opt, omega)),
      threads_(opt.threads > 0 ? opt.threads : omp_get_max_threads()),
      batch_(batch_points(opt, basis.nbf())),
      fit_(opt.cosx_overlap_fit),
      plan_(plan ? std::move(plan)
                 : std::make_shared<const bite::PointPotentialPlan>(basis, false, cosx_exec(opt, 0.0), plan_budget(opt))),
      j_(std::move(j)),
      plan_budget_(plan_budget(opt)) {
  if (op.sr != 0) exec_.omega = -std::abs(op.omega), exec_.full_part = op.full, exec_.omega_part = op.sr;
  if (xyz_.size() != 3 * w_.size()) throw std::invalid_argument("CosxBuilder: 3 coordinates per weight expected");
  if (!fit_) return;
  Timer tm("cosx_overlap_fit");
  blas::ThreadScope bt(opt.threads);
  // S_n = X^T W X over the grid; P = S_n^-1 S
  const std::size_t n = basis_.nbf(), np = w_.size();
  Matrix Sn(n, n);
  std::vector<AoWindow> win;
  for (std::size_t p0 = 0; p0 < np; p0 += batch_) {
    ao_windows(basis_, &xyz_[3 * p0], std::min(batch_, np - p0), win, threads_);
    add_xt_w_x(win, &w_[p0], n, Sn.data(), threads_);
  }
  // the sum over the unique atoms' points is a skeleton: averaged it is the overlap on the images of all points
  if (sym) Sn = sym->average(Sn, threads_);
  bite::ExecOptions e = cosx_exec(opt, 0.0);
  P_ = Matrix(n, n);
  P_.a = bite::overlap(basis_, e);
  const Matrix S = P_;
  if (blas::gesv((int)n, Sn.data(), P_.data()) != 0)
    throw std::runtime_error("COSX overlap fit: the overlap on the grid is singular (raise cosx_grid_level or set "
                             "cosx_overlap_fit = false)");
  // conditioning: P = S_n^-1 S amplifies a density component by up to 1 / lambda_min, lambda the eigenvalues of
  // Y^T S_n Y with Y^T S Y = 1 (all 1 for an exact quadrature of the overlap). Measured lambda_min: 0.99 (water,
  // alanine def2-SVP, level 1), 0.98 (water aug-cc-pVTZ, level 1), 0.89 (its coarse grid); a grid with fewer points
  // than functions gives ~0 (and an LU that need not meet a zero pivot)
  constexpr double kFitMinEigen = 1e-2;
  std::vector<double> lam;
  const Matrix Y = la::orthogonalizer(S, 1e-10);
  la::eigh(la::gemm(la::gemm(Y, true, Sn, false), false, Y, false), lam);
  fit_eig_[0] = lam.front(), fit_eig_[1] = lam.back();
  if (!(fit_eig_[0] >= kFitMinEigen))
    throw std::runtime_error("COSX overlap fit: the overlap on the grid is ill-conditioned (smallest eigenvalue " +
                             std::to_string(fit_eig_[0]) + " relative to S; raise cosx_grid_level or set "
                             "cosx_overlap_fit = false)");
}

CosxBuilder::~CosxBuilder() = default;

Matrix CosxBuilder::left(const Matrix& D, bool transposed) const {
  if (fit_ && !response_) return la::gemm(P_, false, D, transposed);
  if (!transposed) return D;
  Matrix t(D.cols, D.rows);
  for (std::size_t i = 0; i < D.rows; ++i)
    for (std::size_t j = 0; j < D.cols; ++j) t(j, i) = D(i, j);
  return t;
}

void CosxBuilder::ktilde(const std::vector<Matrix>& Dl, std::vector<Matrix>& Kt) const {
  const std::size_t n = basis_.nbf(), np = w_.size(), nd = Dl.size();
  Kt.assign(nd, Matrix(n, n));
  if (n == 0) return;
  blas::ThreadScope bt(exec_.nthreads);
  std::vector<AoWindow> win;
  // not cleared: a gigabyte for 200 atoms, faulted in by the threads that fill it
  const auto F = std::make_unique_for_overwrite<double[]>(batch_ * n), G = std::make_unique_for_overwrite<double[]>(batch_ * n);
  std::vector<std::vector<float>> Df;
  if (single_)
    for (const Matrix& d : Dl) Df.emplace_back(d.a.begin(), d.a.end());
  for (std::size_t p0 = 0; p0 < np; p0 += batch_) {
    const std::size_t nb = std::min(batch_, np - p0);
    const double* pts = &xyz_[3 * p0];
    {
      Timer tm("cosx_ao");
      ao_windows(basis_, pts, nb, win, threads_, single_);
    }
    for (std::size_t s = 0; s < nd; ++s) {
      {
        Timer tm("cosx_dgemm");
        // F = W X (P D)
        if (single_) weighted_rows(win, Df[s].data(), &w_[p0], n, F.get(), threads_);
        else weighted_rows(win, Dl[s].data(), &w_[p0], n, F.get(), threads_);
      }
      {
        Timer tm("cosx_potential");
        // G[g][v] = sum_t A_g[v][t] F[g][t]
        bite::ExecOptions ex = exec_;
        if (store_bytes_) {
          const std::size_t k = p0 / batch_;
          if (store_.size() <= k) store_.resize(k + 1);
          if (!store_[k]) store_[k] = std::make_unique<bite::PointPotentialStore>((std::size_t)((double)store_bytes_ * nb / np));
          // the first build has the guess density: it only sets the scale, the second one stores
          if (builds_ > 0) store_[k]->begin();
          ex.pp_store = store_[k].get();
        }
        bite::contract_point_potential(*plan_, nb, pts, F.get(), G.get(), ex);
      }
      Timer tm("cosx_dgemm");
      // K~ += X^T G
      if (single_) add_xt_g<float>(win, G.get(), n, Kt[s].data(), threads_);
      else add_xt_g<double>(win, G.get(), n, Kt[s].data(), threads_);
    }
  }
  ++builds_;
}

void CosxBuilder::j_build(const std::vector<Matrix>& D, std::vector<Matrix>* J, bool nonsymmetric) {
  if (!J) return;
  if (!j_) throw std::logic_error("CosxBuilder: J requested from a builder without a J builder");
  if (!nonsymmetric) {
    j_->build(D, J, nullptr);
    return;
  }
  // J depends on the symmetric part only
  std::vector<Matrix> Ds(D);
  for (Matrix& d : Ds)
    for (std::size_t i = 0; i < d.rows; ++i)
      for (std::size_t j = 0; j < i; ++j) d(i, j) = d(j, i) = 0.5 * (d(i, j) + d(j, i));
  j_->build(Ds, J, nullptr);
}

void CosxBuilder::build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  j_build(D, J, false);
  if (!K) return;
  if (coarse_on_ && !response_) return coarse_->build(D, nullptr, K);
  Timer tm("cosx_k");
  const std::size_t n = basis_.nbf();
  std::vector<Matrix> Dl, Kt;
  for (const Matrix& d : D) Dl.push_back(left(d, false));
  ktilde(Dl, Kt);
  K->assign(D.size(), Matrix(n, n));
  for (std::size_t s = 0; s < D.size(); ++s) la::axpy((*K)[s], 0.5, Kt[s]), la::add_transposed((*K)[s], 0.5, Kt[s]);
}

void CosxBuilder::build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
  j_build(D, J, true);
  if (!K) return;
  Timer tm("cosx_k");
  const std::size_t n = basis_.nbf();
  std::vector<Matrix> Dl, Kt;
  for (const Matrix& d : D) {
    Dl.push_back(left(d, false));
    Dl.push_back(left(d, true));
  }
  ktilde(Dl, Kt);
  K->assign(D.size(), Matrix(n, n));
  for (std::size_t s = 0; s < D.size(); ++s) la::axpy((*K)[s], 0.5, Kt[2 * s]), la::add_transposed((*K)[s], 0.5, Kt[2 * s + 1]);
}

namespace {

// Speed settings of make_cosx in units of Options::integral_threshold, measured on sucrose def2-SVP HF, level 1, RI-J
// (docs/cosx.md "Cost"). kPrune: points with |w| max_u chi_u^2 below it are dropped (8 % of the points, energy
// 6e-10 Eh). kKScreen: the |A| |F| screening of bite's contraction for K (energy 9e-9 Eh, 11 % less time; the COSX
// error against exact K is 1.2e-4 Eh). kCoarseScreen: the same on the coarse grid of the schedule (the final grid
// reconverges; with 3000 HF/def2-TZVP stalls there: 100 atoms 17 instead of 8 iterations, ISOL24 i12e 14 instead of 8;
// 1000 9 and 10, and no faster than 300). kCoarseRadial:
// the coarse grid below level 2 has level 1's angular rules and pruning with that many radial points per atom
// (level 1: 30 for H-He, 40 for Li-Ne)
constexpr double kPrune = 100, kKScreen = 10, kCoarseScreen = 300;
constexpr int kCoarseRadial = 20;
// kPrune and kKScreen are divided by the grid's size relative to level 1: their energy error is a sum over the points
// (dropped points, screened point-pair terms), so it grows with the grid. With level 1's values on all levels, water
// def2-SVP HF at level 5 (637k points, level 1 6.5k) was 3.9e-9 Eh off (exact-K error of the grid 1.0e-10, test
// slow-cosx); scaled by dft::kLevelPoints, -9.9e-11

// Drops the points whose terms in K~ are all small: |w_g| max_u chi_u(r_g)^2 < eps (a term of K~_uv is
// X_gu sum_t A_g[v][t] w_g (X P D)_gt) from xyz, w and atom of the grid (its blocks are left stale). Returns the indices
// of the kept points in the grid as it came.
// mult (empty, or per atom): the factor in the weights, taken out so that a symmetry's points are kept as without it.
std::vector<std::size_t> prune_points(const bite::Basis& basis, dft::Grid& grid, double eps, const Options& opt,
                                      const std::vector<double>& mult) {
  std::vector<double>&xyz = grid.xyz, &w = grid.w;
  const std::size_t n = basis.nbf(), np = w.size();
  std::vector<std::size_t> kept(np);
  for (std::size_t g = 0; g < np; ++g) kept[g] = g;
  if (eps <= 0 || n == 0) return kept;
  const int threads = opt.threads > 0 ? opt.threads : omp_get_max_threads();
  std::vector<char> keep(np);
  const std::vector<double> radii = bite::ao_shell_radii(basis, kAoZero);
  OmpExceptions ex;
#pragma omp parallel num_threads(threads)
  {
    std::vector<double> X(kWindow * n);
#pragma omp for schedule(dynamic)
    for (std::ptrdiff_t p0 = 0; p0 < (std::ptrdiff_t)np; p0 += kWindow)
      ex.run([&] {
        const std::size_t nb = std::min(kWindow, np - p0), nf = near_functions(basis, radii, &xyz[3 * p0], nb, X.data()).size();
        for (std::size_t g = 0; g < nb; ++g) {
          double m = 0;
          for (std::size_t u = 0; u < nf; ++u) m = std::max(m, std::abs(X[g * nf + u]));
          keep[p0 + g] = std::abs(w[p0 + g]) * m * m >= eps * (mult.empty() ? 1.0 : mult[grid.atom[p0 + g]]);
        }
      });
  }
  ex.rethrow();
  const bool atoms = grid.atom.size() == np;
  std::size_t k = 0;
  for (std::size_t g = 0; g < np; ++g)
    if (keep[g]) {
      for (int x = 0; x < 3; ++x) xyz[3 * k + x] = xyz[3 * g + x];
      if (atoms) grid.atom[k] = grid.atom[g];
      kept[k] = g;
      w[k++] = w[g];
    }
  xyz.resize(3 * k), w.resize(k), kept.resize(k);
  if (atoms) grid.atom.resize(k);
  return kept;
}

// Orders the points so that every window of 128, and in it every group of 8 (bite keeps or drops the points of a pair by
// such groups), is compact: split at the median of the longest axis of the bounding box, at a multiple of the window
// (below it, of the group). The leaves of make_grid (up to 256 points,
// unordered inside, and shifted by prune_points) do not match the windows.
void order_points(dft::Grid& g, std::vector<std::size_t>& kept) {
  constexpr std::size_t kGroup = 8;
  const std::size_t np = g.w.size();
  std::vector<std::size_t> idx(np);
  for (std::size_t i = 0; i < np; ++i) idx[i] = i;
  std::vector<std::pair<std::size_t, std::size_t>> todo{{0, np}};
  while (!todo.empty()) {
    const auto [lo, hi] = todo.back();
    todo.pop_back();
    if (hi - lo <= kGroup) continue;
    double mn[3] = {1e300, 1e300, 1e300}, mx[3] = {-1e300, -1e300, -1e300};
    for (std::size_t i = lo; i < hi; ++i)
      for (int c = 0; c < 3; ++c) mn[c] = std::min(mn[c], g.xyz[3 * idx[i] + c]), mx[c] = std::max(mx[c], g.xyz[3 * idx[i] + c]);
    int ax = 0;
    for (int c = 1; c < 3; ++c)
      if (mx[c] - mn[c] > mx[ax] - mn[ax]) ax = c;
    const std::size_t unit = hi - lo > kWindow ? kWindow : kGroup, mid = lo + ((hi - lo + unit - 1) / unit + 1) / 2 * unit;
    std::nth_element(idx.begin() + lo, idx.begin() + mid, idx.begin() + hi, [&](std::size_t a, std::size_t b) {
      const double x = g.xyz[3 * a + ax], y = g.xyz[3 * b + ax];
      return x < y || (x == y && a < b);
    });
    todo.push_back({lo, mid}), todo.push_back({mid, hi});
  }
  std::vector<double> xyz(3 * np), w(np);
  std::vector<std::size_t> k(np);
  std::vector<int> atom(g.atom.size());
  for (std::size_t i = 0; i < np; ++i) {
    std::copy_n(&g.xyz[3 * idx[i]], 3, &xyz[3 * i]);
    w[i] = g.w[idx[i]], k[i] = kept[idx[i]];
    if (!atom.empty()) atom[i] = g.atom[idx[i]];
  }
  g.xyz = std::move(xyz), g.w = std::move(w), g.atom = std::move(atom), kept = std::move(k);
}

}  // namespace

std::unique_ptr<JKBuilder> make_cosx(const Molecule& mol, const bite::Basis& basis, const bite::Basis* aux,
                                     const Options& opt, double omega, const SymmetryGroup* group,
                                     const BasisSymmetry* sym, std::shared_ptr<JKBuilder> shared_j,
                                     std::shared_ptr<const bite::PointPotentialPlan> plan, const KOperator& op) {
  const std::vector<double> mult = group ? group->atom_weights() : std::vector<double>{};
  const int level = opt.cosx_grid_level;
  const GridPruning prune = opt.grid_pruning == GridPruning::Light ? GridPruning::Light : GridPruning::On;
  if (level < 1 || level > 5) throw std::invalid_argument("cosx_grid_level must be 1..5, got " + std::to_string(level));
  std::size_t dropped = 0, full = 0;
  std::vector<std::size_t> kept;
  auto grid = [&](int lev, int radial) {
    Timer tm("cosx_grid");
    dft::Grid g = dft::make_grid(mol, lev, opt.threads, radial, prune, mult);
    full = g.size();
    kept = prune_points(basis, g, kPrune * opt.integral_threshold / dft::kLevelPoints[std::max(1, lev) - 1], opt, mult);
    dropped += full - kept.size();
    order_points(g, kept);
    return g;
  };
  dft::Grid g = grid(level, 0);
  const std::size_t gfull = full;
  std::vector<std::size_t> gkept = std::move(kept);
  const std::size_t npts = g.size();
  Options fo = opt;  // options of the builders: the overlap fit is dropped when the final grid cannot carry it
  auto build = [&]() {
    std::shared_ptr<JKBuilder> j = shared_j;
    if (omega == 0 && !j) {  // RI-J with an auxiliary basis, else the exact J that Auto picks without one
      Options o = opt;
      o.jk = aux ? JKMethod::RI : JKMethod::Auto;
      j = make_jk(basis, aux, o, 0.0);
    }
    return std::make_unique<CosxBuilder>(basis, g.xyz, g.w, fo, omega, std::move(j), plan, sym, op);
  };
  std::unique_ptr<CosxBuilder> cx;
  try {
    cx = build();
  } catch (const std::runtime_error& e) {
    if (!fo.cosx_overlap_fit) throw;
    // an ill-conditioned or singular grid overlap (very diffuse functions on a coarse grid): K without the fit
    std::printf("     COSX warning: %s; continuing without the overlap fit (cosx_overlap_fit = false)\n", e.what());
    fo.cosx_overlap_fit = false;
    cx = build();
  }
  cx->set_k_threshold(kKScreen * opt.integral_threshold / dft::kLevelPoints[level - 1]);
  // the final grid: pairs below 1e6 times the screening threshold in single precision (100 atoms def2-TZVP: max |dK| 3e-10
  // against 4.5e-8 of the screening)
  cx->set_single_below(1e6 * kKScreen * opt.integral_threshold / dft::kLevelPoints[level - 1]);
  cx->set_grid_origin(level, 0, gfull, std::move(gkept), std::move(g.atom), mult, prune);
  std::size_t ncoarse = 0;
  // the coarse grid of the schedule: one level down, below level 1 level 1 with fewer radial points
  if (opt.cosx_grid_schedule && omega == 0) {
    dft::Grid c = prune == GridPruning::Light ? grid(level - 1, 0) : grid(std::max(1, level - 1), level == 1 ? kCoarseRadial : 0);
    ncoarse = c.w.size();
    try {
      auto cc = std::make_unique<CosxBuilder>(basis, std::move(c.xyz), std::move(c.w), fo, omega, nullptr,
          cx->plan(), sym, op);
      cc->set_k_threshold(kCoarseScreen * opt.integral_threshold);
      cx->set_coarse(std::move(cc));
    } catch (const std::runtime_error& e) {  // the fit of the coarse grid failed: no schedule
      if (opt.verbosity >= 1) std::printf("     COSX: no coarse grid (%s)\n", e.what());
      ncoarse = 0;
    }
  }
  if (opt.verbosity >= 2)
    std::printf("     COSX exchange%s%s: %zu grid points (level %d), coarse grid %zu points, "
                "%zu dropped, overlap fit %s (grid overlap eigenvalues %.3f .. %.3f, coarse %.3f .. %.3f), "
                "J %s; plan %zu MB, %zu of %zu pairs kept\n",
                omega != 0 || op.sr != 0 ? " (range-separated)" : "", group ? " on the unique atoms of the symmetry" : "",
                npts, level, ncoarse, dropped, cx->fitted() ? "on" : "off",
                cx->fit_eigen()[0], cx->fit_eigen()[1], cx->coarse() ? cx->coarse()->fit_eigen()[0] : 0.0,
                cx->coarse() ? cx->coarse()->fit_eigen()[1] : 0.0,
                omega != 0 ? "not built" : aux ? "RI" : "four-index", cx->plan_bytes() >> 20, cx->plan_cached_pairs(),
                cx->plan_pairs());
  return cx;
}

}  // namespace dusk

namespace dusk {

void CosxBuilder::set_grid_origin(int level, int radial, std::size_t full, std::vector<std::size_t> kept,
                                  std::vector<int> atom, std::vector<double> multiplicity, GridPruning pruning) {
  origin_mult_ = std::move(multiplicity);
  if (kept.size() != w_.size() || atom.size() != w_.size())
    throw std::invalid_argument("CosxBuilder::set_grid_origin: one index and one atom per point expected");
  origin_level_ = level, origin_radial_ = radial, origin_full_ = full, origin_pruning_ = pruning;
  kept_ = std::move(kept), atom_ = std::move(atom);
}

// T = sum_s Tr(D_s K~[D_s]) = sum_s sum_g w_g L_g^T A_g L_g with L = X D_s (rows: points; P = 1, D symmetric). Its
// derivative has four parts (docs/cosx.md "Gradient"):
//   AO centres in A_g:  bite::contract_point_potential_gradient(left = w L, right = L), basis part
//   AO values in L:     2 sum_g sum_u dX_gu (G D)_gu, G_g = w_g A_g L_g; dX_gu/dR = -grad chi_u on the atom of u
//   grid response:      the point part of bite's call and +grad chi_u, both on the atom of the point; and
//                       sum_g dw_g/dR L_g^T A_g L_g (dft::becke_weight_gradient)
void CosxBuilder::gradient(const Molecule& mol, const std::vector<Matrix>& D, double f, bool grid_response,
                           Matrix& g) const {
  if (fit_)
    throw std::logic_error("CosxBuilder::gradient: K with the overlap fit is not differentiated (cosx_overlap_fit = false)");
  if (grid_response && origin_level_ == 0)
    throw std::logic_error("CosxBuilder::gradient: the grid response needs the grid of make_cosx (set_grid_origin)");
  const std::size_t n = basis_.nbf(), np = w_.size(), nat = g.rows;
  if (n == 0 || np == 0 || D.empty() || f == 0) return;
  Timer tm("gradient_cosx");
  std::vector<int> aoatom(n);
  for (std::size_t s = 0; s < basis_.nshell(); ++s) {
    const bite::ShellView sh = basis_.shell(s);
    if (sh.atom < 0 || (std::size_t)sh.atom >= nat) throw std::invalid_argument("CosxBuilder::gradient: shell atom out of range");
    for (std::size_t k = 0; k < (std::size_t)sh.nfunc; ++k) aoatom[sh.offset + k] = sh.atom;
  }
  if (grid_response)
    for (int a : atom_)
      if (a < 0 || (std::size_t)a >= nat) throw std::invalid_argument("CosxBuilder::gradient: grid atom out of range");
  std::optional<bite::PointPotentialPlan> gplan;
  {
    Timer tp("gradient_cosx_plan");
    gplan.emplace(basis_, true, exec_, plan_budget_);
  }
  blas::ThreadScope bt(exec_.nthreads);
  // X (4 components), L, H = A L, M = (W H) D, WL = f W L: 8 arrays of points x nbf within the energy's 2
  const std::size_t bs = std::max<std::size_t>(64, batch_ / 4);
  std::vector<double> X(4 * bs * n), L(bs * n), H(bs * n), M(bs * n), WL(bs * n), bgrad(3 * nat), pgrad(3 * bs);
  std::vector<double> acc(3 * nat, 0.0), fw(grid_response ? np : 0, 0.0);
  const int nt = threads_;
  std::vector<std::vector<double>> acct(nt, std::vector<double>(3 * nat, 0.0));
  for (std::size_t p0 = 0; p0 < np; p0 += bs) {
    const std::size_t nb = std::min(bs, np - p0);
    const double* pts = &xyz_[3 * p0];
    {
      Timer ta("gradient_cosx_ao");
      ao_rows_d1(basis_, pts, nb, X.data(), threads_);
    }
    for (const Matrix& Ds : D) {
      {
        Timer td("gradient_cosx_dgemm");
        weighted_rows(X.data(), Ds.data(), nullptr, nb, n, L.data(), threads_);  // L = X D
      }
      {
        Timer tq("gradient_cosx_potential");
        bite::contract_point_potential(*plan_, nb, pts, L.data(), H.data(), exec_);  // H = A L
      }
      {
        Timer td("gradient_cosx_dgemm");
        weighted_rows(H.data(), Ds.data(), &w_[p0], nb, n, M.data(), threads_);  // M = W H D
      }
      // AO values: 2 f sum_u dchi_u/dr M_gu, minus on the atom of u, plus on the atom of the point (grid response)
#pragma omp parallel num_threads(nt)
      {
        std::vector<double>& at = acct[omp_get_thread_num()];
#pragma omp for schedule(static)
        for (std::ptrdiff_t gi = 0; gi < (std::ptrdiff_t)nb; ++gi) {
          const std::size_t gg = (std::size_t)gi;
          double pt[3] = {0, 0, 0};
          for (int x = 0; x < 3; ++x) {
            const double* dx = X.data() + (std::size_t)(1 + x) * nb * n + gg * n;
            const double* m = M.data() + gg * n;
            for (std::size_t u = 0; u < n; ++u) {
              const double v = 2.0 * f * dx[u] * m[u];
              at[3 * aoatom[u] + x] -= v;
              pt[x] += v;
            }
          }
          if (grid_response) {
            for (int x = 0; x < 3; ++x) at[3 * atom_[p0 + gg] + x] += pt[x];
            double e = 0;  // L_g^T A_g L_g
            for (std::size_t u = 0; u < n; ++u) e += L[gg * n + u] * H[gg * n + u];
            fw[p0 + gg] += f * e;
          }
          for (std::size_t u = 0; u < n; ++u) WL[gg * n + u] = f * w_[p0 + gg] * L[gg * n + u];
        }
      }
      {
        Timer tq("gradient_cosx_potential_deriv");
        for (const bool full : {true, false}) {  // 1/r, then the operator of omega
          const double part = full ? exec_.full_part : exec_.omega_part;
          if (part == 0) continue;
          bite::ExecOptions ex = exec_;
          if (full) ex.omega = 0;
          bite::contract_point_potential_gradient(*gplan, std::span<const double>(pts, 3 * nb),
                                                  std::span<const double>(WL.data(), nb * n),
                                                  std::span<const double>(L.data(), nb * n), bgrad,
                                                  std::span<double>(pgrad.data(), 3 * nb), ex);
          for (std::size_t i = 0; i < 3 * nat; ++i) acc[i] += part * bgrad[i];
          if (grid_response)
            for (std::size_t gg = 0; gg < nb; ++gg)
              for (int x = 0; x < 3; ++x) acc[3 * atom_[p0 + gg] + x] += part * pgrad[3 * gg + x];
        }
      }
    }
  }
  for (const std::vector<double>& at : acct)
    for (std::size_t i = 0; i < 3 * nat; ++i) acc[i] += at[i];
  if (grid_response) {
    Timer tw("gradient_cosx_weights");
    const dft::Grid G = dft::make_grid(mol, origin_level_, exec_.nthreads, origin_radial_, origin_pruning_,
        origin_mult_);
    if (G.size() != origin_full_)
      throw std::logic_error("CosxBuilder::gradient: the molecule's grid differs from the one of the builder (" +
                             std::to_string(G.size()) + " points, built with " + std::to_string(origin_full_) + ")");
    std::vector<double> ff(G.size(), 0.0);
    for (std::size_t k = 0; k < np; ++k) ff[kept_[k]] = fw[k];
    dft::becke_weight_gradient(mol, G, ff, threads_, acc.data());
  }
  for (std::size_t i = 0; i < 3 * nat; ++i) g.a[i] += acc[i];
}

}  // namespace dusk
