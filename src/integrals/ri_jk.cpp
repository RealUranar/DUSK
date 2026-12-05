#include "core/blas.hpp"
#include <omp.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <optional>
#include <stdexcept>

#include <bite/drivers.hpp>

#include "core/omp_exceptions.hpp"
#include "core/linalg.hpp"
#include "core/timer.hpp"
#include "integrals/jk_builders.hpp"

namespace dusk {
namespace {

constexpr double kMB = 1048576.0;
constexpr double kRankCut = 1e-13;  // relative eigenvalue of D below which a direction is dropped
constexpr std::size_t kQSub = 512;  // columns of B gathered at a time per function (L2-sized buffer)

bite::FitOptions fit_options(const Options& opt, double omega) {
  bite::FitOptions f;
  f.exec.nthreads = opt.threads;
  f.exec.omega = omega;
  f.exec.screening.threshold = opt.integral_threshold;
  return f;
}

bite::DensityFitter make_fitter(const bite::Basis& aux, const Options& opt, double omega) {
  Timer tm("ri_fitter");  // metric and its factorisation
  return bite::DensityFitter(aux, fit_options(opt, omega));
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
template <class T>
void half_transform(const T* B, std::size_t naux, const RIBuilder::Rows& rows, std::size_t q0, std::size_t nq,
                    const double* W, std::size_t ldw, std::size_t rw, double* Z, int nt,
                    std::vector<std::vector<double>>& work, bool zero = false) {
  const std::ptrdiff_t n = (std::ptrdiff_t)rows.ptr.size() - 1;
  work.resize(std::max<std::size_t>(work.size(), nt));
  OmpExceptions ex;  // bad_alloc of a work buffer ends the build with the exception, not the process
#pragma omp parallel num_threads(nt)
  {
    const int old = dusk::blas::set_num_threads_local(1);
    std::vector<double>& w = work[omp_get_thread_num()];
#pragma omp for schedule(dynamic, 1)
    for (std::ptrdiff_t t = 0; t < n; ++t) ex.run([&] {
      const std::size_t j0 = rows.ptr[t], k = rows.ptr[t + 1] - j0;
      if (zero) std::fill_n(Z + t * rw * nq, rw * nq, 0.0);
      if (k == 0) return;
      omp_fault_point(1);
      const std::size_t qs = std::min(kQSub, nq);
      if (w.size() < k * (qs + rw)) w.resize(k * (qs + rw));
      double *Wt = w.data(), *Bt = Wt + k * rw;
      for (std::size_t j = 0; j < k; ++j) std::memcpy(Wt + j * rw, W + rows.src[j0 + j] * ldw, rw * sizeof(double));
      for (std::size_t qa = 0; qa < nq; qa += qs) {
        const std::size_t m = std::min(qs, nq - qa);
        for (std::size_t j = 0; j < k; ++j) {
          const T* src = B + rows.row[j0 + j] * naux + q0 + qa;
          double* dst = Bt + j * m;
          for (std::size_t q = 0; q < m; ++q) dst[q] = (double)src[q];
        }
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)rw, (int)m, (int)k, 1.0, Wt, (int)rw, Bt,
                    (int)m, 1.0, Z + t * rw * nq + qa, (int)nq);
      }
    });
    dusk::blas::set_num_threads_local(old);
  }
  ex.rethrow();
}

// gamma[q] = sum_row d[row] B[row][q]; then j[row] = sum_q B[row][q] gamma[q]
void coulomb_rows(const double* B, std::size_t nrow, std::size_t naux, const double* d, double* gamma, double* j, int) {
  cblas_dgemv(CblasRowMajor, CblasTrans, (int)nrow, (int)naux, 1.0, B, (int)naux, d, 1, 0.0, gamma, 1);
  cblas_dgemv(CblasRowMajor, CblasNoTrans, (int)nrow, (int)naux, 1.0, B, (int)naux, gamma, 1, 0.0, j, 1);
}
void coulomb_rows(const float* B, std::size_t nrow, std::size_t naux, const double* d, double* gamma, double* j, int nt) {
  std::fill(gamma, gamma + naux, 0.0);
  OmpExceptions ex;  // bad_alloc of a thread's gamma ends the build with the exception, not the process
#pragma omp parallel num_threads(nt)
  {
    std::vector<double> g;  // empty if its allocation failed: then every body is skipped and the merge adds nothing
    ex.run([&] { g.assign(naux, 0.0); });
#pragma omp for schedule(static)
    for (std::ptrdiff_t r = 0; r < (std::ptrdiff_t)nrow; ++r)
      ex.run([&] {
        for (std::size_t q = 0; q < naux; ++q) g[q] += d[r] * B[r * naux + q];
      });
#pragma omp critical
    for (std::size_t q = 0; q < g.size(); ++q) gamma[q] += g[q];
  }
  ex.rethrow();
#pragma omp parallel for schedule(static) num_threads(nt)
  for (std::ptrdiff_t r = 0; r < (std::ptrdiff_t)nrow; ++r) {
    double s = 0;
    for (std::size_t q = 0; q < naux; ++q) s += B[r * naux + q] * gamma[q];
    j[r] = s;
  }
}

}  // namespace

RIBuilder::RIBuilder(const bite::Basis& basis, const bite::Basis& aux, const Options& opt, double omega,
                     std::unique_ptr<JKBuilder> exact, bool single)
    : basis_(basis), threads_(opt.threads), nd_(opt.reference == Reference::Restricted ? 1 : 2),
      thread_bytes_(thread_buffer_bytes(basis.nbf(), aux.nbf(), nd_, opt.threads)),
      // the per-thread buffers come first; if they leave nothing, B is direct with one row per batch and one column of Z per pass
      budget_(std::max(0.0, 0.75 * opt.memory_mb * kMB - static_cast<double>(thread_bytes_))),
      temp_bytes_(static_cast<std::size_t>(std::min(opt.memory_mb / 4, 256.0) * kMB)), fitter_(make_fitter(aux, opt, omega)),
      exact_(std::move(exact)), scratch_dir_(opt.scratch_dir), meter_(opt.spill, opt.verbosity, "RI-K tensor B") {
  Timer tm("ri_btensor");
  const auto pairs = bite::coulomb_3c_significant_pairs(basis, aux, fit_options(opt, omega).exec);
  std::size_t rows = 0;
  for (const auto& p : pairs) {
    const std::size_t a = basis.shell(p.i).nfunc, c = basis.shell(p.j).nfunc;
    rows += a * c;
    kept_ += p.i == p.j ? a * (a + 1) / 2 : a * c;
  }
  const std::size_t na = fitter_.naux(), elem = single ? sizeof(float) : sizeof(double);
  if (static_cast<double>(rows) * na * elem <= budget_) {
    batches_ = make_batches(basis, pairs, rows);
    if (!single) {
      B_.resize(rows * na);
      fitter_.b_tensor_pairs(basis, pairs, B_.data());
    } else {  // through a double buffer of at most temp_bytes_, one batch of pairs at a time
      B32_.resize(rows * na);
      std::size_t at = 0;
      for (const auto& b : make_batches(basis, pairs, std::max<std::size_t>(1, temp_bytes_ / (8 * na)))) {
        buf_.resize(b.nrow * na);
        fitter_.b_tensor_pairs(basis, b.pairs, buf_.data());
        std::copy(buf_.begin(), buf_.end(), B32_.begin() + at);
        at += buf_.size();
      }
      buf_ = {};
    }
  } else {
    // direct: a quarter of the budget for one batch of B rows, half for Z (see exchange)
    batches_ = make_batches(basis, pairs, std::max<std::size_t>(1, static_cast<std::size_t>(budget_ / 4 / (8.0 * na))));
  }
}

std::size_t RIBuilder::thread_buffer_bytes(std::size_t nbf, std::size_t naux, std::size_t nd, int threads) {
  return static_cast<std::size_t>(team(threads)) * sizeof(double) * (nd * nbf * nbf + nbf * (std::min(kQSub, naux) + nd * nbf) + naux);
}

std::size_t RIBuilder::estimated_bytes() const {
  if (in_core())
    return B_.size() * sizeof(double) + B32_.size() * sizeof(float) + zo_.capacity() * sizeof(double) + temp_bytes_ + thread_bytes_;
  std::size_t rows = 0;
  for (const Batch& b : batches_) rows = std::max(rows, b.nrow);
  return rows * fitter_.naux() * sizeof(double) + static_cast<std::size_t>(budget_ / 2) + thread_bytes_;
}

double RIBuilder::b(std::size_t mu, std::size_t nu, std::size_t q) const {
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

void RIBuilder::fitted_pairs(const Matrix& W, std::vector<double>& b) {
  const MklThreads guard(threads_);
  const std::size_t n = basis_.nbf(), na = fitter_.naux(), r = W.cols;
  const int nt = team(threads_);
  b.assign(r * r * na, 0.0);
  if (r == 0) return;
  if (!in_core()) {  // B batch by batch (read from disk or recomputed, as for K), all Q at once: Z is n r naux doubles
    std::vector<double> z(n * r * na, 0.0), t(r * r * na);
    std::vector<std::vector<double>> work;
    double read_seconds = 0;
    std::size_t read_batches = 0;
    for (std::size_t i = 0; i < batches_.size(); ++i) {
      load_batch(i, read_seconds, read_batches);
      half_transform(buf_.data(), na, batches_[i].rows, 0, na, W.data(), r, r, z.data(), nt, work);
    }
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)r, (int)(r * na), (int)n, 1.0, W.data(), (int)r, z.data(),
                (int)(r * na), 0.0, t.data(), (int)(r * na));
    b = std::move(t);  // [i][j][Q], the layout of b
    return;
  }
  // Z[mu][j][q] for a block of Q as in exchange(), then b[i][j][q] = sum_mu W(mu, i) Z[mu][j][q]
  const std::size_t nq = std::clamp<std::size_t>(temp_bytes_ / (8 * n * r), 1, na);
  std::vector<double> z(n * r * nq), t(r * r * nq);
  std::vector<std::vector<double>> work;
  for (std::size_t qb = 0; qb < na; qb += nq) {
    const std::size_t q = std::min(nq, na - qb);
    if (!B_.empty()) half_transform(B_.data(), na, batches_[0].rows, qb, q, W.data(), r, r, z.data(), nt, work, true);
    else half_transform(B32_.data(), na, batches_[0].rows, qb, q, W.data(), r, r, z.data(), nt, work, true);
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)r, (int)(r * q), (int)n, 1.0, W.data(), (int)r, z.data(),
                (int)(r * q), 0.0, t.data(), (int)(r * q));
    for (std::size_t ij = 0; ij < r * r; ++ij) std::copy_n(t.data() + ij * q, q, b.data() + ij * na + qb);
  }
}

void RIBuilder::coulomb(const std::vector<Matrix>& D, std::vector<Matrix>& J) {
  const std::size_t n = basis_.nbf(), nd = D.size(), na = fitter_.naux();
  J.assign(nd, Matrix(n, n));
  if (!in_core()) {
    std::vector<double> d(nd * n * n), j(nd * n * n);
    for (std::size_t s = 0; s < nd; ++s) std::copy(D[s].a.begin(), D[s].a.end(), d.begin() + s * n * n);
    Timer tm("ri_fit_coulomb");  // B not in core: J by the fitter
    fitter_.coulomb_matrix(basis_, nd, d.data(), j.data());
    for (std::size_t s = 0; s < nd; ++s) std::copy(j.begin() + s * n * n, j.begin() + (s + 1) * n * n, J[s].a.begin());
    return;
  }
  Timer tm("ri_j");
  const Batch& b = batches_[0];
  std::vector<double> d(b.nrow), gamma(na), j(b.nrow);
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
    if (!B_.empty()) coulomb_rows(B_.data(), b.nrow, na, d.data(), gamma.data(), j.data(), team(threads_));
    else coulomb_rows(B32_.data(), b.nrow, na, d.data(), gamma.data(), j.data(), team(threads_));
    each([&](std::size_t m, std::size_t v, bool, std::size_t o) { J[s](m, v) = J[s](v, m) = j[o]; });
  }
}

// K[spin] = sum over segments sign * Z_seg Z_seg^T, Z[mu][i][Q] = sum_nu W[nu][i] B[mu nu][Q]
void RIBuilder::exchange(const Matrix& W, const std::vector<Seg>& seg, std::size_t nd, std::vector<Matrix>& K,
                         const Matrix* Wo) {
  const std::size_t n = basis_.nbf(), na = fitter_.naux(), q0 = fitter_.info().ndropped, rtot = W.cols;
  const int nt = team(threads_);
  K.assign(nd, Matrix(n, n));
  if (rtot == 0) return;
  // per thread and density a private upper triangle of K, summed at the end (measured against one threaded dsyrk
  // per segment, sucrose def2-SVP: no difference at 8 threads, 1.2x faster at 24; docs\performance-rijk.md)
  kpriv_.resize((std::size_t)nt * nd * n * n);  // cleared by the threads in the first contract, not serially here
  bool clear = true;
  // Z for a block of columns [c0, c1) of W and nq values of Q; dsyrk per slice of columns of a segment, or with zo
  // (the same layout for Wo) dgemm into the whole private K: sign Z Zo^T, K = that + its transpose
  auto contract = [&](std::size_t c0, std::size_t c1, std::size_t nq, const double* zo = nullptr) {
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
#pragma omp parallel num_threads(nt)
    {
      const int old = dusk::blas::set_num_threads_local(1);
      const int tid = omp_get_thread_num(), nth = omp_get_num_threads();
      if (clear)  // every slice, also of threads a smaller team leaves out: the fold below reads all nt
        for (int u = tid; u < nt; u += nth) std::fill_n(kpriv_.data() + (std::size_t)u * nd * n * n, nd * n * n, 0.0);
      double* kp = kpriv_.data() + (std::size_t)tid * nd * n * n;
      // static: slice x always goes to thread x % nt, accumulated in slice order, so the private K (and the fixed-order fold
      // below) do not depend on thread timing: bit-reproducible for a fixed thread count. The slices have equal length.
#pragma omp for schedule(static, 1)
      for (std::ptrdiff_t x = 0; x < (std::ptrdiff_t)sl.size(); ++x) {
        const std::size_t at = (sl[x].a - c0) * nq;
        const int k = (int)((sl[x].e - sl[x].a) * nq), ld = (int)(rw * nq);
        if (zo)  // the whole Z Zo^T, its transpose added in the fold below (dgemm: dsyr2k was 1.25x slower, one sucrose run)
          cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, (int)n, (int)n, k, sl[x].g->sign, z_.data() + at, ld,
                      zo + at, ld, 1.0, kp + sl[x].g->spin * n * n, (int)n);
        else
          cblas_dsyrk(CblasRowMajor, CblasUpper, CblasNoTrans, (int)n, k, sl[x].g->sign, z_.data() + at, ld, 1.0,
                      kp + sl[x].g->spin * n * n, (int)n);
      }
      dusk::blas::set_num_threads_local(old);
    }
    clear = false;
  };
  if (in_core()) {
    const std::size_t nq = std::clamp<std::size_t>(temp_bytes_ / (8 * n * rtot), 1, na - q0);
    z_.resize(n * rtot * nq);
    const auto transform = [&](const Matrix& w, std::size_t qb, std::size_t q, double* z) {
      Timer tm("ri_k_dgemm");
      if (!B_.empty()) half_transform(B_.data(), na, batches_[0].rows, qb, q, w.data(), rtot, rtot, z, nt, work_, true);
      else half_transform(B32_.data(), na, batches_[0].rows, qb, q, w.data(), rtot, rtot, z, nt, work_, true);
    };
    const bool fresh = Wo && !(zo_nq_ == nq && zo_w_.rows == Wo->rows && zo_w_.cols == Wo->cols && zo_w_.a == Wo->a);
    if (fresh) {
      zo_w_ = Matrix();  // invalid until every block is in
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
      drop_disk(e.what(), true);
    }
  }
  const bool first = meter_.wanted() && i == offset_.size();  // computed for the first time: timed and written
  {
    Timer tm("ri_btensor_direct");
    const auto t0 = clock::now();
    fitter_.b_tensor_pairs(basis_, b.pairs, buf_.data());
    if (first) meter_.add_compute(seconds_since(t0));
  }
  if (!first || !open_disk()) return;
  try {
    Timer tm("ri_btensor_write");
    offset_.push_back(disk_->append(buf_.data(), buf_.size()));
  } catch (const std::runtime_error& e) {
    drop_disk(e.what(), true);
  }
}

bool RIBuilder::open_disk() {
  if (disk_ || !meter_.wanted()) return disk_ != nullptr;
  try {
    std::size_t rows = 0;
    for (const Batch& x : batches_) rows += x.nrow;
    disk_ = std::make_unique<ScratchFile>(scratch_dir_, rows * fitter_.naux() * sizeof(double));
  } catch (const std::runtime_error& e) {
    drop_disk(e.what(), true);
  }
  return disk_ != nullptr;
}

void RIBuilder::drop_disk(const std::string& why, bool failure) {
  if (!why.empty()) meter_.drop(why);  // empty: the meter dropped itself and said why
  disk_failed_ = disk_failed_ || failure;
  disk_.reset();
  offset_.clear();
}

std::size_t RIBuilder::direct_columns(std::size_t r) const {
  const double z = 8.0 * basis_.nbf() * (fitter_.naux() - fitter_.info().ndropped);
  return std::clamp<std::size_t>(static_cast<std::size_t>(budget_ / 2 / z), 1, std::max<std::size_t>(r, 1));
}

bool RIBuilder::exact_instead(const std::vector<Matrix>& D, std::size_t rank, std::vector<Matrix>& K) {
  // shortcut: direct RI-K with more than kMaxPasses computations of B per build loses to the exact K (sucrose
  // def2-SVP, 8 threads, K wall: 2 passes 0.72x [0.46, 0.98], 5 passes 1.42x [1.19, 1.74] the exact K); the
  // crossover is calibrated on that one system. Upgrade: Q-blocked B batches, so that one pass always suffices.
  constexpr std::size_t kMaxPasses = 2;
  const std::size_t passes = (rank + direct_columns(rank) - 1) / direct_columns(rank);
  last_exact_ = false;
  if (in_core() || !exact_ || passes <= kMaxPasses) return false;
  // With a usable disk the method stays RI-K whatever the timing (spill never changes the result): B from disk, or
  // recomputed once reading lost to computing (the meter dropped it). The exact K only without a usable disk (spill
  // Never, no room, an I/O failure), decided by memory alone as before.
  if (meter_.mode() != Spill::Never && !disk_failed_ && (meter_.dropped() || open_disk())) return false;
  Timer tm("exact_k");
  exact_->build(D, nullptr, &K);
  last_exact_ = true;
  return true;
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
  if (!exact_instead(D, rtot, *K)) exchange(W, seg, D.size(), *K);
}

void RIBuilder::build_nonsymmetric(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) {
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
  // J and the K of the symmetric parts (build symmetrises), nd_ densities at a time so that last_exact_ belongs to them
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
    if (last_exact_) {  // the symmetric part came from the exact builder: so does the rest
      exact_->build_nonsymmetric(part, nullptr, &k);
      for (std::size_t s = i; s < e; ++s) anti[s] = false;
    }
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
  if (!exact_instead(D, rtot, *K)) exchange(W, seg, C.size(), *K);
}

void RIBuilder::build_response(const std::vector<Matrix>& Co, const std::vector<Matrix>& Y, const std::vector<Matrix>& dD,
                               std::vector<Matrix>* J, std::vector<Matrix>* K) {
  const std::size_t n = basis_.nbf(), nq = fitter_.naux() - fitter_.info().ndropped;
  std::size_t r = 0;
  for (const Matrix& c : Co) r += c.cols;
  const double held = 8.0 * (double)B_.size() + 4.0 * (double)B32_.size() + (double)temp_bytes_;
  // shortcut: the factored K needs B in core and B Co (nbf nocc naux doubles) next to it in the budget; otherwise the
  // eigen-decomposition of dD (the same rank 2 nocc, twice the half-transform). Upgrade: Zo per batch for direct RI.
  if (!K || !in_core() || r == 0 || dD.size() > nd_ || Co.size() != dD.size() || Y.size() != dD.size() ||
      held + 8.0 * (double)n * (double)r * (double)nq > budget_) {
    release_response();
    return build(dD, J, K);
  }
  const MklThreads guard(threads_);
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
