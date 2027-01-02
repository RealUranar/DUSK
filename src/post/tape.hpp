// Internal: dense tensors with labelled indices, einsum through gemm, and a reverse-mode tape.
// The CCSD residuals are typed once as a chain of einsum calls; the Lambda equations and the density are their
// derivatives (adjoint pass), so no second set of equations has to be typed in.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <exception>
#include <functional>
#include <cstddef>
#include <iterator>
#include <initializer_list>
#include <map>
#include <mutex>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/omp_exceptions.hpp"
#include "core/timer.hpp"

namespace dusk::tn {

/// true: einsum, permute and the tape work as they were first written (einsum_reference below, one thread, a copy
/// per step). For the tests and bench/bench_post.cpp, which compare the two; not thread-safe, set it between calls.
inline bool reference_kernels = false;
/// true: Tape::begin_pass .. end_pass computes, records and keeps every value as outside a pass (the CCSD iterations
/// as they were before passes); for the tests that compare the two. Not thread-safe, set it between calls.
inline bool keep_pass_values = false;

struct Tensor {
  std::vector<std::size_t> dim;
  std::vector<double> d;
};

// Recycled storage for the large tensors of the tape. A tensor of a few MB in fresh memory costs a page fault per 4 KB
// on first use: on Windows allocating, touching and freeing 2.9 MB took 1.2 ms against 0.12 ms for writing it into
// reused memory (2026-12-05), and every iteration of the tape frees and allocates the same sizes again. Inside a
// PoolScope (cc(), mpn()) buffers of at least kPoolMin doubles that the tape frees are kept and handed out again by
// take(); the last scope to end frees them. Outside every scope take() and give() allocate and free as before.
// The pooled bytes have a cap (pool_budget: from Options::memory_mb, set by cc() and mpn() once they know what they
// hold; 0 before that); a buffer given back that would pass it is freed instead. pool_trim() frees pooled buffers before
// a stage that does not use the tape ((T)), so that stage gets what memory_mb leaves. pool_stats() has the peak of the
// last run. The pool is one per process: calls on several threads at once (two SCF objects) share it, and its cap is
// the smallest cap of the scopes open on any thread, so no call's pool passes that call's budget.
inline constexpr std::size_t kPoolMin = 32768;  // 256 KB
inline constexpr double kNoCap = 1e300;
struct PoolStats {
  double bytes = 0;      ///< pooled (free) bytes now
  double peak = 0;       ///< largest pooled bytes since the first of the open scopes began (kept after they end)
  double cap = kNoCap;   ///< pooled bytes allowed now (kNoCap: no cap)
  double cap_min = kNoCap;  ///< smallest cap pool_budget set since the first of the open scopes began
};
struct PoolScope;
struct Pool {
  std::mutex m;
  std::multimap<std::size_t, std::vector<double>> free;  // by size
  std::vector<const PoolScope*> open;  // the open scopes of every thread
  PoolStats s;
};
inline Pool& pool() {
  static Pool p;
  return p;
}
/// the innermost open PoolScope of this thread (nullptr: none)
inline PoolScope*& pool_current() {
  thread_local PoolScope* p = nullptr;
  return p;
}
/// frees pooled buffers, the largest first, until at most `bytes` stay pooled (lock held; the freed ones go to drop)
inline void pool_trim_locked(Pool& P, double bytes, std::vector<std::vector<double>>& drop) {
  while (P.s.bytes > bytes && !P.free.empty()) {
    auto it = std::prev(P.free.end());
    P.s.bytes -= 8.0 * double(it->first);
    drop.push_back(std::move(it->second));
    P.free.erase(it);
  }
}
/// Pool use within its scope; the open scopes share the buffers, the last to end frees them. Each scope has its own
/// cap: `cap` until pool_budget (on the scope's thread) sets it. The pool's cap is the smallest of the open scopes'
/// caps, so a nested scope only lowers it, and it is right again when a scope ends, in whatever order scopes on
/// different threads end. A scope ends on the thread that opened it (a local variable). verbosity >= 2
/// (Options::verbosity): the last scope to end prints the pool's peak and cap.
struct PoolScope {
  explicit PoolScope(int verbosity = 0, double cap = kNoCap) : cap_(cap), verbosity_(verbosity), prev_(pool_current()) {
    std::vector<std::vector<double>> over;  // freed outside the lock
    Pool& P = pool();
    std::lock_guard<std::mutex> l(P.m);
    if (P.open.empty()) P.s = PoolStats{};
    P.open.push_back(this);
    P.s.cap = std::min(P.s.cap, cap_);
    pool_trim_locked(P, P.s.cap, over);
    pool_current() = this;
  }
  ~PoolScope() {
    std::multimap<std::size_t, std::vector<double>> drop;  // freed outside the lock
    std::vector<std::vector<double>> over;
    Pool& P = pool();
    std::unique_lock<std::mutex> l(P.m);
    P.open.erase(std::find(P.open.begin(), P.open.end(), this));
    P.s.cap = cap_of_open(P);
    const bool last = P.open.empty();
    if (last) drop.swap(P.free), P.s.bytes = 0;
    else pool_trim_locked(P, P.s.cap, over);
    const PoolStats s = P.s;
    l.unlock();
    pool_current() = prev_;
    if (last && verbosity_ >= 2 && std::uncaught_exceptions() == 0) {
      if (s.cap_min < kNoCap)
        std::printf("     post-HF tape pool: peak %.1f MB, cap %.1f MB (half of what memory_mb leaves)\n", s.peak / 1048576.0,
                    s.cap_min / 1048576.0);
      else
        std::printf("     post-HF tape pool: peak %.1f MB, no cap\n", s.peak / 1048576.0);
    }
  }
  PoolScope(const PoolScope&) = delete;
  PoolScope& operator=(const PoolScope&) = delete;
  /// the smallest cap of the open scopes (lock held; kNoCap: none open)
  static double cap_of_open(const Pool& P) {
    double c = kNoCap;
    for (const PoolScope* q : P.open) c = std::min(c, q->cap_);
    return c;
  }

 private:
  friend void pool_budget(double, double);
  mutable double cap_;  // pool_budget sets it, also for a const scope
  int verbosity_;
  PoolScope* prev_;  // this thread's innermost scope before this one
};
/// Counts the pool against memory_mb: caps the pooled bytes at half of what `memory_bytes` (Options::memory_mb in
/// bytes) leaves after `held_bytes` (what the caller keeps: integral blocks, amplitudes, denominators; closed-shell and
/// spin-blocked CC also the residual's intermediates held at once, Tape::planned_peak_bytes); the other half is for
/// the rest of the tape's live tensors (Lambda's gradients, kernel temporaries). Sets the cap of this thread's innermost
/// PoolScope (until it ends; no scope open on this thread: nothing) and frees what is over the pool's cap.
// shortcut: half and half is a guess for what is not planned; it bounds the pool, it does not guarantee the whole run
// fits memory_mb (the SCF's own holdings are not counted either)
inline void pool_budget(double memory_bytes, double held_bytes) {
  std::vector<std::vector<double>> drop;
  const PoolScope* const sc = pool_current();
  if (!sc) return;
  Pool& P = pool();
  std::lock_guard<std::mutex> l(P.m);
  sc->cap_ = std::max(0.0, memory_bytes - held_bytes) / 2;
  P.s.cap_min = std::min(P.s.cap_min, sc->cap_);
  P.s.cap = PoolScope::cap_of_open(P);
  pool_trim_locked(P, P.s.cap, drop);
}
/// frees pooled buffers until at most `bytes` stay pooled (the cap is unchanged)
inline void pool_trim(double bytes = 0) {
  std::vector<std::vector<double>> drop;
  Pool& P = pool();
  std::lock_guard<std::mutex> l(P.m);
  pool_trim_locked(P, bytes, drop);
}
inline PoolStats pool_stats() {
  std::lock_guard<std::mutex> l(pool().m);
  return pool().s;
}
/// n doubles, a recycled buffer of that size when the pool has one; zero = false: its old contents are left (for an
/// output that is written whole)
inline std::vector<double> take(std::size_t n, bool zero = true) {
  if (n >= kPoolMin) {
    Pool& P = pool();
    std::unique_lock<std::mutex> l(P.m);
    const auto it = P.free.find(n);
    if (it != P.free.end()) {
      std::vector<double> x = std::move(it->second);
      P.free.erase(it);
      P.s.bytes -= 8.0 * double(n);
      l.unlock();
      if (zero) std::fill(x.begin(), x.end(), 0.0);
      return x;
    }
  }
  return std::vector<double>(n, 0.0);
}
/// hand a buffer that is no longer needed to the pool (inside a PoolScope and within the cap; otherwise it is freed)
inline void give(std::vector<double>&& x) {
  if (x.capacity() < kPoolMin) return;
  std::vector<double> drop = std::move(x);
  Pool& P = pool();
  std::lock_guard<std::mutex> l(P.m);
  const double b = 8.0 * double(drop.size());
  if (!P.open.empty() && drop.size() >= kPoolMin && P.s.bytes + b <= P.s.cap) {
    P.s.bytes += b, P.s.peak = std::max(P.s.peak, P.s.bytes);
    P.free.emplace(drop.size(), std::move(drop));
  }
}
/// a copy of x in a buffer from take()
inline std::vector<double> copy_of(const std::vector<double>& x) {
  std::vector<double> y = take(x.size(), false);
  std::copy(x.begin(), x.end(), y.begin());
  return y;
}

inline Tensor make(std::vector<std::size_t> dim, double v = 0.0) {
  std::size_t n = 1;
  for (auto x : dim) n *= x;
  Tensor t{std::move(dim), take(n)};
  if (v != 0.0) std::fill(t.d.begin(), t.d.end(), v);
  return t;
}

/// x *= a and y += a x, threaded for large vectors; one exception guard per chunk of kElemChunk elements.
inline constexpr std::ptrdiff_t kElemChunk = 32768;
inline void scale(std::vector<double>& x, double a) {
  if (a == 1.0) return;
  double* p = x.data();
  const std::ptrdiff_t n = (std::ptrdiff_t)x.size();
  OmpExceptions ex;
#pragma omp parallel for schedule(static) if (n >= 262144)
  for (std::ptrdiff_t c = 0; c < (n + kElemChunk - 1) / kElemChunk; ++c) ex.run([&] {
    omp_fault_point(9);
    const std::ptrdiff_t hi = std::min(n, (c + 1) * kElemChunk);
    for (std::ptrdiff_t i = c * kElemChunk; i < hi; ++i) p[i] *= a;
  });
  ex.rethrow();
}
inline void axpy(double a, const std::vector<double>& x, std::vector<double>& y) {
  const double* px = x.data();
  double* py = y.data();
  const std::ptrdiff_t n = (std::ptrdiff_t)y.size();
  OmpExceptions ex;
#pragma omp parallel for schedule(static) if (n >= 262144)
  for (std::ptrdiff_t c = 0; c < (n + kElemChunk - 1) / kElemChunk; ++c) ex.run([&] {
    omp_fault_point(9);
    const std::ptrdiff_t hi = std::min(n, (c + 1) * kElemChunk);
    for (std::ptrdiff_t i = c * kElemChunk; i < hi; ++i) py[i] += a * px[i];
  });
  ex.rethrow();
}

// C(to) = A(from) (Add false) or C(to) += A(from) (Add true): `a` holds A with axes `from` and dimensions adim, `c` the
// first element of C, os[k] the stride of C's axis to[k] (os[r-1] == 1; C may be a block of a larger tensor). The
// elements are copied or added one by one, so the sum is bit for bit that of a permuted copy added with axpy.
// shortcut: tiles only between the input's last axis and the output's last axis, the other axes are walked in output
// order, upgrade with fully blocked transposes when permutations show in a profile again
template <bool Add>
inline void permute_kernel(const double* a, const std::vector<std::size_t>& adim, const std::string& from, const std::string& to,
                           double* c, const std::size_t* os) {
  const std::size_t r = from.size();
  if (to.size() != r || r > 8 || adim.size() != r || r == 0) throw std::logic_error("tn::permute: rank mismatch");
  std::size_t stride[8], cs[8], dim[8];
  stride[r - 1] = 1;
  for (std::size_t k = r; k-- > 1;) stride[k - 1] = stride[k] * adim[k];
  std::size_t n = 1;
  for (std::size_t k = 0; k < r; ++k) {
    const auto p = from.find(to[k]);
    if (p == std::string::npos) throw std::logic_error("tn::permute: label mismatch");
    cs[k] = stride[p];
    dim[k] = adim[p];
    n *= dim[k];
  }
  if (n == 0) return;
  const std::size_t last = dim[r - 1], ls = cs[r - 1];
  if (ls != 1) {
    // the input's last axis (output position q) is not the output's last: for each value of the other axes a 2-D
    // transpose between the two, in tiles of 16 x 16, so that every cache line read or written is used whole (the
    // slab loop below reads one element per cache line in that case)
    std::size_t q = 0;
    while (to[q] != from[r - 1]) ++q;
    std::size_t ax[8], na = 0, outer = 1;
    for (std::size_t k = 0; k + 1 < r; ++k)
      if (k != q) ax[na++] = k, outer *= dim[k];
    constexpr std::size_t T = 16;
    const std::size_t nx = dim[r - 1], ny = dim[q], nty = (ny + T - 1) / T, oq = os[q];
    OmpExceptions ex;
#pragma omp parallel for schedule(static) if (n >= 262144)
    for (std::ptrdiff_t w = 0; w < (std::ptrdiff_t)(outer * nty); ++w) ex.run([&] {
      omp_fault_point(10);
      std::size_t rest = (std::size_t)w / nty, bi = 0, bo = 0;
      for (std::size_t k = na; k-- > 0;) {
        const std::size_t x = rest % dim[ax[k]];
        rest /= dim[ax[k]];
        bi += x * cs[ax[k]], bo += x * os[ax[k]];
      }
      const std::size_t y0 = ((std::size_t)w % nty) * T, y1 = std::min(ny, y0 + T);
      for (std::size_t x0 = 0; x0 < nx; x0 += T) {
        const std::size_t x1 = std::min(nx, x0 + T);
        for (std::size_t y = y0; y < y1; ++y) {
          const double* src = a + bi + y;
          double* dst = c + bo + y * oq;
          if constexpr (Add)
            for (std::size_t x = x0; x < x1; ++x) dst[x] += src[x * ls];
          else
            for (std::size_t x = x0; x < x1; ++x) dst[x] = src[x * ls];
        }
      }
    });
    ex.rethrow();
    return;
  }
  // one slab per value of the first output axis; inside it an odometer over the axes between the first and the last
  const std::size_t rows = n / dim[0] / last;
  OmpExceptions ex;
#pragma omp parallel for schedule(static) if (n >= 262144 && dim[0] > 1)
  for (std::ptrdiff_t s = 0; s < (std::ptrdiff_t)dim[0]; ++s) ex.run([&] {
    omp_fault_point(10);
    std::size_t idx[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    std::size_t off = (std::size_t)s * cs[0], o = (std::size_t)s * os[0];
    for (std::size_t row = 0; row < rows; ++row) {
      if constexpr (Add)
        for (std::size_t j = 0; j < last; ++j) c[o + j] += a[off + j];
      else
        std::copy(a + off, a + off + last, c + o);
      for (std::size_t k = r - 1; k-- > 1;) {
        off += cs[k], o += os[k];
        if (++idx[k] < dim[k]) break;
        off -= cs[k] * dim[k], o -= os[k] * dim[k];
        idx[k] = 0;
      }
    }
  });
  ex.rethrow();
}
inline void row_major_strides(const std::vector<std::size_t>& dim, std::size_t* os) {
  if (dim.empty()) return;
  os[dim.size() - 1] = 1;
  for (std::size_t k = dim.size() - 1; k-- > 0;) os[k] = os[k + 1] * dim[k + 1];
}

/// Result C with axes in the order `to`; `from` labels the axes of A. C(to) = A(from).
inline Tensor permute(const Tensor& A, const std::string& from, const std::string& to) {
  if (from == to) return A;
  Timer tm("tn_permute");
  const std::size_t r = from.size();
  if (to.size() != r || r > 8) throw std::logic_error("tn::permute: rank mismatch");
  std::vector<std::size_t> stride(r, 1), cs(r), dim(r);
  for (std::size_t k = r; k-- > 1;) stride[k - 1] = stride[k] * A.dim[k];
  for (std::size_t k = 0; k < r; ++k) {
    const auto p = from.find(to[k]);
    if (p == std::string::npos) throw std::logic_error("tn::permute: label mismatch");
    cs[k] = stride[p];
    dim[k] = A.dim[p];
  }
  Tensor C;
  C.dim = dim;
  C.d = take(A.d.size(), false);
  const std::size_t n = C.d.size();
  if (n == 0) return C;
  if (reference_kernels) {
    const std::size_t last = dim[r - 1], ls = cs[r - 1];
    std::vector<std::size_t> idx(r, 0);
    std::size_t off = 0;
    for (std::size_t o = 0; o < n; o += last) {
      for (std::size_t j = 0; j < last; ++j) C.d[o + j] = A.d[off + j * ls];
      for (std::size_t k = r - 1; k-- > 0;) {
        off += cs[k];
        if (++idx[k] < dim[k]) break;
        off -= cs[k] * dim[k];
        idx[k] = 0;
      }
    }
    return C;
  }
  std::size_t os[8];
  row_major_strides(C.dim, os);
  permute_kernel<false>(A.d.data(), A.dim, from, to, C.d.data(), os);
  return C;
}

/// C(to) += A(from): permute(A, from, to) added into C without the permuted copy (the same sums, bit for bit).
inline void permute_add(const Tensor& A, const std::string& from, const std::string& to, Tensor& C) {
  if (A.d.size() != C.d.size()) throw std::logic_error("tn::permute_add: size mismatch");
  if (from == to) return axpy(1.0, A.d, C.d);
  if (reference_kernels) {
    const Tensor P = permute(A, from, to);
    for (std::size_t i = 0; i < P.d.size(); ++i) C.d[i] += P.d[i];
    return;
  }
  Timer tm("tn_permute");
  std::size_t os[8];
  if (C.dim.size() != from.size() || C.dim.size() > 8) throw std::logic_error("tn::permute_add: rank mismatch");
  row_major_strides(C.dim, os);
  permute_kernel<true>(A.d.data(), A.dim, from, to, C.d.data(), os);
}

/// The first version: both operands and the result are permuted copies, one gemm in between.
inline Tensor einsum_reference(const std::string& spec, const Tensor& A, const Tensor* B, double alpha) {
  const auto arrow = spec.find("->");
  const std::string sc = spec.substr(arrow + 2);
  Tensor C;
  if (!B) {
    C = permute(A, spec.substr(0, arrow), sc);
  } else {
    const auto comma = spec.find(',');
    const std::string sa = spec.substr(0, comma), sb = spec.substr(comma + 1, arrow - comma - 1);
    std::string fa, fb, k;
    for (char ch : sa) {
      const bool inb = sb.find(ch) != std::string::npos, inc = sc.find(ch) != std::string::npos;
      if (inb && inc) throw std::logic_error("tn::einsum: batch label in " + spec);
      if (inc) fa += ch;
      else if (inb) k += ch;
      else throw std::logic_error("tn::einsum: summed label in " + spec);
    }
    for (char ch : sb)
      if (sc.find(ch) != std::string::npos) fb += ch;
      else if (sa.find(ch) == std::string::npos) throw std::logic_error("tn::einsum: summed label in " + spec);
    if (fa.size() + fb.size() != sc.size()) throw std::logic_error("tn::einsum: output labels in " + spec);
    auto dimof = [&](char ch) { const auto p = sa.find(ch); return p != std::string::npos ? A.dim[p] : B->dim[sb.find(ch)]; };
    std::size_t m = 1, kk = 1, n = 1;
    for (char ch : fa) m *= dimof(ch);
    for (char ch : k) kk *= dimof(ch);
    for (char ch : fb) n *= dimof(ch);
    Matrix Am, Bm;
    Am.rows = m, Am.cols = kk, Am.a = permute(A, sa, fa + k).d;
    Bm.rows = kk, Bm.cols = n, Bm.a = permute(*B, sb, k + fb).d;
    Matrix Cm;
    {
      Timer tm("tn_gemm");
      Cm = la::gemm(Am, false, Bm, false);
    }
    for (char ch : fa) C.dim.push_back(dimof(ch));
    for (char ch : fb) C.dim.push_back(dimof(ch));
    C.d = std::move(Cm.a);
    C = permute(C, fa + fb, sc);
  }
  if (alpha != 1.0)
    for (double& x : C.d) x *= alpha;
  return C;
}

/// Strided dgemm loops (AA3). 1: einsum_product may run a contraction whose operand is not stored as one matrix as a
/// loop of dgemms over one or two of its labels, on strided views of the operands, instead of copying the operand into
/// matrix order, when a time model says the loop is faster; the loop sums in another order (the last bits change).
/// 0: one dgemm after permuted copies, as before. 2 (3): the loop whenever one needs fewer copies, the dgemms in
/// parallel where the plan allows (one after the other); for the tests, which compare these on small tensors. Not
/// thread-safe, set it between calls.
inline int strided_gemm = 1;

namespace detail {
// How einsum_product runs a contraction as a loop: per value of the loop labels C[fx][fy] (+)= X[fx][k] Y[k][fy]; a
// free loop label picks a block of C, a contracted one is summed over.
struct GemmPlan {
  bool use = false;      // false: the one-dgemm path
  bool swap = false;     // X is B, Y is A
  std::string loop;      // loop labels, the free ones first (one or two)
  std::size_t nfree = 0;
  std::string xs, ys;    // labels of X and Y as the dgemms read them (as stored, or the layout of the copy)
  bool copyx = false, copyy = false;
  std::string fx, fy, k; // rows, columns and contracted labels of one dgemm, in storage order
  bool tx = false, ty = false;
  std::string order;     // labels of the product
  int mode = 0;          // 0: the dgemms one after the other (threaded BLAS); 1: the blocks of C in parallel (BLAS on
                         // one thread each); 2: the summed loop cut into fixed chunks in parallel, each into its own
                         // buffer, the buffers added in chunk order (no free loop label, small C)
  double cost = 0;
};

// Can s (labels of a row-major tensor) without the labels in `loop` be read as a matrix whose rows are the labels g1
// and columns the labels g2 (sets)? Each set must fill a run of consecutive positions of s and the later run must end
// at the last position (unit stride). o1, o2: the runs in storage order; trans: g2 is stored first.
inline bool matrix_view(const std::string& s, const std::string& loop, const std::string& g1, const std::string& g2,
                        std::string& o1, std::string& o2, bool& trans) {
  o1.clear(), o2.clear();
  int f1 = -1, l1 = -1, f2 = -1, l2 = -1;
  for (int p = 0; p < (int)s.size(); ++p) {
    const char ch = s[p];
    if (g1.find(ch) != std::string::npos) {
      if (f1 < 0) f1 = p;
      l1 = p, o1 += ch;
    } else if (g2.find(ch) != std::string::npos) {
      if (f2 < 0) f2 = p;
      l2 = p, o2 += ch;
    } else if (loop.find(ch) == std::string::npos) {
      return false;
    }
  }
  if (o1.size() != g1.size() || o2.size() != g2.size()) return false;
  if (f1 >= 0 && l1 - f1 + 1 != (int)o1.size()) return false;
  if (f2 >= 0 && l2 - f2 + 1 != (int)o2.size()) return false;
  const int last = std::max(l1, l2);
  if (last >= 0 && last != (int)s.size() - 1) return false;
  trans = f1 >= 0 && f2 >= 0 && f2 < f1;
  return true;
}
inline std::string without(const std::string& s, const std::string& drop) {
  std::string r;
  for (char ch : s)
    if (drop.find(ch) == std::string::npos) r += ch;
  return r;
}
inline std::string only(const std::string& s, const std::string& keep) {
  std::string r;
  for (char ch : s)
    if (keep.find(ch) != std::string::npos) r += ch;
  return r;
}
// Time model (seconds) for the choice between the one-dgemm path and a loop; rough numbers for one AVX2 core (MKL
// dgemm about 30 G multiply-adds/s on large shapes, less on small ones), a permutation about 0.5 ns per element on
// the node's 8 threads (docs/performance.md, Z7), a dgemm call on threaded BLAS a few microseconds.
inline double gemm_eff(double m, double n, double k) { return m / (m + 8) * (n / (n + 8)) * (k / (k + 8)); }
inline double gemm_time_threaded(double m, double n, double k, int nt) {
  return m * n * k / (30e9 * nt * gemm_eff(m, n, k)) + 4e-6;
}
inline double gemm_time_single(double m, double n, double k) { return m * n * k / (30e9 * gemm_eff(m, n, k)) + 3e-7; }
constexpr double kCopyTime = 0.5e-9;  // per element moved by a permutation
constexpr double kAccTime = 0.3e-9;   // per element of C read and written again by a summed loop step
constexpr double kParallelTime = 2e-6;  // an OpenMP region

// The fastest loop plan for the contraction sa,sb->sc, or use = false when none beats `base` (the time of the
// one-dgemm path). dimof: the size of each label; na, nb: elements of A and B.
template <class Dim>
inline GemmPlan plan_loop(const std::string& sa, const std::string& sb, const std::string& sc, Dim dimof, std::size_t na,
                          std::size_t nb, double base, std::size_t base_copies, int nt, int how) {
  GemmPlan best;
  best.cost = how >= 2 ? 1e300 : 0.95 * base;
  std::string labels;
  for (char ch : sa + sb)
    if (labels.find(ch) == std::string::npos) labels += ch;
  std::vector<std::string> loops;
  for (std::size_t i = 0; i < labels.size(); ++i) {
    loops.push_back(std::string(1, labels[i]));
    for (std::size_t j = i + 1; j < labels.size(); ++j) loops.push_back(std::string{labels[i], labels[j]});
  }
  auto count = [&](const std::string& s) {
    double x = 1;
    for (char ch : s) x *= (double)dimof(ch);
    return x;
  };
  for (std::string loop : loops) {
    // free loop labels first
    std::string lf = only(loop, sc), lk = without(loop, sc);
    loop = lf + lk;
    for (bool swap : {false, true}) {
      const std::string &sx = swap ? sb : sa, &sy = swap ? sa : sb;
      const std::string fxa = only(sx, sc), fya = only(sy, sc), ka = without(sx, sc);
      const std::string fx0 = without(fxa, loop), fy0 = without(fya, loop), k0 = without(ka, loop);
      std::string ofx, okx, oky, ofy;
      bool tx = false, ty = false, tyy = false;
      const bool vx = matrix_view(sx, loop, fx0, k0, ofx, okx, tx);
      const bool vy = matrix_view(sy, loop, k0, fy0, oky, ofy, tyy);
      ty = tyy;
      for (int c = 0; c < 4; ++c) {
        const bool cx = c & 1, cy = c & 2;
        if ((!cx && !vx) || (!cy && !vy)) continue;
        GemmPlan p;
        p.use = true, p.swap = swap, p.loop = loop, p.nfree = lf.size(), p.copyx = cx, p.copyy = cy;
        // contracted order: from an operand read as it is; both copied: as in X
        if (!cx && !cy && okx != oky) continue;
        p.k = !cx ? okx : !cy ? oky : only(sx, k0);
        p.fx = !cx ? ofx : only(sc, fx0);
        p.fy = !cy ? ofy : only(sc, fy0);
        p.tx = cx ? false : tx, p.ty = cy ? false : ty;
        p.xs = cx ? only(loop, sx) + p.fx + p.k : sx;
        p.ys = cy ? only(loop, sy) + p.k + p.fy : sy;
        std::string o1, o2;
        bool tc = false;
        p.order = matrix_view(sc, lf, p.fx, p.fy, o1, o2, tc) && o1 == p.fx && o2 == p.fy && !tc ? sc : lf + p.fx + p.fy;
        const double m = count(p.fx), n = count(p.fy), kk = count(p.k), blocks = count(lf), inner = count(lk);
        const std::size_t copies = (cx ? (swap ? nb : na) : 0) + (cy ? (swap ? na : nb) : 0) +
                                   (p.order != sc ? (std::size_t)(m * n * blocks) : 0);
        // no more temporary elements than the one-dgemm path (its copies and its permuted product)
        if (copies > base_copies) continue;
        if (how >= 2) {  // tests: every loop that copies less than the one-dgemm path, the fewest copies first
          if (copies >= base_copies) continue;
          p.cost = copies;
          p.mode = how == 3 ? 0 : blocks > 1 ? 1 : inner > 1 && m * n <= 65536 ? 2 : 0;
          if (p.cost < best.cost) best = p;
          continue;
        }
        const double tcopy = kCopyTime * copies, tacc = kAccTime * (inner - 1) * m * n * blocks;
        // mode 0
        double t = tcopy + tacc + blocks * inner * gemm_time_threaded(m, n, kk, nt), tm;
        int mode = 0;
        if (blocks > 1 && (tm = tcopy + kParallelTime + tacc / std::min<double>(nt, blocks) +
                                std::ceil(blocks / nt) * inner * gemm_time_single(m, n, kk)) < t)
          t = tm, mode = 1;
        if (blocks == 1 && inner > 1 && m * n <= 65536 && copies + std::min(inner, 16.0) * m * n <= base_copies) {
          const double nch = std::min(inner, 16.0);
          tm = tcopy + kParallelTime + kCopyTime * nch * m * n + std::ceil(nch / nt) * std::ceil(inner / nch) * gemm_time_single(m, n, kk);
          if (tm < t) t = tm, mode = 2;
        }
        if (t < best.cost) p.cost = t, p.mode = mode, best = p;
      }
    }
  }
  return best;
}
}  // namespace detail
namespace detail {
inline std::mutex& plan_mutex() {
  static std::mutex m;
  return m;
}
inline std::map<std::string, GemmPlan>& plan_cache() {
  static std::map<std::string, GemmPlan> c;
  return c;
}
// MKL keeps the packing buffers of a dgemm run on one thread per thread (fast memory manager): with the blocks of a
// loop on every thread that was 0.1 GB more peak RSS at memory_mb 1600 (benzene def2-SVP, 8 threads), at no
// measurable speed gain; give them back at the end of each parallel loop (each thread its own).
inline void free_thread_blas_buffers() {
#if defined(DUSK_BLAS_MKL)
  mkl_thread_free_buffers();
#endif
}
// The loop of a plan (see GemmPlan); C gets the labels p.order.
template <class Dim>
inline Tensor run_loop(const GemmPlan& p, const Tensor& A, const Tensor& B, const std::string& sa, const std::string& sb,
                       Dim dimof, double alpha) {
  const Tensor &X0 = p.swap ? B : A, &Y0 = p.swap ? A : B;
  const std::string &sx = p.swap ? sb : sa, &sy = p.swap ? sa : sb;
  Tensor xc, yc;
  const double *px = X0.d.data(), *py = Y0.d.data();
  if (p.copyx) xc = permute(X0, sx, p.xs), px = xc.d.data();
  if (p.copyy) yc = permute(Y0, sy, p.ys), py = yc.d.data();
  auto count = [&](const std::string& s) {
    std::size_t x = 1;
    for (char ch : s) x *= dimof(ch);
    return x;
  };
  auto stride = [&](const std::string& s, char ch) -> std::size_t {  // 0: ch not in s
    const auto q = s.find(ch);
    if (q == std::string::npos) return 0;
    std::size_t x = 1;
    for (std::size_t r = q + 1; r < s.size(); ++r) x *= dimof(s[r]);
    return x;
  };
  const std::size_t m = count(p.fx), n = count(p.fy), kk = count(p.k);
  // leading dimensions: the stride of the last label of the run stored first
  auto lead = [&](const std::string& s, const std::string& outer, std::size_t inner) {
    return outer.empty() ? std::max<std::size_t>(1, inner) : stride(s, outer.back());
  };
  const std::size_t ldx = p.tx ? lead(p.xs, p.k, m) : lead(p.xs, p.fx, kk);
  const std::size_t ldy = p.ty ? lead(p.ys, p.fy, kk) : lead(p.ys, p.k, n);
  const std::size_t ldc = lead(p.order, p.fx, n);
  Tensor C;
  for (char ch : p.order) C.dim.push_back(dimof(ch));
  const std::size_t nc = count(p.order);
  C.d = take(nc, false);
  const std::size_t nl = p.loop.size();
  std::size_t ld[2] = {1, 1}, sxl[2] = {0, 0}, syl[2] = {0, 0}, scl[2] = {0, 0};
  for (std::size_t q = 0; q < nl; ++q) {
    ld[q] = dimof(p.loop[q]);
    sxl[q] = stride(p.xs, p.loop[q]), syl[q] = stride(p.ys, p.loop[q]), scl[q] = stride(p.order, p.loop[q]);
  }
  std::size_t blocks = 1, inner = 1;
  for (std::size_t q = 0; q < nl; ++q) (q < p.nfree ? blocks : inner) *= ld[q];
  // offsets of loop step (block b, summed step s): values of the loop labels in mixed radix, free ones first
  auto offsets = [&](std::size_t b, std::size_t s, std::size_t& ox, std::size_t& oy, std::size_t& oc) {
    ox = oy = oc = 0;
    for (std::size_t q = nl; q-- > 0;) {
      std::size_t& idx = q < p.nfree ? b : s;
      const std::size_t v = idx % ld[q];
      idx /= ld[q];
      ox += v * sxl[q], oy += v * syl[q], oc += v * scl[q];
    }
  };
  const CBLAS_TRANSPOSE ta = p.tx ? CblasTrans : CblasNoTrans, tb = p.ty ? CblasTrans : CblasNoTrans;
  auto block = [&](std::size_t b, std::size_t s0, std::size_t s1, double* c, bool own) {
    for (std::size_t s = s0; s < s1; ++s) {
      std::size_t ox, oy, oc;
      offsets(b, s, ox, oy, oc);
      cblas_dgemm(CblasRowMajor, ta, tb, (int)m, (int)n, (int)kk, alpha, px + ox, (int)ldx, py + oy, (int)ldy,
                  s == s0 ? 0.0 : 1.0, c + (own ? 0 : oc), (int)(own ? n : ldc));
    }
  };
  {
    Timer tm("tn_gemm");
    if (p.mode == 0) {
      for (std::size_t b = 0; b < blocks; ++b) block(b, 0, inner, C.d.data(), false);
    } else if (p.mode == 1) {
      // BLAS on one thread per block: OpenBLAS's one global count must be set before the region (inside it ThreadScope
      // is a no-op and a pthreads OpenBLAS would thread each dgemm, serialised, on threads of its own); MKL per thread
      blas::ThreadScope serial_blas(1);
      OmpExceptions ex;
#pragma omp parallel
      {
        blas::ThreadScope one(1);
#pragma omp for schedule(dynamic)
        for (std::ptrdiff_t b = 0; b < (std::ptrdiff_t)blocks; ++b) ex.run([&] { block((std::size_t)b, 0, inner, C.d.data(), false); });
        free_thread_blas_buffers();
      }
      ex.rethrow();
    } else {
      // fixed chunks of the summed loop (independent of the thread count), each into its own m x n buffer
      const std::size_t nch = std::min<std::size_t>(inner, 16);
      std::vector<double> buf = take(nch * m * n, false);
      blas::ThreadScope serial_blas(1);  // as in mode 1
      OmpExceptions ex;
#pragma omp parallel
      {
        blas::ThreadScope one(1);
#pragma omp for schedule(dynamic)
        for (std::ptrdiff_t j = 0; j < (std::ptrdiff_t)nch; ++j)
          ex.run([&] { block(0, (std::size_t)j * inner / nch, ((std::size_t)j + 1) * inner / nch, buf.data() + (std::size_t)j * m * n, true); });
        free_thread_blas_buffers();
      }
      ex.rethrow();
      // C (order fx + fy or the output order: a matrix with leading dimension ldc) = the chunks summed in order
      for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) {
          double x = buf[i * n + j];
          for (std::size_t c = 1; c < nch; ++c) x += buf[(c * m + i) * n + j];
          C.d[i * ldc + j] = x;
        }
      give(std::move(buf));
    }
  }
  give(std::move(xc.d)), give(std::move(yc.d));
  return C;
}
}  // namespace detail

/// alpha * einsum("<a>,<b>-><c>", A, B); with B == nullptr a plain permutation "<a>-><c>". Every label is a free
/// label of one operand (in the output) or contracted between both; no label is shared by both operands and the output.
/// One dgemm. An operand that already is a matrix [free][contracted] or [contracted][free] goes into it as it is
/// (transposition flag), the result is written in place when the output order is that of the product; of the two
/// operand orders and the two orders of the contracted labels the one that copies the fewest elements is taken.
/// einsum_product: the product of einsum(spec, A, &B, alpha) before its last permutation, with its axes in the order
/// `order` (the output's free labels as the dgemm leaves them); einsum() is it permuted to the output's order.
inline Tensor einsum_product(const std::string& spec, const Tensor& A, const Tensor& Bref, double alpha, std::string& order) {
  const Tensor* B = &Bref;
  const auto arrow = spec.find("->");
  const std::string sc = spec.substr(arrow + 2);
  const auto comma = spec.find(',');
  const std::string sa = spec.substr(0, comma), sb = spec.substr(comma + 1, arrow - comma - 1);
  std::string fa, fb, ka, kb;  // free labels of A and B, contracted labels in the order of A and of B
  for (char ch : sa) {
    const bool inb = sb.find(ch) != std::string::npos, inc = sc.find(ch) != std::string::npos;
    if (inb && inc) throw std::logic_error("tn::einsum: batch label in " + spec);
    if (inc) fa += ch;
    else if (inb) ka += ch;
    else throw std::logic_error("tn::einsum: summed label in " + spec);
  }
  for (char ch : sb)
    if (sc.find(ch) != std::string::npos) fb += ch;
    else if (sa.find(ch) == std::string::npos) throw std::logic_error("tn::einsum: summed label in " + spec);
    else kb += ch;
  if (fa.size() + fb.size() != sc.size()) throw std::logic_error("tn::einsum: output labels in " + spec);
  auto dimof = [&](char ch) { const auto p = sa.find(ch); return p != std::string::npos ? A.dim[p] : B->dim[sb.find(ch)]; };
  auto count = [&](const std::string& s) {
    std::size_t x = 1;
    for (char ch : s) x *= dimof(ch);
    return x;
  };
  const std::size_t na = count(fa), nb = count(fb), kk = count(ka);
  // a plan: rows from X (A, or B if swap), columns from the other operand, contracted labels in the order k
  struct Plan {
    bool swap;
    const std::string* k;
    std::size_t cost;  // elements copied by permutations
  };
  auto cost_of = [&](bool swap, const std::string& k) {
    const std::string &sx = swap ? sb : sa, &sy = swap ? sa : sb, &fx = swap ? fb : fa, &fy = swap ? fa : fb;
    std::size_t c = 0;
    if (sx != fx + k && sx != k + fx) c += (swap ? B->d.size() : A.d.size());
    if (sy != k + fy && sy != fy + k) c += (swap ? A.d.size() : B->d.size());
    if (sc != fx + fy) c += na * nb;
    return c;
  };
  Plan best{false, &ka, cost_of(false, ka)};
  for (const Plan& p : {Plan{false, &kb, 0}, Plan{true, &ka, 0}, Plan{true, &kb, 0}}) {
    const std::size_t c = cost_of(p.swap, *p.k);
    if (c < best.cost) best = {p.swap, p.k, c};
  }
  const Tensor &X = best.swap ? *B : A, &Y = best.swap ? A : *B;
  const std::string &sx = best.swap ? sb : sa, &sy = best.swap ? sa : sb, &fx = best.swap ? fb : fa, &fy = best.swap ? fa : fb;
  const std::string& k = *best.k;
  const std::size_t m = best.swap ? nb : na, n = best.swap ? na : nb;
  // an operand that is not one matrix: a loop of dgemms on strided views of it may be faster than its copy
  if (strided_gemm != 0 && m * n * kk != 0 && best.cost > (sc != fx + fy ? na * nb : 0)) {
#ifdef _OPENMP
    const int nt = omp_in_parallel() ? 1 : omp_get_max_threads();
#else
    const int nt = 1;
#endif
    std::string key = spec + '|' + std::to_string(strided_gemm) + '|' + std::to_string(nt);
    for (std::size_t x : A.dim) key += ',' + std::to_string(x);
    key += ';';
    for (std::size_t x : B->dim) key += ',' + std::to_string(x);
    detail::GemmPlan p;
    bool found = false;
    {
      std::lock_guard<std::mutex> lk(detail::plan_mutex());
      const auto it = detail::plan_cache().find(key);
      if (it != detail::plan_cache().end()) p = it->second, found = true;
    }
    if (!found) {
      const double base = detail::kCopyTime * (double)best.cost + detail::gemm_time_threaded((double)m, (double)n, (double)kk, nt);
      p = detail::plan_loop(sa, sb, sc, dimof, A.d.size(), B->d.size(), base, best.cost, nt, strided_gemm);
      std::lock_guard<std::mutex> lk(detail::plan_mutex());
      detail::plan_cache().emplace(key, p);
    }
    if (p.use) {
      order = p.order;
      return detail::run_loop(p, A, *B, sa, sb, dimof, alpha);
    }
  }

  Tensor C;
  for (char ch : fx) C.dim.push_back(dimof(ch));
  for (char ch : fy) C.dim.push_back(dimof(ch));
  C.d = take(m * n, m * n * kk == 0);
  if (m * n * kk != 0) {
    Tensor xc, yc;  // permuted copies, where needed
    const double *px = X.d.data(), *py = Y.d.data();
    bool tx = false, ty = false;  // stored transposed: X as [k][fx], Y as [fy][k]
    if (sx == fx + k) tx = false;
    else if (sx == k + fx) tx = true;
    else xc = permute(X, sx, fx + k), px = xc.d.data();
    if (sy == k + fy) ty = false;
    else if (sy == fy + k) ty = true;
    else yc = permute(Y, sy, k + fy), py = yc.d.data();
    Timer tm("tn_gemm");
    cblas_dgemm(CblasRowMajor, tx ? CblasTrans : CblasNoTrans, ty ? CblasTrans : CblasNoTrans, (int)m, (int)n, (int)kk, alpha, px,
                (int)(tx ? m : kk), py, (int)(ty ? kk : n), 0.0, C.d.data(), (int)n);
    give(std::move(xc.d)), give(std::move(yc.d));
  }
  order = fx + fy;
  return C;
}
inline Tensor einsum(const std::string& spec, const Tensor& A, const Tensor* B, double alpha) {
  if (reference_kernels) return einsum_reference(spec, A, B, alpha);
  const auto arrow = spec.find("->");
  const std::string sc = spec.substr(arrow + 2);
  if (!B) {
    Tensor C = permute(A, spec.substr(0, arrow), sc);
    scale(C.d, alpha);
    return C;
  }
  std::string order;
  Tensor C = einsum_product(spec, A, *B, alpha, order);
  if (sc != order) {
    Tensor P = permute(C, order, sc);
    give(std::move(C.d));
    C = std::move(P);
  }
  return C;
}

// A constant tensor not held in memory: slices(k0, nk) gives the rows k0 .. k0+nk-1 of its first axis as a tensor
// [nk][...]; `batch` rows are read at a time.
struct Streamed {
  std::vector<std::size_t> dim;
  std::function<Tensor(std::size_t, std::size_t)> slices;
  std::size_t batch = 1;
  // or (slices unset) made per slice from the same slices of `base`: read() gives them either way, and
  // Tape::ein_streamed reads the base once for all constants made from it
  std::shared_ptr<const Streamed> base;
  std::function<Tensor(const Tensor&)> derive;
};
inline Tensor read(const Streamed& S, std::size_t k0, std::size_t nk) {
  return S.base ? S.derive(read(*S.base, k0, nk)) : S.slices(k0, nk);
}

// The rows k0 .. k0+nk-1 of axis `axis` of X, and their sum back into `out` (the inverse).
inline Tensor slice_axis(const Tensor& X, std::size_t axis, std::size_t k0, std::size_t nk) {
  std::size_t outer = 1, inner = 1;
  for (std::size_t d = 0; d < axis; ++d) outer *= X.dim[d];
  for (std::size_t d = axis + 1; d < X.dim.size(); ++d) inner *= X.dim[d];
  Tensor Y;
  Y.dim = X.dim;
  Y.dim[axis] = nk;
  Y.d = take(outer * nk * inner, false);  // written whole below
  for (std::size_t o = 0; o < outer; ++o)
    std::copy_n(X.d.data() + (o * X.dim[axis] + k0) * inner, nk * inner, Y.d.data() + o * nk * inner);
  return Y;
}
inline void add_axis(Tensor& out, std::size_t axis, std::size_t k0, const Tensor& part) {
  std::size_t outer = 1, inner = 1;
  for (std::size_t d = 0; d < axis; ++d) outer *= out.dim[d];
  for (std::size_t d = axis + 1; d < out.dim.size(); ++d) inner *= out.dim[d];
  const std::size_t nk = part.dim[axis];
  for (std::size_t o = 0; o < outer; ++o) {
    const double* s = part.d.data() + o * nk * inner;
    double* d = out.d.data() + (o * out.dim[axis] + k0) * inner;
    for (std::size_t m = 0; m < nk * inner; ++m) d[m] += s[m];
  }
}

// einsum(spec, C, X) for a streamed C, one batch of its first axis at a time: the batch's share of X (if X carries
// that index) and of the output (if the output carries it, else the shares are summed).
// its output (zero) for C of shape cdim, and the share of the batch Ck (rows k0.. of C) added into it
inline std::vector<std::size_t> streamed_out_dim(const std::string& spec, const std::vector<std::size_t>& cdim,
                                                 const std::vector<std::size_t>& xdim) {
  const std::size_t comma = spec.find(','), arrow = spec.find("->");
  const std::string sa = spec.substr(0, comma), sb = spec.substr(comma + 1, arrow - comma - 1), sc = spec.substr(arrow + 2);
  std::vector<std::size_t> od;
  for (char L : sc) od.push_back(sa.find(L) != std::string::npos ? cdim[sa.find(L)] : xdim[sb.find(L)]);
  return od;
}
inline Tensor streamed_out(const std::string& spec, const std::vector<std::size_t>& cdim, const Tensor& X) {
  return make(streamed_out_dim(spec, cdim, X.dim));
}
// out(to) += part(from) on the rows k0 .. of axis `axis` of out (add_axis with the permutation folded in)
inline void permute_add_axis(Tensor& out, std::size_t axis, std::size_t k0, const Tensor& part, const std::string& from,
                             const std::string& to) {
  if (from == to || reference_kernels) {
    if (from == to) return add_axis(out, axis, k0, part);
    return add_axis(out, axis, k0, permute(part, from, to));
  }
  if (out.dim.size() != to.size() || out.dim.size() > 8) throw std::logic_error("tn::permute_add_axis: rank mismatch");
  Timer tm("tn_permute");
  std::size_t os[8];
  row_major_strides(out.dim, os);
  permute_kernel<true>(part.d.data(), part.dim, from, to, out.d.data() + k0 * os[axis], os);
}
// The share of the batch Ck added into `out`. When the streamed label is summed (not in the output) the shares are
// added in the order of their product (`order`: empty before the first batch, which sets it and reshapes the zero
// `out` to it), and streamed_finish puts the sum in the output's order once instead of permuting every share: the
// same additions in the same order, bit for bit.
inline void streamed_add(const std::string& spec, const Tensor& Ck, std::size_t k0, const Tensor& X, Tensor& out, std::string& order) {
  const std::size_t comma = spec.find(','), arrow = spec.find("->");
  const std::string sb = spec.substr(comma + 1, arrow - comma - 1), sc = spec.substr(arrow + 2);
  const std::size_t xa = sb.find(spec[0]), oa = sc.find(spec[0]), nk = Ck.dim[0];
  Tensor Xk;
  if (xa != std::string::npos) Xk = slice_axis(X, xa, k0, nk);
  const Tensor& Xu = xa != std::string::npos ? Xk : X;
  if (reference_kernels) {
    const Tensor part = einsum(spec, Ck, &Xu, 1.0);
    if (oa == std::string::npos) axpy(1.0, part.d, out.d);
    else add_axis(out, oa, k0, part);
    return;
  }
  std::string po;
  Tensor part = einsum_product(spec, Ck, Xu, 1.0, po);
  if (oa != std::string::npos) {
    permute_add_axis(out, oa, k0, part, po, sc);
  } else {
    if (order.empty()) order = po, out.dim = part.dim;  // out is still zero: only its shape changes
    if (po == order) axpy(1.0, part.d, out.d);
    else permute_add(part, po, order, out);
  }
  give(std::move(part.d));  // back to the pool, as einsum gave its product back after permuting it (the next batch's slices)
}
inline void streamed_finish(const std::string& spec, Tensor& out, const std::string& order) {
  const std::string sc = spec.substr(spec.find("->") + 2);
  if (order.empty() || order == sc) return;
  Tensor P = permute(out, order, sc);
  give(std::move(out.d));
  out = std::move(P);
}
inline Tensor streamed_einsum(const std::string& spec, const Streamed& C, const Tensor& X) {
  Timer tm("tn_streamed");
  Tensor out = streamed_out(spec, C.dim, X);
  std::string order;
  for (std::size_t k0 = 0; k0 < C.dim[0]; k0 += C.batch) {
    const std::size_t nk = std::min(C.batch, C.dim[0] - k0);
    streamed_add(spec, read(C, k0, nk), k0, X, out, order);
  }
  streamed_finish(spec, out, order);
  return out;
}

/// Values of every intermediate and the recorded operations; backward() fills g with d(out)/d(var) for the leaves
/// (variables made by leaf() / stream_leaf()). The gradient of an operation's result is given back as soon as that
/// operation's backward step has used it (it is complete then: only operations recorded later read the result), so
/// after backward() g of every non-leaf variable is empty.
///
/// Passes (the CCSD amplitude iterations evaluate the same chain of operations again and again, and only the last
/// evaluation is differentiated): begin_plan() .. end_plan(outputs) runs the chain once without computing anything and
/// keeps its structure (how often each result is read, which values a backward step reads); a pass begin_pass(mode)
/// .. end_pass() of the same chain, from the same variable count, then gives every result back after its last read
/// in the pass. Pass::Forward records nothing (no backward() afterwards); Pass::Lean records and keeps the values a
/// backward step reads (what release_unread_values would keep). The outputs are always kept. A sum whose first term
/// is read for the last time takes over that term's buffer instead of copying it.
struct Tape {
  struct Op {
    std::string spec;
    int a, b, out;
    double alpha;
    std::vector<std::pair<int, double>> terms;  // non-empty: out = sum coef * v[var]
    std::function<Tensor(const Tensor&)> adjoint;  // set: out = F(v[a]) for a linear F (lin), g[a] += F^T(g[out])
    std::function<void(Tape&)> custom;              // set: the whole backward step of this op (ein_streamed)
    std::vector<int> outs;                          // custom: its results
  };
  enum class Pass {
    Record,   ///< values computed and kept, operations recorded (outside begin_plan / begin_pass)
    Plan,     ///< begin_plan: nothing computed (results are empty tensors), operations recorded
    Forward,  ///< values computed, nothing recorded; each result given back after its last read
    Lean      ///< values computed, operations recorded; each result not read by a backward step given back after its last read
  };
  std::vector<Tensor> v, g;
  std::vector<char> nograd;  // leaves whose derivative is not wanted (the integrals)
  // set by backward(): the variable depends on a leaf whose derivative is wanted. Results of operations on the integrals
  // alone (permuted or combined copies of them) are not, and their derivatives are not formed (the spin-blocked
  // residual has many such copies; their derivatives were outer products of o v^3 in every Lambda iteration)
  std::vector<char> live;
  std::map<int, std::shared_ptr<const Streamed>> streamed;  // constants not in memory (v[id] empty), see stream_leaf
  std::vector<Op> ops;

  int leaf(Tensor t, bool grad = true) {
    v.push_back(std::move(t));
    nograd.resize(v.size(), 0);
    nograd.back() = !grad;
    return static_cast<int>(v.size()) - 1;
  }
  /// bytes of the values held (every variable; after the constants are loaded: the integral blocks in memory)
  double bytes() const {
    double b = 0;
    for (const Tensor& x : v) b += 8.0 * double(x.d.size());
    return b;
  }
  /// forget everything recorded after the first `base` variables (the constants); ends a pass (the plan is kept)
  void reset(std::size_t base) {
    for (std::size_t k = base; k < v.size(); ++k) give(std::move(v[k].d));
    v.resize(base);
    nograd.resize(base);
    ops.clear();
    for (Tensor& x : g) give(std::move(x.d));
    g.clear();
    frozen_nograd_.clear();
    if (mode_ == Pass::Plan) plan_ = PassPlan{};
    mode_ = Pass::Record;
    forward_only_ = in_pass_ = false;
  }

  /// Starts the symbolic run of a pass (see the struct): until end_plan() operations record their structure and
  /// compute nothing; leaf() works as always. The code in between must not read the values of operation results.
  void begin_plan() {
    if (mode_ != Pass::Record || in_pass_) throw std::logic_error("tn::Tape::begin_plan: inside a pass");
    recording();
    plan_ = PassPlan{};
    plan_.begin = v.size(), plan_.ops_begin = ops.size();
    mode_ = Pass::Plan;
  }
  /// Ends the symbolic run: keeps the read counts and what a backward step reads (with the nograd flags of now);
  /// `outputs` (what the caller reads after a pass) are never given back. Then forgets the run's variables and
  /// operations, so the state is that of begin_plan().
  void end_plan(const std::vector<int>& outputs) {
    if (mode_ != Pass::Plan) throw std::logic_error("tn::Tape::end_plan: no begin_plan");
    PassPlan& P = plan_;
    P.end = v.size(), P.ops_end = ops.size();
    const std::size_t n = P.end - P.begin;
    P.uses.resize(n, 0), P.result.resize(n, 0), P.bytes.resize(n, 0), P.out.assign(n, 0), P.keep.assign(n, 0);
    const std::vector<char> rd = read_by_backward();
    for (std::size_t i = 0; i < n; ++i) P.keep[i] = rd[P.begin + i];
    for (int o : outputs)
      if (o >= 0 && std::size_t(o) >= P.begin && std::size_t(o) < P.end) P.out[o - P.begin] = 1;
    for (std::size_t k = P.begin; k < v.size(); ++k) give(std::move(v[k].d));
    v.resize(P.begin), nograd.resize(P.begin), ops.resize(P.ops_begin);
    streamed.erase(streamed.lower_bound(int(P.begin)), streamed.end());
    mode_ = Pass::Record;
  }
  /// Starts a pass (Pass::Forward or Pass::Lean) that runs the chain of the last plan from the same state.
  void begin_pass(Pass mode) {
    if (mode != Pass::Forward && mode != Pass::Lean) throw std::logic_error("tn::Tape::begin_pass: mode is Forward or Lean");
    if (mode_ != Pass::Record || in_pass_ || plan_.end == 0 || v.size() != plan_.begin || ops.size() != plan_.ops_begin)
      throw std::logic_error("tn::Tape::begin_pass: no plan for this state");
    recording();
    left_ = plan_.uses;
    live_bytes_ = peak_bytes_ = 0;
    mode_ = keep_pass_values ? Pass::Record : mode;
    in_pass_ = true;
  }
  /// Ends the pass; throws when it did not follow the plan. After a Forward pass backward() throws until reset().
  void end_pass() {
    if (!in_pass_) throw std::logic_error("tn::Tape::end_pass: no begin_pass");
    in_pass_ = false;
    if (v.size() != plan_.end || (mode_ != Pass::Forward && ops.size() != plan_.ops_end))
      throw std::logic_error("tn::Tape::end_pass: the pass did not follow its plan");
    forward_only_ = mode_ == Pass::Forward;
    mode_ = Pass::Record;
  }
  /// most bytes of operation results held at once during the last pass
  double pass_peak_bytes() const { return peak_bytes_; }
  /// most bytes of operation results a pass of the last plan holds at once (`mode` Forward or Lean, from the shapes in
  /// the plan; a buffer a sum takes over counted twice, the temporaries inside einsum not at all)
  double planned_peak_bytes(Pass mode) const {
    std::vector<int> left = plan_.uses;
    double live = 0, peak = 0;
    for (int e : plan_.events) {
      if (e > 0) {
        live += plan_.bytes[e - 1], peak = std::max(peak, live);
        continue;
      }
      const std::size_t i = std::size_t(-e - 1);
      if (--left[i] == 0 && plan_.result[i] && !plan_.out[i] && !(mode == Pass::Lean && plan_.keep[i])) live -= plan_.bytes[i];
    }
    return peak;
  }

  /// A constant read in slices of its first axis instead of held (integrals on disk): ein() with it as one operand
  /// streams it (streamed_einsum) and records a lin node whose adjoint streams it again. No perm() of it.
  int stream_leaf(std::shared_ptr<const Streamed> s) {
    const int id = leaf(Tensor{}, false);
    streamed[id] = std::move(s);
    return id;
  }
  int ein(const std::string& spec, int a, int b, double alpha = 1.0) {
    recording();
    if (streamed.count(a) || (b >= 0 && streamed.count(b))) {
      if (b < 0 || (streamed.count(a) && streamed.count(b))) throw std::logic_error("tn::Tape::ein: unsupported use of a streamed constant");
      const std::size_t comma = spec.find(','), arrow = spec.find("->");
      std::string sa = spec.substr(0, comma), sb = spec.substr(comma + 1, arrow - comma - 1);
      const std::string sc = spec.substr(arrow + 2);
      int s = a, x = b;
      if (!streamed.count(a)) std::swap(sa, sb), s = b, x = a;  // the streamed operand first
      const std::string fwd = sa + "," + sb + "->" + sc, adj = sa + "," + sc + "->" + sb;
      const std::shared_ptr<const Streamed> S = streamed.at(s);
      auto scaled = [alpha](Tensor t) {
        if (alpha != 1.0) scale(t.d, alpha);
        return t;
      };
      return lin_(x, [S, fwd, scaled](const Tensor& X) { return scaled(streamed_einsum(fwd, *S, X)); },
                  [S, adj, scaled](const Tensor& G) { return scaled(streamed_einsum(adj, *S, G)); },
                  mode_ == Pass::Plan ? streamed_out_dim(fwd, S->dim, v[x].dim) : std::vector<std::size_t>{});
    }
    Tensor c;
    if (mode_ != Pass::Plan) {
      c = tn::einsum(spec, v[a], b >= 0 ? &v[b] : nullptr, alpha);
    } else {  // only the shape
      const std::size_t arrow = spec.find("->"), comma = b >= 0 ? spec.find(',') : arrow;
      const std::string sa = spec.substr(0, comma), sb = b >= 0 ? spec.substr(comma + 1, arrow - comma - 1) : std::string();
      for (char L : spec.substr(arrow + 2))
        c.dim.push_back(sa.find(L) != std::string::npos ? v[a].dim[sa.find(L)] : v[b].dim[sb.find(L)]);
    }
    const int o = result(std::move(c));
    record({spec, a, b, o, alpha, {}, {}, {}, {}});
    use(a);
    if (b >= 0) use(b);
    return o;
  }
  int perm(const std::string& spec, int a, double alpha = 1.0) { return ein(spec, a, -1, alpha); }
  /// out = F(v[a]) for a linear map F given as a function (for operands that are not tensors in memory, e.g. integrals
  /// read from disk); `adjoint` is F^T for the backward pass (F itself when F is symmetric). In a plan the result is
  /// taken to have v[a]'s shape (for planned_peak_bytes).
  int lin(int a, const std::function<Tensor(const Tensor&)>& F, std::function<Tensor(const Tensor&)> adjoint) {
    return lin_(a, F, std::move(adjoint), {});
  }
  struct StreamTerm {
    int c;             // a constant, streamed or in memory
    std::string spec;  // "c,x->out", c first
    int x;
  };
  /// ein(spec, c, x) for each term. The streamed constants among them must share one base stream (Streamed::base);
  /// their terms are done in one pass through it, forward and adjoint, so each batch is read once for all of them.
  std::vector<int> ein_streamed(const std::vector<StreamTerm>& terms) {
    recording();
    std::vector<int> out(terms.size());
    std::vector<std::size_t> grp;
    std::shared_ptr<const Streamed> root;
    for (std::size_t t = 0; t < terms.size(); ++t) {
      if (!streamed.count(terms[t].c)) {
        out[t] = ein(terms[t].spec, terms[t].c, terms[t].x);
        continue;
      }
      std::shared_ptr<const Streamed> r = streamed.at(terms[t].c);
      while (r->base) r = r->base;
      if (root && r != root) throw std::logic_error("tn::Tape::ein_streamed: streamed constants of different streams");
      root = r;
      grp.push_back(t);
    }
    if (grp.empty()) return out;
    // one pass over the root's batches for the contractions spec[w](C[w], X[w]) added into res[w]; per batch every
    // derived constant is made once
    auto pass = [root](const std::vector<const Streamed*>& C, const std::vector<std::string>& spec,
                       const std::vector<const Tensor*>& X, std::vector<Tensor>& res) {
      Timer timer("tn_streamed");
      std::vector<std::string> order(C.size());
      for (std::size_t k0 = 0; k0 < root->dim[0]; k0 += root->batch) {
        const std::size_t nk = std::min(root->batch, root->dim[0] - k0);
        std::map<const Streamed*, Tensor> made;
        made[root.get()] = read(*root, k0, nk);
        std::function<const Tensor&(const Streamed*)> get = [&](const Streamed* S) -> const Tensor& {
          auto it = made.find(S);
          if (it != made.end()) return it->second;
          Tensor d = S->derive(get(S->base.get()));
          return made[S] = std::move(d);
        };
        for (std::size_t w = 0; w < C.size(); ++w) streamed_add(spec[w], get(C[w]), k0, *X[w], res[w], order[w]);
        for (auto& [S, t] : made) give(std::move(t.d));  // the next batch's slices take them from the pool
      }
      for (std::size_t w = 0; w < C.size(); ++w) streamed_finish(spec[w], res[w], order[w]);
    };
    std::vector<const Streamed*> C;
    std::vector<std::string> spec;
    std::vector<const Tensor*> X;
    std::vector<int> xs;
    std::vector<Tensor> res(grp.size());
    for (std::size_t t : grp) {
      C.push_back(streamed.at(terms[t].c).get());
      spec.push_back(terms[t].spec);
      X.push_back(&v[terms[t].x]);
      xs.push_back(terms[t].x);
      if (mode_ != Pass::Plan) res[xs.size() - 1] = streamed_out(terms[t].spec, C.back()->dim, v[terms[t].x]);
      else res[xs.size() - 1].dim = streamed_out_dim(terms[t].spec, C.back()->dim, v[terms[t].x].dim);
    }
    if (mode_ != Pass::Plan) pass(C, spec, X, res);
    std::vector<int> outs;
    for (std::size_t w = 0; w < grp.size(); ++w) outs.push_back(out[grp[w]] = result(std::move(res[w])));
    // backward: g[x] += the adjoint contraction with g[out], again in one pass
    std::vector<std::shared_ptr<const Streamed>> keep;  // the Streamed pointers above stay valid with the op
    for (std::size_t t : grp) keep.push_back(streamed.at(terms[t].c));
    record({"", -1, -1, -1, 1.0, {}, {}, [keep, spec, xs, outs, pass](Tape& T) {
      std::vector<const Streamed*> Ca;
      std::vector<std::string> sa;
      std::vector<const Tensor*> G;
      std::vector<int> to;
      std::vector<Tensor> r;
      for (std::size_t w = 0; w < keep.size(); ++w) {
        if (T.g[outs[w]].d.empty() || T.nograd[xs[w]]) continue;
        const std::string& s = spec[w];
        const std::size_t comma = s.find(','), arrow = s.find("->");
        sa.push_back(s.substr(0, comma) + "," + s.substr(arrow + 2) + "->" + s.substr(comma + 1, arrow - comma - 1));
        Ca.push_back(keep[w].get());
        G.push_back(&T.g[outs[w]]);
        to.push_back(xs[w]);
        r.push_back(streamed_out(sa.back(), keep[w]->dim, T.g[outs[w]]));
      }
      if (!Ca.empty()) {
        pass(Ca, sa, G, r);
        for (std::size_t w = 0; w < r.size(); ++w) T.acc(to[w], std::move(r[w]));
      }
      for (int o : outs) T.release_grad(o);  // complete and used: nothing reads it again
    }, outs});
    for (int x : xs) use(x);
    return out;
  }
  int add(std::initializer_list<std::pair<int, double>> terms) { return sum(std::vector<std::pair<int, double>>(terms)); }
  /// add() for a list made at run time (at least one term)
  int sum(const std::vector<std::pair<int, double>>& terms) {
    recording();
    Timer tm("tn_add");
    Tensor c;
    if (mode_ == Pass::Plan) {
      c.dim = v[terms[0].first].dim;
    } else if (reference_kernels) {
      c = make(v[terms.begin()->first].dim);
      for (const auto& [var, coef] : terms) {
        if (v[var].d.size() != c.d.size()) throw std::logic_error("tn::Tape::add: shape mismatch");
        for (std::size_t i = 0; i < c.d.size(); ++i) c.d[i] += coef * v[var].d[i];
      }
    } else {
      // the sum starts from the first term: copied, or its buffer taken over when this is its last read in a pass.
      // Else the second term's buffer when that is free and both coefficients are powers of two: then c0 x0 and
      // c1 x1 are exact and c1 x1 + c0 x0 rounds as c0 x0 + c1 x1 (the sum is bit for bit the copying one)
      std::size_t s = 0;
      bool own = takeable(terms[0].first);
      if (!own && terms.size() > 1 && terms[1].first != terms[0].first && takeable(terms[1].first) &&
          pow2(terms[0].second) && pow2(terms[1].second))
        s = 1, own = true;
      const int sv = terms[s].first;
      c.dim = v[sv].dim;
      if (own) {
        live_bytes_ -= 8.0 * double(v[sv].d.size());  // counted again as the result's
        c.d = std::move(v[sv].d);
        v[sv].d = std::vector<double>();
      } else {
        c.d = copy_of(v[sv].d);
      }
      scale(c.d, terms[s].second);
      for (std::size_t t = 0; t < terms.size(); ++t) {
        if (t == s) continue;
        const auto& [var, coef] = terms[t];
        if (v[var].d.size() != c.d.size()) throw std::logic_error("tn::Tape::add: shape mismatch");
        axpy(coef, v[var].d, c.d);
      }
    }
    const int o = result(std::move(c));
    record({"", -1, -1, o, 1.0, terms, {}, {}, {}});
    for (const auto& t : terms) use(t.first);
    return o;
  }

  /// g[var] += t (in backward)
  void acc(int var, Tensor&& t) {
    if (nograd[var] || !live[var]) return;
    if (g[var].d.empty()) g[var] = std::move(t);
    else if (reference_kernels) for (std::size_t i = 0; i < t.d.size(); ++i) g[var].d[i] += t.d[i];
    else axpy(1.0, t.d, g[var].d), give(std::move(t.d));
  }
  /// Gives back the values of operation results that no backward step reads, for a tape whose recording is finished
  /// and that is only differentiated from now on (the Lambda iterations and the density pass hold every intermediate
  /// of the last residual). backward() reads values only in two-operand contractions, the one operand's value for the
  /// other's gradient; a result used only in sums, permutations, linear maps and streamed contractions, or only with
  /// operands that never get a gradient (the multipliers, the integrals), is not read again. Leaves keep their values.
  /// Until reset(): no more recording, and no leaf's nograd may be switched off (both throw std::logic_error).
  /// Returns the bytes given back.
  double release_unread_values() {
    if (forward_only_) throw std::logic_error("tn::Tape::release_unread_values: after a Forward pass");
    std::vector<char> result(v.size(), 0);
    const std::vector<char> read = read_by_backward();
    for (const Op& op : ops) {
      if (op.custom)
        for (int o : op.outs) result[o] = 1;
      else
        result[op.out] = 1;
    }
    double freed = 0;
    for (std::size_t k = 0; k < v.size(); ++k)
      if (result[k] && !read[k] && !v[k].d.empty()) {
        freed += 8.0 * double(v[k].d.size());
        give(std::move(v[k].d));
        v[k].d = std::vector<double>();  // also when it was too small for the pool
      }
    frozen_nograd_ = nograd;
    return freed;
  }
  /// gives back the gradient of `var` (in backward, once its last reader is done)
  void release_grad(int var) {
    give(std::move(g[var].d));
    g[var] = Tensor{};
  }
  /// `out` must be a scalar. Afterwards g holds the gradients of the leaves only (see the struct).
  void backward(int out) {
    if (forward_only_ || mode_ != Pass::Record || in_pass_) throw std::logic_error("tn::Tape::backward: after a Forward pass or inside a pass");
    Timer tm("tn_backward");  // its exclusive time: the sums of gradients
    for (Tensor& x : g) give(std::move(x.d));
    g.assign(v.size(), Tensor{});
    g[out] = make({}, 1.0);
    for (std::size_t k = 0; k < frozen_nograd_.size(); ++k)
      if (frozen_nograd_[k] && !nograd[k])
        throw std::logic_error("tn::Tape::backward: a leaf's derivative switched on after release_unread_values");
    mark_live();
    // ops in reverse order: when op n is reached every reader of its result (all recorded after it) has added to
    // g[op.out], and op n is the last to read it; it is given back right after, which bounds the gradients held at once
    // by those of the results not yet reached instead of all of them (the Lambda iterations' peak)
    for (std::size_t n = ops.size(); n-- > 0;) {
      const Op& op = ops[n];
      if (op.custom) {
        op.custom(*this);  // gives back its results' gradients itself
        continue;
      }
      if (g[op.out].d.empty()) continue;
      backward_step(op);
      release_grad(op.out);
    }
  }

 private:
  // the structure of one pass, from the symbolic run (begin_plan .. end_plan); indices relative to `begin`
  struct PassPlan {
    std::size_t begin = 0, end = 0, ops_begin = 0, ops_end = 0;  // variables [begin, end), operations recorded
    std::vector<int> uses;                // reads of the variable by operations of the pass
    std::vector<char> result, keep, out;  // made by an operation; read by a backward step; an output
    std::vector<double> bytes;            // of a result
    std::vector<int> events;              // in order: i + 1 result i made, -(i + 1) variable i read
  };
  std::vector<char> frozen_nograd_;  // nograd when release_unread_values ran (empty: it did not since reset)
  Pass mode_ = Pass::Record;
  bool forward_only_ = false;  // the last pass was a Forward one: nothing to differentiate
  bool in_pass_ = false;       // between begin_pass and end_pass
  PassPlan plan_;
  std::vector<int> left_;  // in a pass: reads still to come
  double live_bytes_ = 0, peak_bytes_ = 0;

  /// lin(); plan_dim: the result's shape in a plan (empty: v[a]'s)
  int lin_(int a, const std::function<Tensor(const Tensor&)>& F, std::function<Tensor(const Tensor&)> adjoint,
           std::vector<std::size_t> plan_dim) {
    recording();
    Tensor c;
    if (mode_ != Pass::Plan) c = F(v[a]);
    else c.dim = plan_dim.empty() ? v[a].dim : std::move(plan_dim);
    const int o = result(std::move(c));
    record({"", a, -1, o, 1.0, {}, std::move(adjoint), {}, {}});
    use(a);
    return o;
  }
  void recording() const {
    if (!frozen_nograd_.empty()) throw std::logic_error("tn::Tape: recording after release_unread_values");
  }
  static bool pow2(double x) {
    int e = 0;
    return x != 0.0 && std::abs(std::frexp(x, &e)) == 0.5;
  }
  /// a new operation result (bookkeeping of the plan or the pass)
  int result(Tensor t) {
    const std::size_t i = v.size() - plan_.begin;
    if (mode_ == Pass::Plan) {
      if (plan_.result.size() <= i) plan_.result.resize(i + 1, 0), plan_.bytes.resize(i + 1, 0);
      plan_.result[i] = 1;
      double n = 1;
      for (std::size_t x : t.dim) n *= double(x);
      plan_.bytes[i] = 8.0 * n;
      plan_.events.push_back(int(i) + 1);
    } else if (mode_ != Pass::Record) {
      if (v.size() >= plan_.end || !plan_.result[i]) throw std::logic_error("tn::Tape: the pass does not follow its plan");
      live_bytes_ += 8.0 * double(t.d.size());
      peak_bytes_ = std::max(peak_bytes_, live_bytes_);
    }
    return leaf(std::move(t), true);
  }
  void record(Op op) {
    if (mode_ != Pass::Forward) ops.push_back(std::move(op));
  }
  /// result k of this pass is given back after its last read
  bool freeable(std::size_t i) const { return plan_.result[i] && !plan_.out[i] && !(mode_ == Pass::Lean && plan_.keep[i]); }
  /// the read of v[k] now is its last one in this pass and it is given back after it
  bool takeable(int k) const {
    if (mode_ != Pass::Forward && mode_ != Pass::Lean) return false;
    if (std::size_t(k) < plan_.begin) return false;
    const std::size_t i = std::size_t(k) - plan_.begin;
    return left_[i] == 1 && freeable(i);
  }
  /// one read of v[k] by an operation (after the operation): counted in a plan, given back after the last in a pass
  void use(int k) {
    if (mode_ == Pass::Record || std::size_t(k) < plan_.begin) return;
    const std::size_t i = std::size_t(k) - plan_.begin;
    if (mode_ == Pass::Plan) {
      if (plan_.uses.size() <= i) plan_.uses.resize(i + 1, 0);
      ++plan_.uses[i];
      plan_.events.push_back(-int(i) - 1);
      return;
    }
    if (i >= left_.size() || left_[i] == 0) throw std::logic_error("tn::Tape: the pass does not follow its plan");
    if (--left_[i] == 0 && freeable(i)) {
      live_bytes_ -= 8.0 * double(v[k].d.size());
      give(std::move(v[k].d));
      v[k].d = std::vector<double>();
    }
  }
  /// live from nograd: a leaf is live when its derivative is wanted, a result when one of its inputs is live
  void mark_live() {
    live.assign(v.size(), 0);
    for (std::size_t k = 0; k < v.size(); ++k) live[k] = !nograd[k];
    for (const Op& op : ops) {  // in recording order
      if (op.custom || op.out < 0) continue;
      bool any = false;
      for (const auto& [var, coef] : op.terms) any = any || live[var];
      if (op.terms.empty()) any = live[op.a] || (op.b >= 0 && live[op.b]);
      live[op.out] = any;
    }
  }
  /// the variables whose values backward() reads: in two-operand contractions, the one operand's value for the
  /// other's gradient (when that operand gets one)
  std::vector<char> read_by_backward() {
    mark_live();
    std::vector<char> read(v.size(), 0);
    for (const Op& op : ops) {
      if (op.custom || !op.terms.empty() || op.adjoint || op.b < 0) continue;
      if (!nograd[op.a] && live[op.a]) read[op.b] = 1;  // g[a] += go (x) v[b]
      if (!nograd[op.b] && live[op.b]) read[op.a] = 1;  // g[b] += v[a] (x) go
    }
    return read;
  }
  /// the adjoint of one recorded operation (not a custom one): g[inputs] += ... g[op.out]
  void backward_step(const Op& op) {
    const Tensor& go = g[op.out];
    if (!op.terms.empty()) {
      // g[op.out] is given back after this step: the last term that starts its g[var] takes it over instead of a copy
      std::size_t last = op.terms.size();
      for (std::size_t n = 0; n < op.terms.size(); ++n)
        if (!nograd[op.terms[n].first] && live[op.terms[n].first]) last = n;
      for (std::size_t n = 0; n < op.terms.size(); ++n) {
        const auto& [var, coef] = op.terms[n];
        if (reference_kernels) {
          Tensor t = go;
          for (double& x : t.d) x *= coef;
          acc(var, std::move(t));
        } else if (!nograd[var] && live[var]) {  // no temporary: the scaled gradient goes straight into g[var]
          if (!g[var].d.empty()) axpy(coef, go.d, g[var].d);
          else if (n == last) g[var].dim = go.dim, g[var].d = std::move(g[op.out].d), scale(g[var].d, coef);
          else g[var].dim = go.dim, g[var].d = copy_of(go.d), scale(g[var].d, coef);
        }
      }
      return;
    }
    if (op.adjoint) {
      if (!nograd[op.a] && live[op.a]) acc(op.a, op.adjoint(go));
      return;
    }
    const auto arrow = op.spec.find("->");
    const std::string sc = op.spec.substr(arrow + 2);
    if (op.b < 0) {
      const std::string sa = op.spec.substr(0, arrow);
      if (!reference_kernels && op.alpha == 1.0 && !nograd[op.a] && live[op.a] && !g[op.a].d.empty()) permute_add(go, sc, sa, g[op.a]);
      else if (live[op.a]) acc(op.a, tn::einsum(sc + "->" + sa, go, nullptr, op.alpha));
      return;
    }
    const auto comma = op.spec.find(',');
    const std::string sa = op.spec.substr(0, comma), sb = op.spec.substr(comma + 1, arrow - comma - 1);
    if (!nograd[op.a] && live[op.a]) acc_einsum(op.a, sc + "," + sb + "->" + sa, go, held(op.b), op.alpha);
    if (!nograd[op.b] && live[op.b]) acc_einsum(op.b, sa + "," + sc + "->" + sb, held(op.a), go, op.alpha);
  }
  /// acc(var, einsum(spec, A, &B, alpha)); when g[var] is already started and the product is not in var's order, the
  /// product is permuted straight into g[var] (permute_add) instead of into a copy that is then added
  void acc_einsum(int var, const std::string& spec, const Tensor& A, const Tensor& B, double alpha) {
    if (reference_kernels || g[var].d.empty()) return acc(var, tn::einsum(spec, A, &B, alpha));
    std::string order;
    Tensor P = einsum_product(spec, A, B, alpha, order);
    const std::string sc = spec.substr(spec.find("->") + 2);
    if (order == sc) return acc(var, std::move(P));
    permute_add(P, order, sc, g[var]);
    give(std::move(P.d));
  }
  /// v[k] for a backward step; throws when it was given back (release_unread_values and this step disagree on what
  /// backward reads: a missing value would otherwise be read as an empty buffer)
  const Tensor& held(int k) const {
    std::size_t n = 1;
    for (std::size_t x : v[k].dim) n *= x;
    if (v[k].d.size() != n) throw std::logic_error("tn::Tape::backward: reads a value given back by release_unread_values");
    return v[k];
  }
};

}  // namespace dusk::tn
