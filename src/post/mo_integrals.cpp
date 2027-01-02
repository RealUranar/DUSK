#include "post/mo_integrals.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <new>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>

#include <bite/drivers.hpp>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/omp_exceptions.hpp"
#include "core/timer.hpp"

namespace dusk {

std::vector<double> ao_eri(const bite::Basis& basis) {
  Timer tm("post_ao_eri");
  return bite::coulomb_4c(basis);
}

namespace {

// a vector whose new elements are left uninitialised: the quarter steps' outputs are written whole by dgemm, so a
// zero fill (one thread over up to nbf^3 n doubles, and the page faults of fresh memory with it) is not needed and the
// pages are first touched by dgemm's threads (local CCSD without a fitting basis: a transform per cluster, U5)
template <class T>
struct NoInit : std::allocator<T> {
  template <class U>
  struct rebind { using other = NoInit<U>; };
  NoInit() = default;
  template <class U>
  NoInit(const NoInit<U>&) noexcept {}
  template <class U>
  void construct(U* p) noexcept { ::new (static_cast<void*>(p)) U; }
  template <class U, class... A>
  void construct(U* p, A&&... a) { ::new (static_cast<void*>(p)) U(std::forward<A>(a)...); }
};
using RawVec = std::vector<double, NoInit<double>>;

// The four quarter steps over the coefficients in `order`: each contracts the first index and moves the new one to the
// back, [mu nu la si] -> ... -> [p q r s]; `owned` as transform_from. The last step writes `dst` when given, else
// `last` when given (sized only then, next to the last step's input alone), else the returned vector.
RawVec quarter_steps(const double* ao, std::vector<double>* owned, std::size_t nbf, const std::array<const Matrix*, 4>& order,
                     double* dst, std::vector<double>* last) {
  // X: the current [rest][new] as nbf x (size / nbf), row-major; each step (rest x nbf)(nbf x ncol) on X read
  // transposed, as la::gemm(X, true, C, false) did
  RawVec X, Y;
  std::size_t xcols = 0;
  const bool to_caller = dst || last;
  for (std::size_t k = 0; k < 4; ++k) {
    const Matrix& C = *order[k];
    if (C.rows != nbf) throw std::invalid_argument("transform_eri: coefficient rows differ from nbf");
    const double* in = k == 0 ? ao : X.data();
    const std::size_t rest = k == 0 ? nbf * nbf * nbf : xcols, len = rest * C.cols;
    double* out;
    if (k == 3 && dst) out = dst;
    else if (k == 3 && last) last->resize(len), out = last->data();
    else Y.resize(len), out = Y.data();
    if (rest && C.cols && nbf)  // the first step reads `ao` in place
      cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)rest, (int)C.cols, (int)nbf, 1.0, in, (int)rest, C.data(),
                  (int)C.cols, 0.0, out, (int)C.cols);
    else
      std::fill(out, out + len, 0.0);
    if (k == 0 && owned) std::vector<double>().swap(*owned);
    RawVec().swap(X);
    if (!(k == 3 && to_caller)) X.swap(Y);
    xcols = len / nbf;
  }
  return X;
}

// transform_eri from `ao` (nbf^4, read only); `owned` (null or the vector holding ao) is freed after the first quarter
// step, so the caller's copy is not held next to the rest of the transformation. p_batch > 0 (not with `owned`, nor
// when the second pair goes first): the rows of p in batches of that many, each batch the four steps for its columns of
// C1 straight into its rows of the result ([p q r s] with p in a batch is contiguous), so the intermediates are those
// of one batch; each batch reads `ao` once more (V3: the clusters of local CCSD from the kept AO tensor).
std::vector<double> transform_from(const double* ao, std::vector<double>* owned, std::size_t nbf, const Matrix& C1,
                                   const Matrix& C2, const Matrix& C3, const Matrix& C4, std::size_t p_batch = 0) {
  Timer tm("post_transform");
  // The AO tensor is symmetric under (mu nu) <-> (la si), so it may be read as [la si mu nu] and the second pair
  // transformed first, [r s p q] then swapped back; that is done when it costs fewer flops (MP2's (pq|jb): about four
  // times fewer)
  const double n = static_cast<double>(nbf);
  auto flops = [n](const Matrix& A, const Matrix& B, const Matrix& C, const Matrix& D) {
    const double a = A.cols, b = B.cols, c = C.cols, d = D.cols;
    return n * n * n * n * a + n * n * n * a * b + n * n * a * b * c + n * a * b * c * d;
  };
  const bool swap = flops(C3, C4, C1, C2) < flops(C1, C2, C3, C4);
  const std::array<const Matrix*, 4> order = swap ? std::array<const Matrix*, 4>{&C3, &C4, &C1, &C2}
                                                  : std::array<const Matrix*, 4>{&C1, &C2, &C3, &C4};
  if (!swap && !owned && p_batch > 0 && p_batch < C1.cols) {
    if (C1.rows != nbf) throw std::invalid_argument("transform_eri: coefficient rows differ from nbf");
    const std::size_t row = C2.cols * C3.cols * C4.cols;
    std::vector<double> last(C1.cols * row);
    for (std::size_t p0 = 0; p0 < C1.cols; p0 += p_batch) {
      const std::size_t np = std::min(p_batch, C1.cols - p0);
      Matrix Cb(nbf, np);
      for (std::size_t r = 0; r < nbf; ++r)
        for (std::size_t p = 0; p < np; ++p) Cb(r, p) = C1(r, p0 + p);
      quarter_steps(ao, nullptr, nbf, {&Cb, &C2, &C3, &C4}, last.data() + p0 * row, nullptr);
    }
    return last;
  }
  if (!swap) {
    std::vector<double> last;
    quarter_steps(ao, owned, nbf, order, nullptr, &last);
    return last;
  }
  const RawVec X = quarter_steps(ao, owned, nbf, order, nullptr, nullptr);
  // [r s][p q] -> [p q][r s], a transpose in tiles of 16 x 16
  const std::size_t rs = C3.cols * C4.cols, pq = C1.cols * C2.cols;
  std::vector<double> out(rs * pq);
  const double* x = X.data();
  constexpr std::size_t T = 16;
  OmpExceptions ex;
#pragma omp parallel for schedule(static)
  for (std::ptrdiff_t b0 = 0; b0 < (std::ptrdiff_t)pq; b0 += T) ex.run([&] {
    omp_fault_point(8);
    for (std::size_t a0 = 0; a0 < rs; a0 += T)
      for (std::size_t b = b0; b < std::min(pq, (std::size_t)b0 + T); ++b)
        for (std::size_t a = a0; a < std::min(rs, a0 + T); ++a) out[b * rs + a] = x[a * pq + b];
  });
  ex.rethrow();
  return out;
}

}  // namespace

std::vector<double> transform_eri(std::vector<double> ao, std::size_t nbf, const Matrix& C1, const Matrix& C2,
                                  const Matrix& C3, const Matrix& C4) {
  if (ao.size() != nbf * nbf * nbf * nbf) throw std::invalid_argument("transform_eri: the AO tensor is not nbf^4");
  return transform_from(ao.data(), &ao, nbf, C1, C2, C3, C4);
}

namespace {

constexpr double kMB = 1048576.0;

// bite::mo_eri for one block, no AO tensor
std::vector<double> direct_block(const bite::Basis& basis, const Options& opt, const Matrix& C1, const Matrix& C2,
                                 const Matrix& C3, const Matrix& C4) {
  Timer tm("post_mo_eri");
  std::vector<double> out(C1.cols * C2.cols * C3.cols * C4.cols);
  auto mo = [](const Matrix& C) { return bite::MOCoefficients{C.cols, C.a}; };
  bite::ExecOptions e;  // the screening of ao_eri (bite's default threshold), so both routes agree
  e.nthreads = opt.threads;
  bite::mo_eri(basis, mo(C1), mo(C2), mo(C3), mo(C4), out, e);
  return out;
}

}  // namespace

bool ao_route(std::size_t nbf, double ao_copies, double mo_bytes, const Options& opt) {
  const double n4 = static_cast<double>(nbf) * nbf * nbf * nbf * sizeof(double);
  if (mo_bytes > opt.memory_mb * kMB && opt.verbosity >= 1)
    std::printf("     post-HF: the MO integrals need %.0f MB, memory_mb is %g; run over the limit (out-of-core not yet)\n",
                mo_bytes / kMB, opt.memory_mb);
  return ao_copies * n4 + mo_bytes <= opt.memory_mb * kMB;
}

std::vector<double> mo_eri(const bite::Basis& basis, const Options& opt, const Matrix& C1, const Matrix& C2,
                           const Matrix& C3, const Matrix& C4) {
  const double mo_bytes = static_cast<double>(C1.cols) * C2.cols * C3.cols * C4.cols * sizeof(double);
  if (ao_route(basis.nbf(), 2, mo_bytes, opt)) return transform_eri(ao_eri(basis), basis.nbf(), C1, C2, C3, C4);
  return direct_block(basis, opt, C1, C2, C3, C4);
}

MOIntegrals mo_integrals(const bite::Basis& basis, const Wavefunction& wfn, const Options& opt) {
  const std::size_t nbf = basis.nbf();
  const Matrix& Ca = wfn.C[0];
  const Matrix& Cb = wfn.unrestricted ? wfn.C[1] : wfn.C[0];
  MOIntegrals m;
  m.n = wfn.nmo;
  const double n4 = static_cast<double>(m.n) * m.n * m.n * m.n * sizeof(double);
  if (!ao_route(nbf, wfn.unrestricted ? 3 : 2, (wfn.unrestricted ? 3 : 1) * n4, opt)) {
    m.restricted = !wfn.unrestricted;
    m.v[0] = direct_block(basis, opt, Ca, Ca, Ca, Ca);
    if (wfn.unrestricted) {
      m.v[1] = direct_block(basis, opt, Cb, Cb, Cb, Cb);
      m.v[2] = direct_block(basis, opt, Ca, Ca, Cb, Cb);
    }
    return m;
  }
  std::vector<double> ao = ao_eri(basis);
  if (wfn.unrestricted) {
    m.v[0] = transform_eri(ao, nbf, Ca, Ca, Ca, Ca);
    m.v[1] = transform_eri(ao, nbf, Cb, Cb, Cb, Cb);
    m.v[2] = transform_eri(std::move(ao), nbf, Ca, Ca, Cb, Cb);
  } else {
    m.restricted = true;
    m.v[0] = transform_eri(std::move(ao), nbf, Ca, Ca, Ca, Ca);
  }
  return m;
}

namespace {
// n x n symmetric matrices <-> their triangles r <= s
constexpr std::size_t tri(std::size_t n) { return n * (n + 1) / 2; }
constexpr std::size_t kPackDoubles = std::size_t{1} << 23;  // 64 MB of triangles at a time
std::size_t pack_batch(std::size_t n) { return std::max<std::size_t>(1, kPackDoubles / std::max<std::size_t>(1, tri(n))); }

void pack(const double* full, std::size_t count, std::size_t n, double* out) {
#pragma omp parallel for schedule(static)
  for (std::ptrdiff_t k = 0; k < static_cast<std::ptrdiff_t>(count); ++k) {
    const double* x = full + static_cast<std::size_t>(k) * n * n;
    double* t = out + static_cast<std::size_t>(k) * tri(n);
    for (std::size_t r = 0; r < n; t += n - r, ++r) std::copy_n(x + r * n + r, n - r, t);
  }
}

void unpack(const double* in, std::size_t count, std::size_t n, double* full) {
#pragma omp parallel for schedule(static)
  for (std::ptrdiff_t k = 0; k < static_cast<std::ptrdiff_t>(count); ++k) {
    const double* t = in + static_cast<std::size_t>(k) * tri(n);
    double* x = full + static_cast<std::size_t>(k) * n * n;
    for (std::size_t r = 0; r < n; ++r)
      for (std::size_t c = r; c < n; ++c) x[r * n + c] = x[c * n + r] = *t++;
  }
}
}  // namespace

bool MOBlock::fits(double bytes, double budget_bytes, const Options& opt) {
  // bite::mo_eri's symmetric pass holds row buffers of up to max(out / 2, 2^22 doubles) on top of the output
  // shortcut: counts that bound even when mo_eri takes the AO route (smaller), upgrade if blocks near the budget spill needlessly
  return bytes + std::max(bytes / 2, 32 * kMB) <= budget_bytes || opt.spill == Spill::Never;
}

MOBlock::MOBlock(std::size_t rows, std::size_t row) : rows_(rows), row_(row) {}

void MOBlock::fill(const bite::Basis& basis, const Options& opt, const Matrix& C1, const Matrix& C2, const Matrix& C3,
                   const Matrix& C4, Rows rows) {
  if (rows == Rows::First) {
    mem_ = mo_eri(basis, opt, C1, C2, C3, C4);
    return;
  }
  // (rs|pq) = (pq|rs), rows [r][s][p q]; each row reordered to [p q][s] through one row of scratch per thread
  mem_ = mo_eri(basis, opt, C3, C4, C1, C2);
  const std::size_t ns = C4.cols, npq = C1.cols * C2.cols;
  OmpExceptions ex;
#pragma omp parallel
  {
    std::vector<double> tmp;
#pragma omp for schedule(static)
    for (std::ptrdiff_t r = 0; r < static_cast<std::ptrdiff_t>(rows_); ++r) ex.run([&] {
      omp_fault_point(8);
      double* x = mem_.data() + static_cast<std::size_t>(r) * row_;
      tmp.assign(x, x + row_);
      for (std::size_t s = 0; s < ns; ++s)
        for (std::size_t pq = 0; pq < npq; ++pq) x[pq * ns + s] = tmp[s * npq + pq];
    });
  }
  ex.rethrow();
}

MOBlock::MOBlock(const bite::Basis& basis, const Options& opt, double budget_bytes, const Matrix& C1, const Matrix& C2,
                 const Matrix& C3, const Matrix& C4, Rows rows)
    : MOBlock(rows == Rows::Third ? C3.cols : C1.cols,
              rows == Rows::Third ? C1.cols * C2.cols * C4.cols : C2.cols * C3.cols * C4.cols) {
  const double bytes = static_cast<double>(rows_) * row_ * sizeof(double);
  if (fits(bytes, budget_bytes, opt)) {
    if (bytes > budget_bytes && opt.verbosity >= 1)
      std::printf("     post-HF: an MO block of %.0f MB exceeds the memory budget, spill is Never: held in memory\n", bytes / kMB);
    fill(basis, opt, C1, C2, C3, C4, rows);
    return;
  }
  std::vector<MOBlock> one = on_disk(basis, opt, budget_bytes, {{&C1, &C2}}, C3, C4, rows);
  *this = std::move(one[0]);
}

std::vector<MOBlock> MOBlock::on_disk(const bite::Basis& basis, const Options& opt, double budget_bytes,
                                      const std::vector<std::array<const Matrix*, 2>>& c12, const Matrix& C3, const Matrix& C4,
                                      Rows rows) {
  const bool third = rows == Rows::Third, sym = !third && &C3 == &C4;
  const std::size_t nbf = basis.nbf(), nr = C3.cols, ns = C4.cols, nrs = sym ? tri(nr) : nr * ns;
  std::vector<MOBlock> out;
  // the distinct C2 (by address) side by side: the integral pass transforms each once; q0[k] = block k's first column
  std::vector<const Matrix*> c2s;
  std::vector<std::size_t> q0;
  std::size_t nq_all = 0;
  for (const auto& c : c12) {
    const std::size_t np = c[0]->cols, nq = c[1]->cols;
    out.push_back(MOBlock(third ? nr : np, third ? np * nq * ns : nq * nr * ns));
    if (sym) out.back().tri_ = nr;
    std::size_t at = 0, k = 0;
    for (; k < c2s.size() && c2s[k] != c[1]; ++k) at += c2s[k]->cols;
    if (k == c2s.size()) c2s.push_back(c[1]), nq_all += nq;
    q0.push_back(at);
  }
  Matrix C2(nbf, nq_all);
  for (std::size_t r = 0, at = 0; r < nbf; ++r, at = 0)
    for (const Matrix* M : c2s) {
      std::copy_n(M->a.data() + r * M->cols, M->cols, C2.a.data() + r * nq_all + at);
      at += M->cols;
    }
  const std::size_t hrow = nq_all * nrs;  // doubles per AO row of the half-transformed blocks
  double scratch = 8.0 * static_cast<double>(nbf) * static_cast<double>(hrow);  // both steps' files at once
  for (const auto& c : c12) scratch += 8.0 * static_cast<double>(c[0]->cols) * static_cast<double>(c[1]->cols) * static_cast<double>(nrs);
  std::size_t done = 0;  // blocks complete on disk
  try {
    Timer tm("post_mo_block_disk");
    require_free_space(opt.scratch_dir, static_cast<std::size_t>(scratch));  // before the integrals, not after them
    // pass 1: one integral pass for all blocks, the half-transformed rows [mu][q][r][s] to disk in AO order
    ScratchFile half(opt.scratch_dir, nbf * hrow * sizeof(double));
    auto mo = [](const Matrix& C) { return bite::MOCoefficients{C.cols, C.a}; };
    bite::ExecOptions e;  // the screening of ao_eri / mo_eri, so every route agrees
    e.nthreads = opt.threads;
    bite::mo_eri_half(basis, mo(C2), mo(C3), mo(C4),
                      [&](std::size_t, std::size_t, std::span<const double> blk) {
                        if (!sym) {
                          half.append(blk.data(), blk.size());
                          return;
                        }
                        std::vector<double> t;
                        const std::size_t n2 = nr * nr, all = n2 ? blk.size() / n2 : 0, step = pack_batch(nr);
                        for (std::size_t k = 0; k < all; k += step) {
                          const std::size_t nk = std::min(step, all - k);
                          t.resize(nk * nrs);
                          pack(blk.data() + k * n2, nk, nr, t.data());
                          half.append(t.data(), t.size());
                        }
                      }, e);
    // pass 2 per block: out[p][x] = sum_mu C1[mu][p] half[mu][x] over its columns q, batches of p (half the budget)
    // against chunks of mu (the other half); Rows::Third writes each batch as its part [p0, p0 + np) of every row r
    for (std::size_t k = 0; k < c12.size(); ++k) {
      MOBlock& B = out[k];
      const Matrix& C1 = *c12[k][0];
      const std::size_t np_all = C1.cols, nq = c12[k][1]->cols, brow = nq * nrs, off = q0[k] * nrs;
      const std::size_t file_bytes = np_all * brow * sizeof(double);
      B.file_ = std::make_unique<ScratchFile>(opt.scratch_dir, file_bytes);
      const double row_bytes = static_cast<double>(std::max<std::size_t>(brow, 1)) * sizeof(double);
      const std::size_t bp = std::clamp<std::size_t>(static_cast<std::size_t>(budget_bytes / 2 / row_bytes), 1, std::max<std::size_t>(np_all, 1));
      const std::size_t bm = std::clamp<std::size_t>(static_cast<std::size_t>(budget_bytes / 2 / row_bytes), 1, std::max<std::size_t>(nbf, 1));
      std::vector<double> acc, chunk, part;
      for (std::size_t p0 = 0; p0 < np_all; p0 += bp) {
        const std::size_t np = std::min(bp, np_all - p0);
        acc.assign(np * brow, 0.0);
        for (std::size_t m0 = 0; m0 < nbf; m0 += bm) {
          const std::size_t nm = std::min(bm, nbf - m0);
          chunk.resize(nm * brow);
          if (brow == hrow) {
            half.read(m0 * hrow, chunk.data(), chunk.size());
          } else {
            for (std::size_t m = 0; m < nm; ++m) half.read((m0 + m) * hrow + off, chunk.data() + m * brow, brow);
          }
          cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)np, (int)brow, (int)nm, 1.0, C1.a.data() + m0 * np_all + p0,
                      (int)np_all, chunk.data(), (int)brow, 1.0, acc.data(), (int)brow);
        }
        if (!third) {
          B.file_->append(acc.data(), acc.size());
          continue;
        }
        part.resize(np * nq * ns);  // acc [p][q][r][s] -> row r: [p][q][s] at p0
        for (std::size_t r = 0; r < nr; ++r) {
          for (std::size_t pq = 0; pq < np * nq; ++pq) std::copy_n(acc.data() + (pq * nr + r) * ns, ns, part.data() + pq * ns);
          B.file_->write(r * B.row_ + p0 * nq * ns, part.data(), part.size());
        }
      }
      if (opt.verbosity >= 1)
        std::printf("     post-HF: an MO block of %.0f MB on disk (%s)\n", static_cast<double>(file_bytes) / kMB,
                    B.file_->path().string().c_str());
      ++done;
    }
  } catch (const std::runtime_error& err) {  // no room or I/O: in memory over the budget if that is not far over it
    double held = 0, largest = 0;
    for (std::size_t k = done; k < c12.size(); ++k) {
      const double b = 8.0 * static_cast<double>(out[k].rows_) * static_cast<double>(out[k].row_);
      held += b, largest = std::max(largest, b);
    }
    held += largest / 2;  // bite::mo_eri's buffers
    if (held > std::max(2 * opt.memory_mb, 256.0) * kMB) {
      char need[320];
      std::snprintf(need, sizeof need, "post-HF: the MO integrals fit neither the disk nor the memory: %.0f MB of scratch space needed at once, or %.0f MB of "
                    "memory (memory_mb is %g). Set scratch_dir to a larger disk or raise memory_mb. ", scratch / kMB, held / kMB, opt.memory_mb);
      throw std::runtime_error(need + std::string("(") + err.what() + ")");
    }
    if (opt.verbosity >= 1) std::printf("     post-HF: MO block not on disk (%s): held in memory\n", err.what());
    for (std::size_t k = done; k < c12.size(); ++k) {
      out[k].file_.reset();
      out[k].fill(basis, opt, *c12[k][0], *c12[k][1], C3, C4, rows);
    }
  }
  return out;
}

MOBlock::MOBlock(std::size_t rows, std::size_t row, std::vector<double> data)
    : rows_(rows), row_(row), mem_(std::move(data)) {
  if (mem_.size() != rows_ * row_) throw std::logic_error("MOBlock: data size is not rows x row");
}

MOBlock::MOBlock(std::size_t rows, std::size_t row, std::function<void(std::size_t, std::size_t, double*)> make)
    : rows_(rows), row_(row), make_(std::move(make)) {}

MOSource::MOSource(const bite::Basis& basis, const Options& opt, double blocks_bytes, bool enabled) : basis_(basis), opt_(opt) {
  if (enabled && dusk::ao_route(basis.nbf(), 3, blocks_bytes, opt)) ao_ = ao_eri(basis);
}

std::vector<double> MOSource::operator()(const Matrix& C1, const Matrix& C2, const Matrix& C3, const Matrix& C4) const {
  if (!ao_.empty()) {  // no copy of ao_
    // the rows of p in batches when the first two quarter steps' intermediates (nbf^3 n1 + nbf^2 n1 n2 at once) exceed
    // the result: about as many batches as that ratio, at least 32 columns each (the first step a dgemm with n = 32 or
    // more over the whole AO tensor, read once per batch). Local CCSD's cluster block, alanine def2-SVP (119
    // functions, 100 orbitals): 3 batches, 0.8 GB of intermediates instead of 2.3 GB.
    const double nb = static_cast<double>(basis_.nbf()), n1 = C1.cols, n2 = C2.cols;
    const double result = n1 * n2 * static_cast<double>(C3.cols) * static_cast<double>(C4.cols);
    const double ratio = result > 0 ? (nb * nb * nb * n1 + nb * nb * n1 * n2) / result : 1.0;
    const std::size_t most = std::max<std::size_t>(1, C1.cols / 32);
    const std::size_t k = std::min(most, static_cast<std::size_t>(std::ceil(ratio)));
    const std::size_t p_batch = k > 1 ? (C1.cols + k - 1) / k : 0;
    return transform_from(ao_.data(), nullptr, basis_.nbf(), C1, C2, C3, C4, p_batch);
  }
  return direct_block(basis_, opt_, C1, C2, C3, C4);
}

double MOSource::half_bytes(const Matrix& C2, const Matrix& C3) const {
  const double nbf = static_cast<double>(basis_.nbf()), nq = static_cast<double>(C2.cols);
  const double nrr = static_cast<double>(C3.cols) * static_cast<double>(C3.cols);
  if (!ao_.empty()) return 8 * std::min(16.0, nbf) * nq * (nbf * nbf + nrr);  // Y and X
  return 8.0 * basis_.max_nfunc() * (nbf + nq) * nrr;  // bite::mo_eri_half (drivers.hpp), without the small parts per thread
}

void MOSource::half(const Matrix& C2, const Matrix& C3, const std::function<void(std::size_t, std::size_t, const double*)>& sink) const {
  Timer tm("post_mo_half");
  const std::size_t nbf = basis_.nbf(), nq = C2.cols, nr = C3.cols;
  if (ao_.empty()) {
    auto mo = [](const Matrix& C) { return bite::MOCoefficients{C.cols, C.a}; };
    bite::ExecOptions e;  // the screening of ao_eri / mo_eri, so every route agrees
    e.nthreads = opt_.threads;
    bite::mo_eri_half(basis_, mo(C2), mo(C3), mo(C3),
                      [&](std::size_t mu0, std::size_t n, std::span<const double> X) { sink(mu0, n, X.data()); }, e);
    return;
  }
  const std::size_t nb2 = nbf * nbf, batch = std::min<std::size_t>(16, nbf);
  RawVec Y(batch * nq * nb2), X(batch * nq * nr * nr);
  for (std::size_t m0 = 0; m0 < nbf; m0 += batch) {
    const std::size_t n = std::min(batch, nbf - m0);
    for (std::size_t m = 0; m < n; ++m)  // [q][la si] = sum_nu C2[nu][q] (mu nu|la si)
      cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)nq, (int)nb2, (int)nbf, 1.0, C2.data(), (int)nq,
                  ao_.data() + (m0 + m) * nbf * nb2, (int)nb2, 0.0, Y.data() + m * nq * nb2, (int)nb2);
    OmpExceptions ex;
    blas::ThreadScope serial_blas(1);  // BLAS sequential in our region
#pragma omp parallel
    {
      const int saved = blas::set_num_threads_local(1);
      std::vector<double> Z;
      ex.run([&] { Z.resize(nbf * nr); });
#pragma omp for schedule(static)
      for (std::ptrdiff_t k = 0; k < static_cast<std::ptrdiff_t>(n * nq); ++k) ex.run([&] {
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)nbf, (int)nr, (int)nbf, 1.0, Y.data() + k * nb2, (int)nbf,
                    C3.data(), (int)nr, 0.0, Z.data(), (int)nr);
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)nr, (int)nr, (int)nbf, 1.0, C3.data(), (int)nr, Z.data(), (int)nr,
                    0.0, X.data() + k * nr * nr, (int)nr);
      });
      blas::set_num_threads_local(saved);
    }
    ex.rethrow();
    sink(m0, n, X.data());
  }
}

MOBlock::~MOBlock() = default;
MOBlock::MOBlock(MOBlock&&) noexcept = default;
MOBlock& MOBlock::operator=(MOBlock&&) noexcept = default;

const double* MOBlock::rows_at(std::size_t p0, std::size_t np) {
  if (!file_ && !make_) return mem_.data() + p0 * row_;
  buf_.resize(np * row_);
  if (make_) {
    make_(p0, np, buf_.data());
    return buf_.data();
  }
  if (!tri_) {
    file_->read(p0 * row_, buf_.data(), buf_.size());
    return buf_.data();
  }
  const std::size_t n2 = tri_ * tri_, t = tri(tri_), per = row_ / n2, all = np * per, step = pack_batch(tri_);
  std::vector<double> part;
  for (std::size_t k = 0; k < all; k += step) {
    const std::size_t nk = std::min(step, all - k);
    part.resize(nk * t);
    file_->read((p0 * per + k) * t, part.data(), part.size());
    unpack(part.data(), nk, tri_, buf_.data() + k * n2);
  }
  return buf_.data();
}

std::size_t MOBlock::batch(double budget_bytes) const {
  const double row_bytes = std::max(1.0, static_cast<double>(row_) * sizeof(double));
  return std::clamp<std::size_t>(static_cast<std::size_t>(budget_bytes / row_bytes), 1, std::max<std::size_t>(rows_, 1));
}

}  // namespace dusk
