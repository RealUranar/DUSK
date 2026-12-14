#include "post/mo_integrals.hpp"

#include <algorithm>
#include <cstdio>
#include <span>
#include <stdexcept>
#include <utility>

#include <bite/drivers.hpp>

#include "core/blas.hpp"
#include "core/linalg.hpp"
#include "core/timer.hpp"

namespace dusk {

std::vector<double> ao_eri(const bite::Basis& basis) {
  Timer tm("post_ao_eri");
  return bite::coulomb_4c(basis);
}

std::vector<double> transform_eri(std::vector<double> ao, std::size_t nbf, const Matrix& C1, const Matrix& C2,
                                  const Matrix& C3, const Matrix& C4) {
  Timer tm("post_transform");
  // each step contracts the first index and moves the new one to the back: [mu nu la si] -> ... -> [p q r s]. The AO
  // tensor is symmetric under (mu nu) <-> (la si), so it may be read as [la si mu nu] and the second pair transformed
  // first, [r s p q] then swapped back; that is done when it costs fewer flops (MP2's (pq|jb): about four times fewer)
  const double n = static_cast<double>(nbf);
  auto flops = [n](const Matrix& A, const Matrix& B, const Matrix& C, const Matrix& D) {
    const double a = A.cols, b = B.cols, c = C.cols, d = D.cols;
    return n * n * n * n * a + n * n * n * a * b + n * n * a * b * c + n * a * b * c * d;
  };
  const bool swap = flops(C3, C4, C1, C2) < flops(C1, C2, C3, C4);
  Matrix X;
  X.rows = nbf, X.cols = nbf * nbf * nbf;
  X.a = std::move(ao);
  for (const Matrix* C : swap ? std::array<const Matrix*, 4>{&C3, &C4, &C1, &C2} : std::array<const Matrix*, 4>{&C1, &C2, &C3, &C4}) {
    Matrix Y = la::gemm(X, true, *C, false);  // (rest x nbf)(nbf x ncol)
    X = Matrix();
    X.rows = nbf;
    X.cols = Y.size() / nbf;
    X.a = std::move(Y.a);
  }
  if (!swap) return std::move(X.a);
  // [r s][p q] -> [p q][r s], a transpose in tiles of 16 x 16
  const std::size_t rs = C3.cols * C4.cols, pq = C1.cols * C2.cols;
  std::vector<double> out(rs * pq);
  const double* x = X.a.data();
  constexpr std::size_t T = 16;
#pragma omp parallel for schedule(static)
  for (std::ptrdiff_t b0 = 0; b0 < (std::ptrdiff_t)pq; b0 += T)
    for (std::size_t a0 = 0; a0 < rs; a0 += T)
      for (std::size_t b = b0; b < std::min(pq, (std::size_t)b0 + T); ++b)
        for (std::size_t a = a0; a < std::min(rs, a0 + T); ++a) out[b * rs + a] = x[a * pq + b];
  return out;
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

MOBlock::MOBlock(const bite::Basis& basis, const Options& opt, double budget_bytes, const Matrix& C1, const Matrix& C2,
                 const Matrix& C3, const Matrix& C4)
    : rows_(C1.cols), row_(C2.cols * C3.cols * C4.cols) {
  const double bytes = static_cast<double>(rows_) * row_ * sizeof(double);
  // bite::mo_eri's symmetric pass holds row buffers of up to max(out / 2, 2^22 doubles) on top of the output
  // shortcut: counts that bound even when mo_eri takes the AO route (smaller), upgrade if blocks near the budget spill needlessly
  const double scratch = std::max(bytes / 2, 32 * kMB);
  if (bytes + scratch <= budget_bytes || opt.spill == Spill::Never) {
    if (bytes > budget_bytes && opt.verbosity >= 1)
      std::printf("     post-HF: an MO block of %.0f MB exceeds the memory budget, spill is Never: held in memory\n", bytes / kMB);
    mem_ = mo_eri(basis, opt, C1, C2, C3, C4);
    return;
  }
  const std::size_t nbf = basis.nbf();
  try {
    Timer tm("post_mo_block_disk");
    // pass 1: one integral pass, the half-transformed rows [mu][q][r][s] to disk in AO order
    ScratchFile half(opt.scratch_dir, nbf * row_ * sizeof(double));
    auto mo = [](const Matrix& C) { return bite::MOCoefficients{C.cols, C.a}; };
    bite::ExecOptions e;  // the screening of ao_eri / mo_eri, so every route agrees
    e.nthreads = opt.threads;
    bite::mo_eri_half(basis, mo(C2), mo(C3), mo(C4),
                      [&](std::size_t, std::size_t, std::span<const double> blk) { half.append(blk.data(), blk.size()); }, e);
    // pass 2: out[p][x] = sum_mu C1[mu][p] half[mu][x], batches of p (half the budget) against chunks of mu (the other half)
    file_ = std::make_unique<ScratchFile>(opt.scratch_dir, rows_ * row_ * sizeof(double));
    const double row_bytes = static_cast<double>(row_) * sizeof(double);
    const std::size_t bp = std::clamp<std::size_t>(static_cast<std::size_t>(budget_bytes / 2 / row_bytes), 1, std::max<std::size_t>(rows_, 1));
    const std::size_t bm = std::clamp<std::size_t>(static_cast<std::size_t>(budget_bytes / 2 / row_bytes), 1, std::max<std::size_t>(nbf, 1));
    std::vector<double> acc, chunk;
    for (std::size_t p0 = 0; p0 < rows_; p0 += bp) {
      const std::size_t np = std::min(bp, rows_ - p0);
      acc.assign(np * row_, 0.0);
      for (std::size_t m0 = 0; m0 < nbf; m0 += bm) {
        const std::size_t nm = std::min(bm, nbf - m0);
        chunk.resize(nm * row_);
        half.read(m0 * row_, chunk.data(), chunk.size());
        cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, (int)np, (int)row_, (int)nm, 1.0, C1.a.data() + m0 * rows_ + p0,
                    (int)rows_, chunk.data(), (int)row_, 1.0, acc.data(), (int)row_);
      }
      file_->append(acc.data(), acc.size());
    }
    if (opt.verbosity >= 1)
      std::printf("     post-HF: an MO block of %.0f MB on disk (%s)\n", bytes / kMB, file_->path().string().c_str());
  } catch (const std::runtime_error& err) {  // no room or I/O: in memory over the budget, never an error
    file_.reset();
    if (opt.verbosity >= 1) std::printf("     post-HF: MO block not on disk (%s): held in memory\n", err.what());
    mem_ = mo_eri(basis, opt, C1, C2, C3, C4);
  }
}

MOBlock::MOBlock(std::size_t rows, std::size_t row, std::vector<double> data)
    : rows_(rows), row_(row), mem_(std::move(data)) {
  if (mem_.size() != rows_ * row_) throw std::logic_error("MOBlock: data size is not rows x row");
}

MOSource::MOSource(const bite::Basis& basis, const Options& opt, double blocks_bytes, bool enabled) : basis_(basis), opt_(opt) {
  if (enabled && dusk::ao_route(basis.nbf(), 3, blocks_bytes, opt)) ao_ = ao_eri(basis);
}

std::vector<double> MOSource::operator()(const Matrix& C1, const Matrix& C2, const Matrix& C3, const Matrix& C4) const {
  if (!ao_.empty()) return transform_eri(ao_, basis_.nbf(), C1, C2, C3, C4);
  return direct_block(basis_, opt_, C1, C2, C3, C4);
}

MOBlock::~MOBlock() = default;
MOBlock::MOBlock(MOBlock&&) noexcept = default;
MOBlock& MOBlock::operator=(MOBlock&&) noexcept = default;

const double* MOBlock::rows_at(std::size_t p0, std::size_t np) {
  if (!file_) return mem_.data() + p0 * row_;
  buf_.resize(np * row_);
  file_->read(p0 * row_, buf_.data(), buf_.size());
  return buf_.data();
}

std::size_t MOBlock::batch(double budget_bytes) const {
  const double row_bytes = std::max(1.0, static_cast<double>(row_) * sizeof(double));
  return std::clamp<std::size_t>(static_cast<std::size_t>(budget_bytes / row_bytes), 1, std::max<std::size_t>(rows_, 1));
}

}  // namespace dusk
