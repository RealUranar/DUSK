// Internal: exact AO four-centre integrals from bite and their transformation to the MO basis.
// Shared by the post-HF methods (MP2 now, CCSD next).
#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <vector>

#include <bite/basis.hpp>

#include "dusk/matrix.hpp"
#include "core/scratch.hpp"
#include "dusk/scf.hpp"

namespace dusk {

/// (mu nu|la si) as bite::coulomb_4c gives it: nbf^4, row-major [mu][nu][la][si].
// shortcut: the whole nbf^4 tensor is held in memory; mo_integrals / mo_eri avoid it when it does not fit memory_mb
std::vector<double> ao_eri(const bite::Basis& basis);

/// (pq|rs) = sum C1[mu][p] C2[nu][q] C3[la][r] C4[si][s] (mu nu|la si), row-major [p][q][r][s].
// shortcut: four quarter transformations of the full tensor, O(N^5) time, upgrade with occupied/virtual blocks and batching when N^5 hurts
/// `ao` by value: move it in when it is not needed afterwards, that saves one nbf^4 copy at the memory peak.
std::vector<double> transform_eri(std::vector<double> ao, std::size_t nbf, const Matrix& C1, const Matrix& C2,
                                  const Matrix& C3, const Matrix& C4);

/// All-MO chemists' integrals (pq|rs) of a converged wavefunction, each spin pair a full nmo^4 block.
/// Spin 0 = alpha, 1 = beta; a restricted wavefunction uses its alpha orbitals for both and stores one block.
struct MOIntegrals {
  std::size_t n = 0;                       ///< nmo
  bool restricted = false;                 ///< only v[0] is stored, it serves every spin pair
  std::array<std::vector<double>, 3> v;    ///< (aa|aa), (bb|bb), (aa|bb): pq of the first spin, rs of the second

  /// (pq|rs) with pq of spin s1 and rs of spin s2.
  double operator()(int s1, int s2, std::size_t p, std::size_t q, std::size_t r, std::size_t s) const {
    if (restricted) return v[0][((p * n + q) * n + r) * n + s];
    if (s1 == s2) return v[s1][((p * n + q) * n + r) * n + s];
    if (s1 == 0) return v[2][((p * n + q) * n + r) * n + s];
    return v[2][((r * n + s) * n + p) * n + q];
  }
};

/// The route follows Options::memory_mb (opt.memory_mb, opt.threads, opt.verbosity): the AO tensor and transform_eri
/// (fastest, about 2 nbf^4 at the peak, 3 nbf^4 unrestricted) when that fits, else bite::mo_eri per block, which never holds
/// the AO tensor (peak: the MO blocks; slower, each AO quartet is computed about four times per block). Both routes give the
/// same integrals to rounding. Blocks that alone exceed memory_mb still run, with one line at verbosity >= 1.
MOIntegrals mo_integrals(const bite::Basis& basis, const Wavefunction& wfn, const Options& opt);

/// The rule of both: true (AO route) when `ao_copies` nbf^4 tensors plus mo_bytes of MO blocks fit opt.memory_mb. Prints
/// one line at verbosity >= 1 when the MO blocks alone do not fit.
bool ao_route(std::size_t nbf, double ao_copies, double mo_bytes, const Options& opt);

/// One block (pq|rs) for the given coefficient columns, by the same rule as mo_integrals.
std::vector<double> mo_eri(const bite::Basis& basis, const Options& opt, const Matrix& C1, const Matrix& C2,
                           const Matrix& C3, const Matrix& C4);

/// Several MO blocks of one basis: while the AO route fits memory_mb (three nbf^4 tensors: the AO tensor kept, its copy
/// and the first quarter transform, plus `blocks_bytes` of MO blocks held at the same time), the AO tensor is computed
/// once and every block is transformed from it; otherwise each block comes from bite::mo_eri without the AO tensor.
class MOSource {
 public:
  /// enabled = false: no AO tensor is computed (the caller has its integrals elsewhere); operator() is not to be used.
  MOSource(const bite::Basis& basis, const Options& opt, double blocks_bytes, bool enabled = true);
  std::vector<double> operator()(const Matrix& C1, const Matrix& C2, const Matrix& C3, const Matrix& C4) const;
  bool ao_route() const { return !ao_.empty(); }

 private:
  const bite::Basis& basis_;
  const Options& opt_;
  std::vector<double> ao_;
};

/// One block (pq|rs) for the coefficient columns C1..C4, row-major [p][q][r][s], read in rows of p. In memory (mo_eri)
/// when it fits `budget_bytes`; otherwise on disk in Options::scratch_dir: bite::mo_eri_half writes the half-transformed
/// rows [mu][q][r][s] to a scratch file in one integral pass, then the first index is transformed in batches of p that
/// fit the budget into a second scratch file (the first is removed). Options::spill = Never, or no room on disk: in
/// memory over the budget, one line at verbosity >= 1. Same integrals to rounding on every route. Not thread-safe.
class MOBlock {
 public:
  MOBlock(const bite::Basis& basis, const Options& opt, double budget_bytes, const Matrix& C1, const Matrix& C2,
          const Matrix& C3, const Matrix& C4);
  /// A block already in memory: rows x row doubles.
  MOBlock(std::size_t rows, std::size_t row, std::vector<double> data);
  ~MOBlock();
  MOBlock(MOBlock&&) noexcept;
  MOBlock& operator=(MOBlock&&) noexcept;
  std::size_t rows() const { return rows_; }
  std::size_t row_size() const { return row_; }  ///< doubles per row of p
  bool on_disk() const { return file_ != nullptr; }
  /// Rows p0 .. p0 + np - 1, np * row_size() doubles. In memory a view, on disk read into an internal buffer that the
  /// next call overwrites.
  const double* rows_at(std::size_t p0, std::size_t np);
  /// How many rows of p fit `budget_bytes` at once (at least 1, at most rows()).
  std::size_t batch(double budget_bytes) const;

 private:
  std::size_t rows_ = 0, row_ = 0;
  std::vector<double> mem_, buf_;
  std::unique_ptr<ScratchFile> file_;
};

}  // namespace dusk
