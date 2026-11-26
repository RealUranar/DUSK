// Internal: Coulomb/exchange back-ends other than the direct one (which lives in jk.cpp), and the Auto policy.
#pragma once

#include <cstdint>
#include <filesystem>
#include <memory>
#include <vector>

#include <gtoint/density_fitting.hpp>

#include "integrals/jk.hpp"

namespace molscf {

/// All unique (mu nu|la si) in memory, addressed by the compact index of the surviving pairs (mu >= nu).
/// Memory: 8 * np (np + 1) / 2 bytes with np <= nbf (nbf + 1) / 2 the number of pairs that survive Schwarz
/// screening (|(mu nu|mu nu)|^1/2 * largest such root >= Options::integral_threshold).
/// Linear in D, any matrix is accepted (it is symmetrised, as gtoint::build_jk does).
class StoredJK final : public JKBuilder {
 public:
  /// Computes the integrals. Throws std::runtime_error naming the needed megabytes if they exceed opt.memory_mb.
  StoredJK(const gtoint::Basis& basis, const Options& opt);
  /// Reads a tensor written by save(). Throws std::runtime_error if the file is not for this basis (size,
  /// shells, exponents, centres) and threshold, or is truncated, or does not fit opt.memory_mb.
  StoredJK(const gtoint::Basis& basis, const Options& opt, const std::filesystem::path& file);

  void save(const std::filesystem::path& file) const;
  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  std::size_t bytes() const { return eri_.size() * sizeof(double); }
  std::size_t npairs() const { return npair_; }

 private:
  const gtoint::Basis& basis_;
  double threshold_;
  int threads_;
  std::size_t npair_ = 0;                 ///< surviving pairs
  std::vector<std::int32_t> cid_;         ///< packed pair index -> compact index, -1 if dropped
  std::vector<double> eri_;               ///< triangle over compact indices
};

/// Upper bound (no pair dropped) of the StoredJK tensor for nbf basis functions, in bytes.
std::size_t stored_jk_bytes(std::size_t nbf);

/// Density-fitted J and K (Coulomb metric), (mu nu|la si) ~ sum_Q B[mu nu][Q] B[la si][Q], B = (mu nu|P) M^-1/2.
/// B is held as the shell-pair blocks of gtoint's b_tensor_pairs over the significant shell pairs only (pairs whose
/// three-index integrals are all screened are exact zero rows and are skipped: memory and K work scale with the kept
/// pairs, see kept_pairs()). In core when 8 (4 with single precision) * rows * naux bytes fit 3/4 of
/// Options::memory_mb; otherwise integral-direct RI: B is recomputed every build in batches of shell pairs (J by the
/// fitter's J-engine, K from the batches), K work as in core plus the B computation once per block of columns of Z
/// that fits half the budget; when that needs more than two passes over the integrals, K comes from `exact` (an
/// integral-direct builder for the same omega) if one was given.
/// K for factors W of D (orbitals: D = C C^T; any symmetric D: eigenvectors V sqrt|lam|, split by sign):
/// Z[mu][i][Q] = sum_nu W[nu][i] B[mu nu][Q] (one small dgemm per mu on its gathered rows, OpenMP over mu, sequential
/// MKL), then K += +-Z Z^T (sequential dsyrk per column slice into per-thread K); cost 2 rank naux (B rows, both
/// triangles) + rank naux nbf^2 flops; temporaries: Z of at most min(memory_mb / 4, 256 MB) in core, nthreads x nbf^2
/// doubles per density. K is exactly symmetric, J and K are linear in D.
/// omega != 0 selects the range-separated operator (one fitter per omega), the same for metric and integrals.
class RIBuilder final : public JKBuilder {
 public:
  /// single: B stored as float (K and J still accumulate in double).
  RIBuilder(const gtoint::Basis& basis, const gtoint::Basis& aux, const Options& opt, double omega,
            std::unique_ptr<JKBuilder> exact = nullptr, bool single = false);
  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  void build_occ(const std::vector<Matrix>& C, const std::vector<Matrix>& D, std::vector<Matrix>* J,
                 std::vector<Matrix>* K) override;
  bool prefers_orbitals() const override { return true; }
  bool in_core() const { return !B_.empty() || !B32_.empty(); }
  const gtoint::FitInfo& fit_info() const { return fitter_.info(); }
  /// B[mu nu][q] of the in-core tensor (0 for a skipped pair); for tests.
  double b(std::size_t mu, std::size_t nu, std::size_t q) const;
  /// Function pairs mu >= nu kept (of nbf (nbf + 1) / 2).
  std::size_t kept_pairs() const { return kept_; }

  /// For every target function mu, the B rows (mu nu) of a batch of shell pairs and their nu (both triangles).
  struct Rows {
    std::vector<std::size_t> ptr, row;
    std::vector<std::uint32_t> src;
  };
  struct Batch {
    std::vector<gtoint::ShellPair> pairs;
    std::size_t nrow = 0;
    Rows rows;
  };

 private:
  struct Seg {
    std::size_t spin, c0, c1;
    double sign;
  };
  void coulomb(const std::vector<Matrix>& D, std::vector<Matrix>& J);
  void exchange(const Matrix& W, const std::vector<Seg>& seg, std::size_t nd, std::vector<Matrix>& K);
  std::size_t direct_columns(std::size_t rank) const;  ///< columns of W per pass of direct K
  bool exact_instead(const std::vector<Matrix>& D, std::size_t rank, std::vector<Matrix>& K);

  const gtoint::Basis& basis_;
  int threads_;
  double budget_;  ///< bytes for B (in core) or for the batches and Z (direct)
  std::size_t temp_bytes_, kept_ = 0;
  gtoint::DensityFitter fitter_;
  std::unique_ptr<JKBuilder> exact_;
  std::vector<Batch> batches_;  ///< one batch in core
  std::vector<double> B_;
  std::vector<float> B32_;
  std::vector<double> z_, buf_, kpriv_;  ///< kept between builds
  std::vector<std::vector<double>> work_;  ///< per thread gather buffers
};

/// The method make_jk will use: Auto resolved, nothing else changed. Direct, Stored or RI.
JKMethod resolve_jk_method(std::size_t nbf, bool has_aux, const Options& opt);

}  // namespace molscf
