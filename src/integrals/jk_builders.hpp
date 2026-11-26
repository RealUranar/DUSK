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

/// Density-fitted J and K (Coulomb metric) from the packed tensor B[pair][Q], (mu nu|la si) ~ sum_Q B[mu nu][Q] B[la si][Q].
/// Memory: 8 nbf (nbf + 1) / 2 naux bytes for B (at most 3/4 of Options::memory_mb, else in_core() is false) plus a
/// temporary of min(memory_mb / 4, 256 MB) in K. K of any symmetric density D = V diag(lam) V^T costs
/// rank(D) * nbf^2 * naux multiply-adds (BLAS-3); K is exactly symmetric, both are linear in D.
/// omega != 0 selects the range-separated operator (one fitter per omega), the same for metric and integrals.
/// Without room for B: J by the fitter, K from `exact` (an integral-direct builder for the same omega).
class RIBuilder final : public JKBuilder {
 public:
  RIBuilder(const gtoint::Basis& basis, const gtoint::Basis& aux, const Options& opt, double omega,
            std::unique_ptr<JKBuilder> exact);
  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;
  bool in_core() const { return !B_.empty(); }
  const gtoint::FitInfo& fit_info() const { return fitter_.info(); }
  const std::vector<double>& tensor() const { return B_; }  ///< packed B, empty if not in core

 private:
  void coulomb(const Matrix& D, Matrix& J) const;
  void exchange(const Matrix& D, Matrix& K) const;

  const gtoint::Basis& basis_;
  int threads_;
  std::size_t temp_bytes_;
  gtoint::DensityFitter fitter_;
  std::unique_ptr<JKBuilder> exact_;
  std::vector<double> B_;
};

/// The method make_jk will use: Auto resolved, nothing else changed. Direct, Stored or RI.
JKMethod resolve_jk_method(std::size_t nbf, bool has_aux, const Options& opt);

}  // namespace molscf
