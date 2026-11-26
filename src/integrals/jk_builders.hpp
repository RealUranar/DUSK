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

/// J by density fitting (Coulomb metric, gtoint::DensityFitter, the 3-index tensor is never formed).
/// K from `exact` (a direct builder) until a fitted RI-K tensor is available.
class RIJBuilder final : public JKBuilder {
 public:
  RIJBuilder(const gtoint::Basis& basis, const gtoint::Basis& aux, const Options& opt, std::unique_ptr<JKBuilder> exact);
  void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) override;

 private:
  const gtoint::Basis& basis_;
  gtoint::DensityFitter fitter_;
  std::unique_ptr<JKBuilder> exact_;
};

/// The method make_jk will use: Auto resolved, nothing else changed. Direct, Stored or RI.
JKMethod resolve_jk_method(std::size_t nbf, bool has_aux, const Options& opt);

}  // namespace molscf
