// Internal: one-electron matrices and the Coulomb/exchange builders on top of gtoint.
#pragma once

#include <memory>
#include <span>
#include <vector>

#include <gtoint/basis.hpp>

#include "molscf/matrix.hpp"
#include "molscf/options.hpp"

namespace molscf {

struct OneElectron {
  Matrix S, T, V;  ///< overlap, kinetic, nuclear attraction (minus sign included)
};
OneElectron one_electron(const gtoint::Basis& basis, std::span<const gtoint::PointCharge> nuclei, const Options& opt);

class JKBuilder {
 public:
  virtual ~JKBuilder() = default;
  /// For each symmetric density: J = (mu nu|la si) D, K = (mu la|nu si) D (no factor 1/2). Either output may be null.
  virtual void build(const std::vector<Matrix>& D, std::vector<Matrix>* J, std::vector<Matrix>* K) = 0;
};

/// `aux` is the density-fitting basis or null. JKMethod::RI without `aux` throws std::invalid_argument; Stored
/// throws std::runtime_error if it does not fit Options::memory_mb. Both bases must outlive the builder.
std::unique_ptr<JKBuilder> make_jk(const gtoint::Basis& basis, const gtoint::Basis* aux, const Options& opt);

}  // namespace molscf
