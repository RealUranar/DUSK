// Internal: orbital response of the coupled-cluster Lagrangian (the relaxed CCSD and CCSD(T) densities).
// cc() hands over the derivatives of its Lagrangian with respect to the Fock matrix and to the integrals; everything
// else (orbital gradient, Z-vector equations, back-transformation) is in cc_relaxed.cpp.
#pragma once

#include <array>
#include <cstddef>
#include <utility>
#include <vector>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"
#include "post/mo_integrals.hpp"
#include "post/tape.hpp"

namespace dusk::ccrelax {

struct Input {
  const Wavefunction* w = nullptr;
  const MOIntegrals* mo = nullptr;
  int nfc = 0;          ///< frozen core orbitals per spin
  std::size_t no = 0;   ///< active occupied spin orbitals
  /// The active spin orbitals in the order of cc(): the `no` occupied ones first, then the virtual ones.
  std::vector<int> spin, orb;
  /// dL/df_pq over the active spin orbitals, every element independent (not symmetrised), HF part not included.
  const Matrix* gam = nullptr;
  /// dL/d<pq||rs>, every element independent: pairs of a block name ("ovvv": o = active occupied, v = virtual, the
  /// tensor is [p][q][r][s] in that block) and the derivative. A block may occur more than once (the contributions
  /// add up); an empty tensor is a zero.
  std::vector<std::pair<const char*, const tn::Tensor*>> gamma2;
  /// L is only defined in canonical orbitals (the (T) energy): also the rotations among the active occupied and
  /// among the virtual orbitals respond. false: L is invariant to them (CCSD) and they are left out.
  bool canonical = false;
};

/// AO spin densities D with Tr(D V) = dL/dx for H + x V in the SCF (HF part included, symmetric).
/// Throws std::runtime_error (degenerate orbitals with `canonical` that are not harmless, Z-vector not converged).
std::array<Matrix, 2> relaxed_density(const Input& in);

}  // namespace dusk::ccrelax
