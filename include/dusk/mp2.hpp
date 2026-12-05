// dusk - second-order Moller-Plesset perturbation theory on a converged RHF or UHF wavefunction (ROHF: energy only).
//
//   dusk::SCF scf(mol, basis);
//   dusk::Result hf = scf.run();
//   dusk::MP2Result r = dusk::mp2(scf, hf, {.frozen_core = 1});
//
// One spin-unrestricted code path; a restricted wavefunction is the case of equal alpha and beta orbitals.
// Integrals are the exact four-centre ones from bite. Conventions as in scf.hpp (atomic units, bite function order).
#pragma once

#include <array>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"

namespace dusk {

struct MP2Options {
  int frozen_core = 0;   ///< lowest occupied orbitals (per spin) left out of the correlation treatment
  bool relaxed = true;   ///< also solve the Z-vector (CPHF) equations for the relaxed density
};

struct MP2Result {
  double e_hf = 0;               ///< Result::energy of the reference (perturbations included)
  double e_corr = 0;             ///< e_same_spin + e_opposite_spin + e_singles
  double e_same_spin = 0;        ///< alpha-alpha + beta-beta
  double e_opposite_spin = 0;    ///< alpha-beta
  double e_singles = 0;          ///< ROHF reference only: sum_s sum_ia (F^s_ia)^2 / (e_i - e_a) (0 for RHF and UHF)
  double e_total = 0;            ///< e_hf + e_corr
  /// AO spin densities, HF part plus MP2 correlation part. Unlike Wavefunction::D both spins are always stored
  /// (index 0 alpha, 1 beta; equal for a restricted reference).
  std::array<Matrix, 2> D_unrelaxed;
  std::array<Matrix, 2> D_relaxed;   ///< empty unless MP2Options::relaxed; the orbital response is included
};

/// `hf` must come from `scf.run()` with method "hf", Restricted or Unrestricted reference and exact (not RI)
/// Coulomb/exchange. Throws std::invalid_argument otherwise, std::runtime_error if the Z-vector solve fails.
/// The relaxed density is the derivative density: its dipole is the derivative of the total MP2 energy with respect
/// to an electric field. Orbitals are the canonical HF ones, so a frozen core is the lowest orbitals by energy.
/// RestrictedOpen reference (experimental ROHF): the semicanonical ROHF-MP2 of pyscf and ORCA (RMP2 of Knowles et al.,
/// docs/user-guide.md "MP2 on an ROHF reference"), energy only: `relaxed` must be false (std::invalid_argument
/// otherwise) and D_unrelaxed stays empty; a frozen core is the lowest semicanonical orbitals of each spin.
MP2Result mp2(SCF& scf, const Result& hf, const MP2Options& options = {});

}  // namespace dusk
