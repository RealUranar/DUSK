// dusk - third- and fourth-order Moller-Plesset perturbation theory (MP3, MP4(SDQ), MP4) on a converged RHF or UHF
// wavefunction, with the unrelaxed one-particle density.
//
//   dusk::SCF scf(mol, basis);
//   dusk::Result hf = scf.run();
//   dusk::MPnResult r = dusk::mpn(scf, hf, {.method = dusk::MPnMethod::MP4});
//
// One spin-orbital code path (src/post/mpn.cpp); a restricted wavefunction is the case of equal alpha and beta
// orbitals. Integrals are the exact four-centre ones from bite. Conventions as in scf.hpp.
// The density is the one of ORCA's AutoCI "density unrelaxed" (what NoSpherA2 reads): occupied-occupied and
// virtual-virtual blocks are the derivative of the MPn energy with respect to the Fock matrix at fixed orbitals;
// the occupied-virtual block is empty for MP3 and holds two fourth-order terms for MP4(SDQ) and MP4.
#pragma once

#include <array>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"

namespace dusk {

enum class MPnMethod { MP3, MP4SDQ, MP4 };

struct MPnOptions {
  MPnMethod method = MPnMethod::MP3;
  int frozen_core = 0;  ///< lowest occupied orbitals (per spin) left out of the correlation treatment
  bool density = true;  ///< also build the unrelaxed density
};

struct MPnResult {
  double e_hf = 0;      ///< Result::energy of the reference
  double e2 = 0;        ///< second-order correlation energy
  double e3 = 0;        ///< third-order energy
  double e4_sdq = 0;    ///< fourth order, singles + doubles + quadruples; 0 for MP3
  double e4_t = 0;      ///< fourth order, triples; 0 unless MPnMethod::MP4
  double e_corr = 0;    ///< e2 + e3 + e4_sdq + e4_t
  double e_total = 0;   ///< e_hf + e_corr
  /// AO spin densities (index 0 alpha, 1 beta), HF part plus correlation part; empty unless MPnOptions::density
  std::array<Matrix, 2> D;
};

/// `hf` must come from `scf.run()` with method "hf", Restricted or Unrestricted reference and exact (not RI)
/// Coulomb/exchange. Throws std::invalid_argument otherwise. Canonical HF orbitals: a frozen core is the lowest
/// orbitals by energy.
MPnResult mpn(SCF& scf, const Result& hf, const MPnOptions& options = {});

}  // namespace dusk
