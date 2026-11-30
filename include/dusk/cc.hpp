// dusk - coupled cluster on a converged RHF or UHF wavefunction: CCSD, (T) and the unrelaxed CCSD density.
//
//   dusk::SCF scf(mol, basis);
//   dusk::Result hf = scf.run();
//   dusk::CCResult r = dusk::cc(scf, hf, {.frozen_core = 1});
//
// One spin-orbital code path (antisymmetrised integrals, standard spin-orbital CCSD equations); a restricted
// wavefunction is the case of equal alpha and beta orbitals. Correct first, not fast. The Lambda equations and the
// density are the derivatives of the CCSD Lagrangian, obtained by reverse-mode differentiation of the amplitude
// equations (src/post/tape.hpp). Integrals are the exact four-centre ones from bite. Atomic units.
#pragma once

#include <array>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"

namespace dusk {

struct CCOptions {
  int frozen_core = 0;           ///< lowest occupied orbitals (per spin) left out of the correlation treatment
  double conv_energy = 1e-11;    ///< change of the CCSD correlation energy between two iterations
  double conv_residual = 1e-10;  ///< largest element of the amplitude (and Lambda) residual
  int max_iter = 100;            ///< per equation set (amplitudes, Lambda)
  bool triples = true;           ///< perturbative (T) energy
  bool density = true;           ///< solve the Lambda equations and build the unrelaxed CCSD density
};

struct CCResult {
  double e_hf = 0;           ///< Result::energy of the reference (perturbations included)
  double e_ccsd_corr = 0;    ///< CCSD correlation energy
  double e_triples = 0;      ///< (T) correction; 0 unless CCOptions::triples
  double e_ccsd = 0;         ///< e_hf + e_ccsd_corr
  double e_total = 0;        ///< e_ccsd + e_triples
  int iterations = 0;        ///< amplitude iterations
  int iterations_lambda = 0; ///< Lambda iterations (0 unless CCOptions::density)
  /// AO spin densities (index 0 alpha, 1 beta; equal for a restricted reference), HF part included, symmetrised.
  /// Empty unless CCOptions::density. Orbitals are frozen: this is the unrelaxed density, no orbital response.
  std::array<Matrix, 2> D;
};

/// `hf` must come from `scf.run()` with method "hf", Restricted or Unrestricted reference and exact (not RI)
/// Coulomb/exchange. Throws std::invalid_argument otherwise, std::runtime_error if the amplitude or Lambda
/// equations do not converge within max_iter. The reference is the canonical HF orbitals, so a frozen core is the
/// lowest orbitals by energy.
CCResult cc(SCF& scf, const Result& hf, const CCOptions& options = {});

}  // namespace dusk
