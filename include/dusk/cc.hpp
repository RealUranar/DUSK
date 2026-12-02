// dusk - coupled cluster on a converged RHF or UHF wavefunction: CCSD, (T), the unrelaxed CCSD and CCSD(T) densities.
//
//   dusk::SCF scf(mol, basis);
//   dusk::Result hf = scf.run();
//   dusk::CCResult r = dusk::cc(scf, hf, {.frozen_core = 1});                            // r.D: CCSD density
//   dusk::CCResult t = dusk::cc(scf, hf, {.frozen_core = 1, .triples_density = true});  // t.D: CCSD(T) density
//
// An unrestricted reference uses the spin-orbital equations (antisymmetrised integrals) evaluated per spin block, a
// restricted one the closed-shell spin-adapted equations (CCOptions::spin_adapted). The Lambda equations and the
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
  /// true (the default): closed-shell spin-adapted equations for a restricted reference, the spin-orbital equations
  /// per spin block (t2 as aa, bb and ab blocks) for an unrestricted one. false: the spin-orbital equations on full
  /// spin-orbital tensors for either reference, many times slower and larger; kept as the cross-check of the tests.
  /// Jobs with triples_density or frozen_orbital_perturbation always take the full spin-orbital equations.
  bool spin_adapted = true;
  bool triples = true;           ///< perturbative (T) energy
  bool density = true;           ///< solve the Lambda equations and build the unrelaxed CCSD density
  /// CCResult::D is the unrelaxed CCSD(T) density instead of the CCSD one (needs triples and density). The Lagrangian
  /// is E_CCSD + E_(T) + Lambda * residual: the Lambda equations get dE_(T)/dt as an extra source, and the density is
  /// the derivative with respect to the Fock matrix at fixed orbitals. The non-iterative E_(T) depends on the Fock
  /// matrix through its diagonal (triples denominator) and through f_ia (disconnected triples) only, so (T) adds
  /// occupied and virtual diagonal elements and an occupied-virtual block, nothing to the occupied-occupied and
  /// virtual-virtual off-diagonal elements. This is the density of pyscf's ccsd_t_rdm_slow / uccsd_t_rdm make_rdm1.
  bool triples_density = false;
  /// Symmetric AO matrix (nbf x nbf, not owned) of a one-electron operator V that is added to the Hamiltonian AFTER
  /// the SCF: the orbitals stay those of `hf`, the Fock matrix of the correlated calculation becomes f + V (elements
  /// between frozen-core and other orbitals are dropped), e_hf becomes <HF|H + V|HF>. (T) then uses the diagonal of
  /// f + V in the denominator and V_ia in the disconnected triples. With V scaled by x, d e_ccsd / dx and
  /// d e_total / dx at x = 0 are Tr(D V) with the unrelaxed CCSD and CCSD(T) density: the finite-difference check
  /// of those densities. nullptr: none.
  const Matrix* frozen_orbital_perturbation = nullptr;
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
  /// The CCSD density, or the CCSD(T) density with CCOptions::triples_density.
  std::array<Matrix, 2> D;
};

/// `hf` must come from `scf.run()` with method "hf", Restricted or Unrestricted reference and exact (not RI)
/// Coulomb/exchange. Throws std::invalid_argument otherwise (also for triples_density without triples and density, or
/// a frozen_orbital_perturbation of the wrong size or not symmetric), std::runtime_error if the amplitude or Lambda
/// equations do not converge within max_iter. The reference is the canonical HF orbitals, so a frozen core is the
/// lowest orbitals by energy.
CCResult cc(SCF& scf, const Result& hf, const CCOptions& options = {});

}  // namespace dusk
