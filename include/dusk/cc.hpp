// dusk - coupled cluster on a converged RHF or UHF wavefunction: CCSD, (T), the unrelaxed CCSD and CCSD(T) densities,
// and their orbital-relaxed counterparts (CCOptions::relaxed_density).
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
  /// Jobs with triples_density, frozen_orbital_perturbation or relaxed_density always take the full spin-orbital equations.
  bool spin_adapted = true;
  bool triples = true;           ///< perturbative (T) energy
  bool density = true;           ///< solve the Lambda equations and build the unrelaxed CCSD density
  /// CCResult::D is the unrelaxed CCSD(T) density instead of the CCSD one (needs triples and density). The Lagrangian
  /// is E_CCSD + E_(T) + Lambda * residual: the Lambda equations get dE_(T)/dt as an extra source, and the density is
  /// the derivative with respect to the Fock matrix at fixed orbitals; which (T) energy is differentiated is set by
  /// triples_semicanonical.
  bool triples_density = false;
  /// Which (T) energy the CCSD(T) density (triples_density) and the energy under frozen_orbital_perturbation use when
  /// the Fock matrix has occupied-occupied or virtual-virtual off-diagonal elements (issue #46).
  /// true (the default): the orbital-invariant (T), i.e. the canonical formula evaluated in the semicanonical basis
  /// that diagonalises those two blocks (f_ia kept in the disconnected triples). Like CCSD it is invariant to
  /// rotations among the occupied and among the virtual orbitals, so it is a function of f + V and not of the orbital
  /// choice, and the response of E_CCSD(T) to a one-electron perturbation at fixed orbitals is its derivative. That
  /// derivative has occupied-occupied and virtual-virtual off-diagonal (T) blocks, -1/12 sum t3_ijk z_ljk and
  /// +1/12 sum t3^abc z^dbc (formulae in cc.cpp); this is the density of pyscf's ccsd_t_rdm_slow / uccsd_t_rdm with
  /// for_grad=True and of ORCA's AUTOCI-CCSD(T) unrelaxed density, the one used for analytic CCSD(T) gradients
  /// (Lee and Rendell, J. Chem. Phys. 94, 6229 (1991); Scuseria, J. Chem. Phys. 94, 442 (1991)).
  /// false: the canonical formula with the diagonal of f only, so (T) adds only diagonal elements and f_ia; that
  /// density (pyscf for_grad=False, dusk before issue #46) is the derivative of a formula that changes under such
  /// rotations. Its natural occupations differ by up to ~1e-4 (water cc-pVDZ); kept for comparison.
  /// The relaxed density (relaxed_density) is the same with either choice.
  bool triples_semicanonical = true;
  /// Symmetric AO matrix (nbf x nbf, not owned) of a one-electron operator V that is added to the Hamiltonian AFTER
  /// the SCF: the orbitals stay those of `hf`, the Fock matrix of the correlated calculation becomes f + V (elements
  /// between frozen-core and other orbitals are dropped), e_hf becomes <HF|H + V|HF>. (T) is evaluated in the
  /// semicanonical basis of f + V (triples_semicanonical; false: the diagonal of f + V in the denominator), with V_ia
  /// in the disconnected triples. With V scaled by x, d e_ccsd / dx and d e_total / dx at x = 0 are Tr(D V) with the
  /// unrelaxed CCSD and CCSD(T) density: the finite-difference check of those densities. nullptr: none.
  const Matrix* frozen_orbital_perturbation = nullptr;
  /// Also build CCResult::D_relaxed, the orbital-relaxed density: Tr(D_relaxed V) is the derivative of the energy for
  /// a real one-electron perturbation x V that is in the Hamiltonian BEFORE the SCF, so that the Hartree-Fock orbitals
  /// respond (an electric field through the SCF). Of e_ccsd, or of e_total = CCSD(T) with triples_density. Needs
  /// density; cannot be combined with frozen_orbital_perturbation. On top of the unrelaxed density: the derivative of
  /// the Lagrangian with respect to the integrals (two-particle density, one more reverse pass, plus the (T) terms),
  /// the orbital gradient from it, and one Z-vector (CPHF) solve. With a frozen core the core-active rotations are
  /// included; with triples_semicanonical = false for CCSD(T) also the occupied-occupied and virtual-virtual ones,
  /// because that (T) formula holds in canonical orbitals only (the invariant (T) needs none: its off-diagonal
  /// density blocks give the same result). Throws std::runtime_error in that case if two orbitals of one spin are
  /// degenerate (within 1e-6 Eh) and the (T) energy is not stationary for their rotation (a degeneracy that symmetry
  /// does not make harmless), and if the Z-vector equations do not converge.
  bool relaxed_density = false;
};

struct CCResult {
  double e_hf = 0;           ///< Result::energy of the reference (perturbations included)
  double e_ccsd_corr = 0;    ///< CCSD correlation energy
  double e_triples = 0;      ///< (T) correction; 0 unless CCOptions::triples
  double e_ccsd = 0;         ///< e_hf + e_ccsd_corr
  double e_total = 0;        ///< e_ccsd + e_triples
  int iterations = 0;        ///< amplitude iterations
  int iterations_lambda = 0; ///< Lambda iterations (0 unless CCOptions::density)
  /// CCSD(T) density (triples_density): t and z of every triple were kept from the energy loop for the
  /// occupied-occupied block; false: they did not fit Options::memory_mb and were recomputed (same density)
  bool triples_kept = false;
  /// AO spin densities (index 0 alpha, 1 beta; equal for a restricted reference), HF part included, symmetrised.
  /// Empty unless CCOptions::density. Orbitals are frozen: this is the unrelaxed density, no orbital response.
  /// The CCSD density, or the CCSD(T) density with CCOptions::triples_density.
  std::array<Matrix, 2> D;
  /// Orbital-relaxed AO spin densities (same layout as D), empty unless CCOptions::relaxed_density: of CCSD, or of
  /// CCSD(T) with CCOptions::triples_density. Its dipole is the finite-field derivative of the energy; D's is not.
  std::array<Matrix, 2> D_relaxed;
};

/// `hf` must come from `scf.run()` with method "hf", Restricted or Unrestricted reference and exact (not RI)
/// Coulomb/exchange. Throws std::invalid_argument otherwise (also for triples_density without triples and density, or
/// a frozen_orbital_perturbation of the wrong size or not symmetric, relaxed_density without density or together with
/// frozen_orbital_perturbation), std::runtime_error if the amplitude or Lambda
/// equations do not converge within max_iter. The reference is the canonical HF orbitals, so a frozen core is the
/// lowest orbitals by energy.
CCResult cc(SCF& scf, const Result& hf, const CCOptions& options = {});

}  // namespace dusk
