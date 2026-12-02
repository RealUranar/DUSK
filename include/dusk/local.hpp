// dusk - localised occupied orbitals and local correlation (issue #10, stage 1: closed shell, small molecules).
//
//   dusk::LocalizedOrbitals lmo = dusk::localize_occupied(scf, hf, {.method = dusk::Localization::PipekMezey,
//                                                                    .frozen_core = 1});
//   dusk::LocalCorrelationResult r = dusk::local_correlation(scf, hf, {.frozen_core = 1, .lno_threshold = 1e-6});
//
// Scheme (docs/HANDOVER.md, "Local correlation"): cluster-in-molecule with local natural orbitals. The occupied
// orbitals are localised (Foster-Boys or Pipek-Mezey); the local MP2 amplitudes in the localised basis give, for each
// localised orbital i, a virtual density built from its pairs ij; its eigenvectors with occupation above
// lno_threshold are the local natural orbitals (LNOs) of i. MP2 and, optionally, CCSD are then solved for each i in
// the space (all active occupied orbitals) + (LNOs of i), and E_i = sum_j sum_ab (2 (ia|jb) - (ib|ja)) tau_ij^ab with
// i fixed is kept. The correlation energy is sum_i E_i. With lno_threshold <= 0 every virtual orbital is kept and the
// result equals canonical MP2 / CCSD (the correctness anchor of the tests).
// Stage 2 adds the cluster construction (all new thresholds default to 0 = off = stage 1): strong-pair selection of
// the cluster's occupied orbitals (pair_threshold) and an atomic domain for its integrals (domain_threshold). The
// local MP2 of the whole molecule (which selects the pairs and builds the LNOs) is still done for all pairs in the
// full canonical virtual space with the full four-index AO integrals: its cost is that of a canonical MP2 (no PAOs,
// no distant-pair prescreening). Not a production method yet.
// Stage 3: (T) per cluster (`triples`), partitioned to the central orbital like the CCSD energy (src/post/cc_rhf.cpp,
// triples_central).
// Stage 4: density fitting (`aux_basis`) of the full-molecule (ia|jb) and of every cluster, with local fitting domains;
// the full-molecule MP2 is now the canonical MP2 turned to the localised orbitals (no iterations, no nbf^4 tensor
// with aux_basis).
// Stage 5: (a) unrelaxed MP2 / CCSD one-particle densities, closed shell (`density`); (b) UHF references
// (`open_shell`): spin-orbital clusters, MP2 / CCSD / (T); (c) density fitting (`aux_basis`) for (b).
// References: Foster, Boys, Rev. Mod. Phys. 32, 300 (1960); Pipek, Mezey, J. Chem. Phys. 90, 4916 (1989);
// Pulay, Saebo, Theor. Chim. Acta 69, 357 (1986) (local MP2 equations in non-canonical occupied orbitals);
// Li, Ma, Jiang, J. Comput. Chem. 23, 237 (2002) and Li, Piecuch, Gour, Li, J. Chem. Phys. 131, 114109 (2009)
// (cluster-in-molecule); Rolik, Kallay, J. Chem. Phys. 135, 104111 (2011) (local natural orbitals).
#pragma once

#include <array>
#include <vector>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"

namespace dusk {

enum class Localization {
  Boys,        ///< Foster-Boys: maximise sum_i |<i|r|i>|^2 (= minimise the sum of orbital spreads)
  PipekMezey,  ///< Pipek-Mezey with Mulliken charges: maximise sum_i sum_A (Q_A,ii)^2
};

struct LocalizeOptions {
  Localization method = Localization::PipekMezey;
  int frozen_core = 0;        ///< lowest canonical occupied orbitals left out (kept canonical, not rotated)
  /// converged when no 2x2 rotation and no second-order step on the whole orbital Hessian (src/post/localize.cpp) raises
  /// the functional by more than conv * max(1, F): a local maximum, not a saddle point
  double conv = 1e-12;
  int max_sweeps = 2000;      ///< Jacobi sweeps over all orbital pairs
  /// -1 (default): restricted closed-shell reference only, as before. 0 / 1: the alpha / beta occupied orbitals of an
  /// unrestricted reference (frozen_core counts per spin); any other reference then throws.
  int spin = -1;
};

struct LocalizedOrbitals {
  Matrix C;          ///< nbf x nocc: frozen core (canonical, unchanged) first, then the localised active orbitals
  Matrix U;          ///< nact x nact orthogonal: C_localised = C_canonical,active U
  double functional = 0;            ///< value of the chosen functional (Boys: origin at 0, bohr^2)
  double functional_canonical = 0;  ///< the same functional for the canonical active orbitals
  int sweeps = 0;
  bool converged = false;
  /// Per localised active orbital: centroid <i|r|i> (bohr), spread <i|r^2|i> - |<i|r|i>|^2 (bohr^2) and Mulliken
  /// charges per atom (Q_A,ii, natom each). Filled for either method.
  std::vector<std::array<double, 3>> centroid;
  std::vector<double> spread;
  std::vector<std::vector<double>> charges;
};

/// Localises the doubly occupied orbitals of a converged restricted closed-shell HF or KS wavefunction (rotation
/// within the active occupied space only: energy and density are unchanged). Throws std::invalid_argument for an
/// unrestricted or restricted open-shell reference, an unconverged one, or a bad frozen_core.
LocalizedOrbitals localize_occupied(SCF& scf, const Result& hf, const LocalizeOptions& options = {});

struct LocalCorrelationOptions {
  int frozen_core = 0;
  Localization localization = Localization::PipekMezey;
  /// Occupation threshold of the local natural orbitals: those with |occupation| < lno_threshold are dropped.
  /// <= 0 keeps all virtual orbitals (the result then equals the canonical one).
  double lno_threshold = 1e-6;
  /// Strong-pair selection (stage 2), Eh: the occupied orbitals of the cluster of i are i and every j with
  /// |e_ij + e_ji| >= pair_threshold, e_ij the local MP2 pair energies of the full calculation; the LNOs of i are
  /// built from these pairs only. The weak pairs enter e_ccsd_corrected at the MP2 level. <= 0: every pair is strong.
  double pair_threshold = 0;
  /// Atomic domain of a cluster (stage 2): > 0 projects the cluster orbitals (its occupied orbitals and LNOs) onto
  /// the basis functions of the atoms on which one of its occupied orbitals has a Mulliken gross population of at
  /// least domain_threshold (least squares in the overlap metric, then orthonormalised - virtual directions with an
  /// overlap eigenvalue below 1e-6 are dropped - and semicanonicalised with the AO Fock matrix; the small
  /// occupied-virtual Fock block this creates is neglected) and computes the cluster integrals in that smaller basis.
  /// <= 0: no projection (cluster integrals in the full basis).
  double domain_threshold = 0;
  bool ccsd = false;            ///< also CCSD for each localised orbital (else MP2 only)
  /// (T) per cluster (stage 3; needs ccsd, std::invalid_argument otherwise): the closed-shell (T) of the cluster's
  /// semicanonical orbitals with its first occupied index turned back to the localised orbital i, so that the cluster
  /// energies add up to the canonical (T) when no cluster is truncated.
  bool triples = false;
  /// Density fitting of every two-electron integral (stage 4; not owned, e.g. load_basis(mol, "def2-svp-rifit")):
  /// the full-molecule (ia|jb) and the cluster integrals, with a domain the auxiliary functions of the domain atoms
  /// only. Zero thresholds then give the canonical density-fitted energies of dusk::df_correlation. nullptr: exact
  /// four-index integrals.
  const bite::Basis* aux_basis = nullptr;
  /// Unrelaxed one-particle densities (stage 5a; closed shell only, exact integrals only, std::invalid_argument
  /// otherwise): LocalCorrelationResult::D_mp2 and, with ccsd, D_ccsd. Each cluster contributes the dL/df of its
  /// MP2 / CCSD Lagrangian with the first occupied index of the Lagrange multipliers projected on its central
  /// localised orbital (docs/HANDOVER.md, "Local correlation", stage 5); without truncation the sum is the canonical
  /// unrelaxed density of dusk::mp2 / dusk::cc.
  bool density = false;
  /// With density and ccsd: also LocalCorrelationResult::D_ccsd_corrected (experimental singles correction of the
  /// occupied-virtual block, see there). Costs the o v^3 integrals (ia|bc) of the whole molecule. Ignored otherwise.
  bool density_singles_correction = false;
  /// Accept an unrestricted (UHF) reference (stage 5b): alpha and beta occupied orbitals localised separately, one
  /// cluster per localised spin orbital, spin-orbital MP2 / CCSD / (T) in it. false (default): a UHF reference throws as
  /// before. With aux_basis every integral is fitted (no local fitting domains: open shell has no domains); zero
  /// thresholds then give df_correlation's fitted UHF energies (DFCorrelationOptions::open_shell). Not with
  /// domain_threshold > 0 or density (std::invalid_argument). The spin-orbital LNO occupations are smaller than the
  /// closed-shell spin-summed ones, so the same lno_threshold keeps fewer LNOs (thresholds are not comparable).
  bool open_shell = false;
  double conv_residual = 1e-10; ///< largest residual element of the cluster CCSD
  double conv_energy = 1e-11;   ///< CCSD energy change between iterations
  int max_iter = 200;
};

struct LocalCorrelationResult {
  double e_hf = 0;
  /// MP2 in the localised occupied / full canonical virtual basis (the canonical amplitudes turned to the localised
  /// orbitals = the local MP2 solution for all pairs): equal to canonical (or, with aux_basis, density-fitted) MP2.
  /// The pair energies and the LNOs are built from these amplitudes.
  double e_mp2_full = 0;
  double e_mp2 = 0;             ///< sum_i E_i(MP2) in the cluster spaces (the same spaces as the CCSD)
  double e_ccsd = 0;            ///< sum_i E_i(CCSD) in the cluster spaces (0 unless LocalCorrelationOptions::ccsd)
  /// e_ccsd + (e_mp2_full - e_mp2): the usual MP2 correction for the truncated spaces (LNOs, weak pairs, domains)
  double e_ccsd_corrected = 0;
  double e_triples = 0;         ///< sum_i E_i((T)) (0 unless LocalCorrelationOptions::triples); not MP2-corrected
  std::vector<double> e_mp2_lmo, e_ccsd_lmo, e_triples_lmo;  ///< E_i per localised orbital
  std::vector<int> n_lno;                     ///< LNOs kept per localised orbital (of nvir)
  std::vector<int> n_occ;                     ///< occupied orbitals of the cluster of each localised orbital (of nact)
  /// Basis functions and atoms of each cluster's integrals: the full basis without a domain, 0 for a cluster whose
  /// MP2 was taken from the full-molecule integrals (MP2 only, domain_threshold <= 0).
  std::vector<int> n_bf, n_atoms;
  std::vector<int> n_aux;                     ///< auxiliary functions of each cluster's fit (0 without aux_basis)
  Matrix pair_energies;                       ///< e_ij of the full local MP2 (nact x nact; E_i = sum_j e_ij)
  int nvir = 0;
  LocalizedOrbitals orbitals;
  /// Only with LocalCorrelationOptions::density: AO spin densities (index 0 alpha, 1 beta, equal here) of HF plus the
  /// summed cluster shares of the unrelaxed MP2 / CCSD correlation density; D_ccsd empty without ccsd.
  std::array<Matrix, 2> D_mp2, D_ccsd;
  /// Only with LocalCorrelationOptions::density_singles_correction: D_ccsd plus a correction of its occupied-virtual
  /// block for the truncated cluster spaces, in the spirit of e_ccsd_corrected: 2 sym(|i> s_i) with s_i the model singles
  /// of the whole molecule (CCSD T1 equation with T2 = MP2 amplitudes, only the terms linear in T1; src/post/local_corr.cpp)
  /// minus the same model singles of i's cluster, first occupied index turned to i. Equal to D_ccsd without truncation.
  /// EXPERIMENTAL, not uniformly better (def2-SVP, dipole error against canonical CCSD in au, D_ccsd -> this): water
  /// dimer lno 1e-6 1.13e-3 -> 2.8e-4, 1e-7 1.55e-4 -> 4.2e-5, but lno/pair/domain 1e-5/1e-4/1e-2 6.8e-4 -> 9.5e-4 and
  /// water lno 1e-5 2.0e-4 -> 1.2e-3 (docs/HANDOVER.md, "Local correlation", stage 5a).
  std::array<Matrix, 2> D_ccsd_corrected;
  /// Open shell (LocalCorrelationOptions::open_shell with a UHF reference): the per-orbital vectors above and
  /// pair_energies run over the localised active spin orbitals, alpha first, then beta; lmo_spin gives the spin of
  /// each (empty for a closed-shell reference). `orbitals` then holds the alpha ones, orbitals_beta the beta ones;
  /// n_lno counts the LNOs of both spins and nvir all virtual spin orbitals. Pair energies are spin-orbital ones,
  /// e_IJ = 1/4 sum_AB <IJ||AB> t_IJ^AB, so pair_threshold compares |e_IJ + e_JI| of spin-orbital pairs.
  std::vector<int> lmo_spin;
  LocalizedOrbitals orbitals_beta;
};

/// Closed-shell local MP2 (and CCSD) as described at the top of this file. `hf` must be a converged restricted
/// closed-shell Hartree-Fock result with exact integrals (like dusk::mp2 and dusk::cc); everything else throws
/// std::invalid_argument. std::runtime_error if the local MP2 or CCSD equations do not converge.
LocalCorrelationResult local_correlation(SCF& scf, const Result& hf, const LocalCorrelationOptions& options = {});

}  // namespace dusk
