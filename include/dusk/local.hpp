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
// Stage 1 has NO occupied domains or pair prescreening: every cluster holds all active occupied orbitals, so the cost
// is that of one canonical calculation per occupied orbital. Not a production method yet.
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
  double conv = 1e-12;        ///< a sweep converges when no 2x2 rotation raises the functional by more than conv * max(1, F)
  int max_sweeps = 2000;      ///< Jacobi sweeps over all orbital pairs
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
  bool ccsd = false;            ///< also CCSD for each localised orbital (else MP2 only)
  double conv_residual = 1e-10; ///< largest residual element (local MP2 and CCSD)
  double conv_energy = 1e-11;   ///< CCSD energy change between iterations
  int max_iter = 200;
};

struct LocalCorrelationResult {
  double e_hf = 0;
  /// MP2 in the localised occupied / full canonical virtual basis (iterative local MP2, all pairs): equal to
  /// canonical MP2 to the convergence of the iterations. The LNOs are built from these amplitudes.
  double e_mp2_full = 0;
  double e_mp2 = 0;             ///< sum_i E_i(MP2) in the LNO spaces
  double e_ccsd = 0;            ///< sum_i E_i(CCSD) in the LNO spaces (0 unless LocalCorrelationOptions::ccsd)
  /// e_ccsd + (e_mp2_full - e_mp2): the usual MP2 correction for the truncated virtual spaces
  double e_ccsd_corrected = 0;
  std::vector<double> e_mp2_lmo, e_ccsd_lmo;  ///< E_i per localised orbital
  std::vector<int> n_lno;                     ///< LNOs kept per localised orbital (of nvir)
  int nvir = 0;
  LocalizedOrbitals orbitals;
};

/// Closed-shell local MP2 (and CCSD) as described at the top of this file. `hf` must be a converged restricted
/// closed-shell Hartree-Fock result with exact integrals (like dusk::mp2 and dusk::cc); everything else throws
/// std::invalid_argument. std::runtime_error if the local MP2 or CCSD equations do not converge.
LocalCorrelationResult local_correlation(SCF& scf, const Result& hf, const LocalCorrelationOptions& options = {});

}  // namespace dusk
