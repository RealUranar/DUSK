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
  bool density = true;   ///< false: energies only (amplitudes not kept, D_unrelaxed empty; needs relaxed = false)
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
/// Also accepted: the SCF part of a double hybrid (any J/K method) with relaxed = false; the result is then the
/// unscaled MP2 on the Kohn-Sham orbitals and eigenvalues (no singles term), as double_hybrid uses it.
/// RestrictedOpen reference (experimental ROHF): the semicanonical ROHF-MP2 of pyscf and ORCA (RMP2 of Knowles et al.,
/// docs/user-guide.md "MP2 on an ROHF reference"), energy only (as density = false): `relaxed` must be false
/// (std::invalid_argument otherwise) and D_unrelaxed stays empty; a frozen core is the lowest
/// semicanonical orbitals of each spin.
MP2Result mp2(SCF& scf, const Result& hf, const MP2Options& options = {});

/// Double hybrids. SCF::run() with Options::method = "b2plyp" (or b2gp-plyp, mpw2plyp, dsd-pbep86,
/// revdsd-pbep86-d4, pwpb95, pbe0-dh, pbe-qidh; case, '-' and '_' ignored) converges the SCF PART only: exact exchange
/// and scaled semi-local exchange and correlation, Result::energy without the MP2 term. double_hybrid adds it:
///
///   dusk::SCF scf(mol, basis, {.method = "b2plyp"});
///   dusk::Result r = scf.run();
///   bite::Basis ri = dusk::load_basis(mol, "def2-svp-rifit");
///   double e = dusk::double_hybrid(scf, r, {.aux_basis = &ri}).e_total;   // or {} for exact integrals
///
/// Parameters and their sources: docs/double-hybrids.md. Gradients and response properties of double hybrids are
/// refused (SCF::gradient, response products).
struct DoubleHybridOptions {
  /// RI basis of the MP2 part (e.g. "def2-svp-rifit", the def2/C sets); nullptr: exact four-index integrals
  const bite::Basis* aux_basis = nullptr;
  /// frozen core orbitals per spin; -1: the chemical core as ORCA and pyscf freeze it (per atom: H-He 0, Li-Ne 1,
  /// Na-Ar 5; heavier atoms throw, give the number)
  int frozen_core = -1;
};

struct DoubleHybridResult {
  double e_scf = 0;                    ///< Result::energy of the SCF part
  double e_mp2_os = 0, e_mp2_ss = 0;   ///< unscaled opposite- and same-spin MP2 energies on the KS orbitals
  double c_os = 0, c_ss = 0;           ///< the functional's scalings of them
  double e_pt2 = 0;                    ///< c_os e_mp2_os + c_ss e_mp2_ss
  double e_dispersion = 0;             ///< D4 that is part of the functional (revdsd-pbep86-d4), else 0
  double e_total = 0;                  ///< e_scf + e_pt2 + e_dispersion: the double-hybrid energy
  int frozen_core = 0;                 ///< frozen orbitals per spin that were used
};

/// Options::method names one of the double hybrids above ("hf": false; std::invalid_argument for an unknown name).
bool is_double_hybrid(const std::string& method);

/// `r`: the converged Result of scf.run() with a double-hybrid Options::method, Restricted or Unrestricted.
/// std::invalid_argument for another method, RestrictedOpen, a bad frozen_core or an unconverged run.
DoubleHybridResult double_hybrid(SCF& scf, const Result& r, const DoubleHybridOptions& options = {});

}  // namespace dusk
