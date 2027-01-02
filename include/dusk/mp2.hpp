// dusk - second-order Moller-Plesset perturbation theory on a converged RHF or UHF wavefunction (ROHF: energy only).
//
//   dusk::SCF scf(mol, basis);
//   dusk::Result hf = scf.run();
//   dusk::MP2Result r = dusk::mp2(scf, hf, {.frozen_core = 1});
//
// One spin-unrestricted code path; a restricted wavefunction is the case of equal alpha and beta orbitals.
// Integrals are the exact four-centre ones from bite, or fitted ones with MP2Options::aux_basis (RI-MP2). Conventions as in scf.hpp (atomic units, bite function order).
#pragma once

#include <array>
#include <span>

#include "dusk/matrix.hpp"
#include "dusk/scf.hpp"

namespace dusk {

struct MP2Options {
  int frozen_core = 0;   ///< lowest occupied orbitals (per spin) left out of the correlation treatment
  bool relaxed = true;   ///< also solve the Z-vector (CPHF) equations for the relaxed density
  bool density = true;   ///< false: energies only (amplitudes not kept, D_unrelaxed empty; needs relaxed = false)
  /// RI-MP2 (density-fitted MP2): the auxiliary basis of the correlation integrals (e.g. load_basis(mol, "def2-svp-rifit"),
  /// the def2/C sets), kept alive by the caller during the call; nullptr: exact four-index integrals. Energy, unrelaxed
  /// and relaxed density are those of the fitted energy (pyscf's dfmp2_native / dfump2_native): every (pq|rs) of the
  /// MP2 amplitudes and Lagrangian is sum_P B_pq^P B_rs^P (Coulomb metric). The Z-vector (CPHF) equations are those of the
  /// SCF with its own J/K, so the density is the derivative of the energy computed; with COSX nearly (dipoles 2e-5 to 3e-4 au off,
  /// its response leaves out the overlap fit).
  /// RHF and UHF; refused for an ROHF reference. With Options::ri_mixed_precision B, the amplitudes and Gamma are single
  /// precision (energies and densities summed in double): 1e-9 to 1e-8 Eh, up to 5e-6 (rms 4e-8) in the AO density of light molecules,
  /// 2e-5 with triple zeta on metals or with diffuse functions (in an orthonormal basis at most 1e-7 for most molecules).
  const bite::Basis* aux_basis = nullptr;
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

/// `hf` must come from `scf.run()` with method "hf", Restricted or Unrestricted reference, and exact Coulomb/exchange (RI-JK
/// and COSX also with MP2Options::aux_basis). Throws std::invalid_argument otherwise, std::runtime_error if the Z-vector solve fails.
/// The relaxed density is the derivative density: its dipole is the derivative of the total MP2 energy with respect
/// to an electric field. Orbitals are the canonical HF ones, so a frozen core is the lowest orbitals by energy.
/// Also accepted: the SCF part of a double hybrid (any J/K method), Restricted or Unrestricted; the result is then the
/// unscaled MP2 on the Kohn-Sham orbitals and eigenvalues (no singles term), as double_hybrid uses it. Its D_relaxed is
/// D_KS plus the unscaled relaxed MP2 correction, whose Z-vector uses the KS orbital Hessian and the KS Fock response
/// (J - K + XC kernel of the SCF part, its own J/K builders): D_KS + c (D_relaxed - D_KS) is the relaxed density of a
/// double hybrid with one scale c = c_os = c_ss (B2PLYP family). For any double hybrid use double_hybrid with
/// DoubleHybridOptions::relaxed_density.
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
/// refused (SCF::gradient, response products); the relaxed density is DoubleHybridOptions::relaxed_density.
struct DoubleHybridOptions {
  /// RI basis of the MP2 part (e.g. "def2-svp-rifit", the def2/C sets); nullptr: exact four-index integrals
  const bite::Basis* aux_basis = nullptr;
  /// frozen core orbitals per spin; -1: chemical_core(scf.molecule()) (ECP cores taken into account), put first by core_first
  int frozen_core = -1;
  /// also the relaxed one-particle density DoubleHybridResult::D_relaxed (an MP2 Lagrangian and a KS Z-vector solve:
  /// about the cost of a relaxed MP2 density, mp2 with relaxed = true); the energies are those without it
  bool relaxed_density = false;
};

struct DoubleHybridResult {
  double e_scf = 0;                    ///< Result::energy of the SCF part
  double e_mp2_os = 0, e_mp2_ss = 0;   ///< unscaled opposite- and same-spin MP2 energies on the KS orbitals
  double c_os = 0, c_ss = 0;           ///< the functional's scalings of them
  double e_pt2 = 0;                    ///< c_os e_mp2_os + c_ss e_mp2_ss
  double e_dispersion = 0;             ///< D4 that is part of the functional (revdsd-pbep86-d4), else 0
  double e_total = 0;                  ///< e_scf + e_pt2 + e_dispersion: the double-hybrid energy
  int frozen_core = 0;                 ///< frozen orbitals per spin that were used
  /// with DoubleHybridOptions::relaxed_density, else empty: the relaxed AO spin densities of the double hybrid (index 0
  /// alpha, 1 beta, both filled for a restricted reference), D_KS + the c_ss / c_os weighted relaxed MP2 correction on
  /// the KS reference (frozen core and aux_basis as for the energy). Its dipole is the field derivative of e_total;
  /// trace(D S) = N. This is the density for property and X-ray structure-factor work (NoSpherA2 -occ).
  std::array<Matrix, 2> D_relaxed;
};

/// The chemical core: orbitals per spin a frozen-core correlation treatment leaves out, summed over the atoms.
/// Per atom the table of pyscf (pyscf.data.elements.chemcore_atm, ORCA's default frozen core agrees on the rows checked,
/// docs/double-hybrids.md): H-Be 0, B-Mg 1, Al-Zn 5, Ga-Sr 9, Y-Cd 14, In-Yb 18, Lu-Hg 23, Tl-Lr 34, Rf-Cn 50,
/// Nh-Og 55 (Z = 0, a ghost: 0). An ECP that replaces n core electrons removes n/2 of them; an ECP larger than the
/// chemical core leaves 0 (pyscf's rule): with the def2 ECPs I 4, Ag 0, Au 0, Pb 4.
/// The one-argument form reads the ECP cores from Molecule::ncore (scf.molecule() after SCF::set_ecp); the second
/// takes them from the centres of load_ecp (EcpCenter::atom, potential.ncore) for a molecule before set_ecp. Hosts
/// pass the result as the frozen_core of mp2, cc, mpn, df_correlation or local_correlation (their default stays 0).
/// std::invalid_argument for Z outside 0 .. 118, ECP core electrons outside 0 .. Z, or an ECP centre whose atom index is
/// outside the molecule.
int chemical_core(int Z, int ecp_core_electrons = 0);
int chemical_core(const Molecule& mol);
int chemical_core(const Molecule& mol, std::span<const bite::EcpCenter> ecp);

/// Puts the chemical core of each element in front of the other occupied orbitals of `w` (columns of C and entries of eps). The correlation methods
/// freeze the first `frozen_core` orbitals, by energy the lowest ones, and these are not always the core: Zn 3s (-5.7 Eh, correlated) lies below
/// Si 2p (-4.2) and P 2p (-5.4), Zn 3s and 3p below Al 2p (-3.2). Call it before a run with frozen_core = chemical_core(scf.molecule()). An orbital
/// belongs to the element with its largest Mulliken population. Returns false and changes nothing if the lowest orbitals are the core. ROHF:
/// std::invalid_argument where something would have to move (the semicanonical orbitals are made, and ordered by energy, inside the methods).
bool core_first(const SCF& scf, Wavefunction& w);

/// Options::method names one of the double hybrids above ("hf": false; std::invalid_argument for an unknown name).
bool is_double_hybrid(const std::string& method);

/// `r`: the converged Result of scf.run() with a double-hybrid Options::method, Restricted or Unrestricted.
/// std::invalid_argument for another method, RestrictedOpen, a bad frozen_core or an unconverged run.
DoubleHybridResult double_hybrid(SCF& scf, const Result& r, const DoubleHybridOptions& options = {});

}  // namespace dusk
