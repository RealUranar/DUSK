// dusk - Hessian (analytic, or by central differences of analytic gradients), harmonic frequencies, RRHO
// thermochemistry.
//
//   dusk::Options o;
//   o.convergence = dusk::Convergence::tight();             // the Hessian is as exact as the gradients are
//   o.convergence.commutator = 1e-9;                        // (docs/hessian.md: the step study)
//   dusk::HessianResult h = dusk::hessian_fd(mol, "def2-svp", o);
//   dusk::Frequencies f = dusk::frequencies(h.molecule, h.hessian);
//   dusk::Thermo t = dusk::thermo(h.molecule, f, h.energy);   // 298.15 K, 1 atm, sigma from the geometry (2: C2v)
//   dusk::ThermoOptions to;  to.qrrho_entropy = to.qrrho_enthalpy = true;       // quasi-RRHO (Grimme; Li, Head-Gordon)
//   dusk::Thermo q = dusk::thermo(h.molecule, f, h.energy, to);
//   f.frequencies;   // cm^-1, ascending, imaginary ones negative
//   t.zpe; t.h; t.g; // hartree
//
// The analytic Hessian (closed-shell RHF and LDA / GGA / hybrid Kohn-Sham, exact integrals or density fitting;
// docs/hessian-analytic.md) gives the same HessianResult from
// one SCF:
//   dusk::SCF scf(mol, dusk::load_basis(mol, "def2-svp"), o);
//   dusk::Result r = scf.run();
//   dusk::HessianResult h = dusk::hessian_analytic(scf, r);
//
// The finite-difference Hessian: 6N displaced gradients (+-step on every Cartesian coordinate), symmetrised. With the SCF overloads one SCF
// object per geometry (as dusk/opt.hpp), each run() started from the reference geometry's orbitals (Loewdin-
// orthonormalised in the new overlap metric), the displacements run one after the other (each SCF uses
// Options::threads). Frequencies and thermochemistry follow pyscf.hessian.thermo (isotope-averaged masses, translations
// and rotations projected out of the mass-weighted Hessian, rigid rotor - harmonic oscillator, ideal gas, the rotational
// symmetry number from the geometry, optional quasi-RRHO).
// docs/hessian.md describes the method, the step size and the tests.
#pragma once

#include <array>
#include <filesystem>
#include <functional>
#include <optional>
#include <string>
#include <vector>

#include "dusk/input.hpp"
#include "dusk/opt.hpp"
#include "dusk/scf.hpp"

namespace dusk {

struct HessianOptions {
  /// Central-difference step of every Cartesian coordinate, bohr, > 0. The truncation error falls as step^2, the
  /// error from the SCF's residual gradient noise rises as 1/step: docs/hessian.md has the step study (water and
  /// ammonia, def2-SVP: 1e-3 is the best step with Convergence::tight(), about 4e-6 hartree/bohr^2 from the analytic
  /// Hessian, and 4e-7 with a commutator converged to 1e-9; 5e-3 has a truncation error of 1e-5, CO2 1e-4).
  double step = 1e-3;
  bool grid_response = true;  ///< SCF overloads: SCF::gradient(r, grid_response)
  int verbosity = 0;          ///< 1: one line per displacement on stdout
  /// Called after every evaluation: (done, total), total = 6N + 1 (the reference first)
  std::function<void(int, int)> on_evaluation;
};

struct HessianResult {
  Molecule molecule;           ///< the reference geometry (bohr)
  double energy = 0;           ///< at `molecule`
  Matrix gradient;             ///< natom x 3 at `molecule`, hartree/bohr
  Matrix hessian;              ///< 3N x 3N, hartree/bohr^2, index 3 * atom + xyz, symmetrised
  /// Largest |H_ij - H_ji| / 2 of the differences before symmetrisation: a lower bound of their numerical error
  double asymmetry = 0;
  int evaluations = 0;         ///< 6N + 1 (hessian_analytic: 1)
  int cphf_iterations = 0;     ///< hessian_analytic: iterations of the coupled-perturbed equations (0 for hessian_fd)
  int cphf_restarts = 0;       ///< hessian_analytic: how often the XC screening was tightened or dropped
  bool cphf_block = false;     ///< hessian_analytic: solved by the block solver (HessianAnalyticOptions::cphf_block)
  /// hessian_analytic: the largest element of the residuals of the coupled-perturbed equations, over all right-hand sides (0 for
  /// hessian_fd). Block solver: the true one, with the response of the solution itself. Conjugate gradients (the fallback too): with the
  /// sum of the responses of their steps, so that errors of those (integral_threshold) do not show.
  double cphf_residual = 0;
  std::optional<Result> scf;   ///< SCF overloads: the SCF result at `molecule`
};

/// The Hessian of f by central differences of its gradient at `m` (f at m first, then m -+ step on every coordinate).
/// f must be deterministic and its gradient consistent with its energy (as for dusk::optimize). Throws
/// std::invalid_argument for no atoms, step <= 0 or not finite, and for an energy that is not finite or a gradient that
/// is not natom x 3 and finite; exceptions of f propagate unchanged.
HessianResult hessian_fd(const Molecule& m, const EnergyGradientFunction& f, const HessianOptions& ho = {});
/// The SCF energy: make(m) for the reference and for every displaced geometry, each displaced run() started from the
/// reference orbitals, then SCF::gradient(r, ho.grid_response). Every case SCF::gradient refuses (ROHF, COSX with the overlap
/// fit, a J/K callback, an unconverged SCF, ...) throw from the reference geometry, before any displacement; COSX without
/// the fit is differenced like any other gradient (docs/cosx.md "Frequencies": use cosx_grid_level >= 2). `add`, if given, is
/// added to the energy and gradient (a dispersion correction); HessianResult::scf->energy does not include it.
HessianResult hessian_fd_scf(const Molecule& m, const SCFFactory& make, const HessianOptions& ho = {},
                             const EnergyGradientFunction& add = {});
/// hessian_fd_scf with SCF(mol, load_basis(mol, basis), o) and load_ecp(mol, basis) (empty for an all-electron basis).
/// o is used as given: with the default Convergence (normal) the water HF/def2-SVP Hessian is ~2e-4 hartree/bohr^2
/// (0.8 cm^-1) off pyscf's analytic one, with tight() and commutator 1e-9 3e-7 (dusk_cli task=freq tightens itself).
HessianResult hessian_fd(const Molecule& m, const std::string& basis, const Options& o, const HessianOptions& ho = {});
/// hessian_fd_scf with make_scf(in) at every geometry (in.positions replaced); in.start, if set, starts the reference
/// run. Model terms are refused (std::invalid_argument), as by optimize(Input).
HessianResult hessian_fd(const Input& in, const HessianOptions& ho = {});

struct HessianAnalyticOptions {
  /// Largest element of the residual of the coupled-perturbed (CPHF / CPKS) equations, hartree, > 0; every one of the 3N
  /// right-hand sides is iterated below it. The Hessian's error from it is of the same order (1e-9: < 1e-8 hartree/bohr^2).
  double cphf_tolerance = 1e-9;
  /// Grid level (1 to 5) of the exchange-correlation kernel in those equations; 0, or not below Options::grid_level: the SCF's grid. The rest of
  /// the Hessian stays on that. docs/hessian-analytic.md, "Grid of the response", has the errors
  int cphf_grid_level = 0;
  int cphf_max_iterations = 60;  ///< >= 1; std::runtime_error when reached
  /// Kohn-Sham: the grid points and weights move with the atoms, as in the energy. The exchange-correlation part then comes from
  /// differences of its analytic first derivatives (12 natom passes). false: the grid is held fixed (pyscf's Hessian), which is
  /// wrong where tight functions move against their atom's points (As to Kr, 3d metals, K, Ca)
  bool grid_response = true;
  int verbosity = 0;             ///< 1: one line per CPHF iteration, the time and (Linux) the resident memory of every part on stdout
  /// Right-hand sides per call of the response products (CPHF trials, both spins of one coordinate count once), >= 0;
  /// 0: as many as fit 1/4 of Options::memory_mb (10 nbf^2 doubles each). The batches change only the screening
  /// maxima of the J/K builders: the Hessian agrees to rounding (water: < 1e-12 hartree/bohr^2).
  int cphf_batch = 0;
  /// XC response of the coupled-perturbed equations from the occupied-orbital factors of the trials, with a screening; the residual
  /// is checked at the end with nothing left out, and the iterations go on where it exceeds cphf_tolerance; a breakdown of the
  /// iterations starts them again without the screening. Small molecules take the other route
  /// (docs/hessian-analytic.md, "XC response of the CPHF"). false: from the nbf x nbf density changes, without that check.
  bool cphf_xc_occupied = true;
  /// Factor on the threshold of that screening (>= 0; 0: nothing is left out). Speed only: the check does not depend on it,
  /// and a value so large that the iterations break down costs a second solution.
  double cphf_xc_screening = 1;
  /// All right-hand sides in one common subspace (fewer response products, and a check of the true residual at the end), with
  /// the conjugate gradients per right-hand side as the fallback; false: only those. HessianResult::cphf_block tells which.
  bool cphf_block = true;
};

/// Analytic Hessian of the SCF energy of `r` (restricted or unrestricted), the Result of scf's last run(): the second derivative at
/// fixed density, the derivative Fock matrices of the 3N coordinates and the coupled-perturbed equations solved with
/// the response products of dusk/response.hpp (preconditioned conjugate gradients, all right-hand sides at once).
/// docs/hessian-analytic.md has the formulas, the BITE functions and what is covered. The result is used like that of
/// hessian_fd (frequencies(), thermo()): `hessian` symmetrised, `asymmetry` the largest |H_ij - H_ji| / 2 before that (a
/// measure of the SCF and CPHF convergence), `gradient` = SCF::gradient(r, grid_response), evaluations = 1.
/// Covered: RHF, UHF and restricted / unrestricted Kohn-Sham (LDA, GGA, meta-GGA of tau such as
/// TPSS, r2SCAN, M06-L; global and range-separated hybrids)
/// and meta-GGAs of the laplacian (SCAN-L, r2SCAN-L, BR89) SEMI-NUMERICALLY, not analytically: bite has no fourth AO
/// derivatives, so their exchange-correlation second derivatives are five-point finite differences (step 1e-4 bohr) of
/// the analytic XC gradient and potential with one atom, its shells and its grid points moved (12 natom XC passes, each
/// on a grid built for the displaced geometry; the grid response is included, unlike the other functionals). Accuracy
/// against differences of SCF gradients <= 1e-5 hartree/bohr^2, 0.02 cm^-1 (def2-SVP, grids 3-5; docs/user-guide.md,
/// "Functionals of the laplacian", has the cost against hessian_fd_scf)
/// with exact four-index integrals (JKMethod::Direct, Stored, or Auto without an auxiliary basis) or with
/// density fitting (JKMethod::RI, or Auto with an auxiliary basis: J and K fitted, the exact second derivative of the
/// fitted energy with the auxiliary functions moving, as SCF::gradient; the short-range exchange of a range-separated hybrid
/// fitted in the erfc metric as in the SCF), with or without ECPs, in point charges (`point_charges`, held fixed: no derivatives
/// with respect to their positions). Density fitting uses
/// dense derivative tensors (6 nbf^2 naux doubles and, with exact exchange, 3N nocc^2 naux more) when they fit
/// memory_mb, else batches (below). Kohn-Sham: the grid points and weights move with the atoms
/// (HessianAnalyticOptions::grid_response), so the Hessian is that of differences of SCF::gradient: Br2, alanine, benzene and CH2 within
/// 0.01 cm^-1. With grid_response false it is pyscf's, off by up to 1000 cm^-1 for K to Kr (docs/hessian-analytic.md). The error follows the SCF's residual: water HF/def2-SVP against pyscf 3e-7 hartree/bohr^2 with the
/// default Convergence, 2e-9 with Convergence::tight() (finite differences need tight() and more for 4e-7).
/// Throws std::invalid_argument for everything SCF::gradient refuses (same conditions, messages start with
/// "hessian_analytic:"; ROHF among them), VV10 functionals, a perturbation other than point_charges (Perturbation::nuclear_hessian false: electric_field, one-electron, callback) or Options::solvent with a non-zero strength, a linearly dependent auxiliary basis (also in the short-range erfc metric), options out of range, and derivative Fock matrices (3N nbf^2
/// doubles per thread, at least one thread) beyond 3/4 of Options::memory_mb or density-fitted derivative integrals whose
/// smallest batches exceed 3/4 of what memory_mb leaves beside the SCF object's own memory; std::logic_error / std::runtime_error as SCF::gradient, and
/// std::runtime_error when the coupled-perturbed equations do not converge or the orbital Hessian is not positive
/// definite (an unstable reference).
/// Density fitting whose dense tensors do not fit runs the same sums in batches of auxiliary functions and occupied
/// pairs, equal to rounding (docs/hessian-analytic.md, "Density fitting in batches").
HessianResult hessian_analytic(SCF& scf, const Result& r, const HessianAnalyticOptions& ho = {});
/// SCF(m, load_basis(m, basis), o) with load_ecp(m, basis), run(), then hessian_analytic(scf, r, ho).
HessianResult hessian_analytic(const Molecule& m, const std::string& basis, const Options& o,
                               const HessianAnalyticOptions& ho = {});

/// Standard atomic weight of element Z (1 .. 118), amu: the isotope average of pyscf's data.elements.MASSES (IUPAC
/// conventional values). Throws std::invalid_argument outside 1 .. 118.
double atomic_mass(int Z);

struct Frequencies {
  std::vector<double> frequencies;     ///< cm^-1, ascending, nvib = 3N - n_external; imaginary ones negative
  std::vector<double> force_constants; ///< eigenvalues of the projected mass-weighted Hessian, hartree/(bohr^2 amu)
  /// 3N x nvib: column k is mode k as a Cartesian displacement (mass-weighted eigenvector / sqrt(mass)), normalised to 1
  Matrix modes;
  std::vector<double> reduced_masses;  ///< amu (pyscf's: 1 / |mass-weighted eigenvector / sqrt(mass)|^2)
  std::vector<double> masses;          ///< the masses used, amu
  int n_external = 6;                  ///< 6, 5 for a linear molecule, 3 for an atom
  bool linear = false;
  int imaginary = 0;                   ///< modes with a negative force constant
};

/// Harmonic analysis: the Hessian (3N x 3N, hartree/bohr^2, symmetrised here as well) mass-weighted, overall translations
/// and rotations (about the principal axes; two for a linear molecule, none for an atom) projected out, diagonalised.
/// A linear molecule (an atom): a principal moment of inertia (all three) below 1.8e-5 amu bohr^2, i.e. a rotational
/// constant above 1e8 GHz, pyscf's criterion. masses: amu, one per atom; empty = atomic_mass(Z). Valid at a stationary
/// point (elsewhere the projection removes the rotations' gradient terms only approximately). Throws
/// std::invalid_argument for a Hessian that is not 3N x 3N or not finite, or masses of the wrong count or <= 0.
Frequencies frequencies(const Molecule& m, const Matrix& hessian, const std::vector<double>& masses = {});

/// Molden file of the vibrations ([FREQ], [FR-COORD], [FR-NORM-COORD]), for viewers that show the motion. Throws std::runtime_error if it cannot be written.
void write_molden(const std::filesystem::path& file, const Molecule& m, const Frequencies& f);

/// Default tolerance of rotational_symmetry_number, bohr: the largest displacement of an atom from its symmetric image
/// that still counts as symmetric. Loose enough for geometries from dusk::optimize (default criteria: last step
/// <= 3.4e-3 bohr per atom; a symmetric start stays symmetric to ~1e-6 bohr) or xyz files with 4-5 decimals, tight
/// enough that a real distortion (bonds differing by 0.01 bohr) lowers the symmetry.
inline constexpr double kSymmetryTolerance = 1e-2;

/// Rotational symmetry number sigma: the number of proper rotations (the identity included) that map the molecule onto
/// itself, exchanging only atoms of the same element and mass; the order of the rotational subgroup of the point group,
/// as pyscf.hessian.thermo.rotational_symmetry_number (H2O 2, NH3 3, CH4 12, C6H6 12, SF6 24, C60 60, CO2 2, HCN 1).
/// An atom: 1; a linear molecule (every atom within `tolerance` of one line through the centre of mass): 2 with an
/// inversion centre, else 1. A symmetry operation counts when, after the best-fit rotation over all atoms (Horn's
/// quaternion fit to the permuted positions), every atom lies within `tolerance` (bohr) of its image. masses: amu, one
/// per atom (isotopes: HDO has 1); empty = atomic_mass(Z). Throws std::invalid_argument for no atoms, masses of the
/// wrong count or <= 0, or tolerance not finite and > 0.
int rotational_symmetry_number(const Molecule& m, double tolerance = kSymmetryTolerance,
                               const std::vector<double>& masses = {});

struct ThermoOptions {
  double temperature = 298.15;  ///< K, > 0
  double pressure = 101325.0;   ///< Pa, > 0
  /// rotational symmetry number; 0 = rotational_symmetry_number(m, symmetry_tolerance, f.masses) (the default, as pyscf)
  int symmetry_number = 0;
  double symmetry_tolerance = kSymmetryTolerance;  ///< bohr, see rotational_symmetry_number
  /// Quasi-RRHO vibrational entropy (Grimme, Chem. Eur. J. 18, 9955 (2012); pyscf thermo(qrrho=True)): per real mode
  /// S = w S_HO + (1 - w) S_FR, w = 1 / (1 + (qrrho_freq0 / nu)^4), S_FR = R (1/2 + ln sqrt(8 pi^3 mu' k T / h^2)) the
  /// free rotor of moment mu' = mu B_av / (mu + B_av), mu = h / (8 pi^2 nu).
  bool qrrho_entropy = false;
  /// Quasi-RRHO vibrational energy (Li, Gomes, Head-Gordon, J. Phys. Chem. C 119, 1840 (2015); pyscf
  /// thermo(qrrho_enthalpy=True)): per real mode E = w E_HO + (1 - w) RT/2, E_HO with its zero-point energy.
  bool qrrho_enthalpy = false;
  double qrrho_freq0 = 100.0;   ///< cm^-1, > 0: the frequency where w = 1/2
  /// kg m^2, B_av of the free rotor (Grimme's 1e-44); 0 = one third of the trace of the molecule's inertia tensor
  /// (pyscf qrrho_bav='molecule', as xtb)
  double qrrho_bav = 1e-44;
};

struct Thermo {
  double temperature = 0, pressure = 0;  ///< K, Pa
  int symmetry_number = 1;            ///< the one used (given or detected)
  bool symmetry_detected = false;     ///< symmetry_number came from rotational_symmetry_number
  bool qrrho_entropy = false, qrrho_enthalpy = false;  ///< as ThermoOptions
  double qrrho_freq0 = 0, qrrho_bav = 0;  ///< used (cm^-1, kg m^2; bav as resolved), 0 without quasi-RRHO
  /// GHz, in the order of ascending principal moments (A >= B >= C); 0 in place of a vanishing moment (linear: 0, B, B)
  std::array<double, 3> rotational_constants{};
  double energy = 0;                  ///< the electronic energy E0, hartree
  double zpe = 0;                     ///< harmonic zero-point energy, hartree (in e_vib; damped there by qrrho_enthalpy)
  double e_trans = 0, e_rot = 0, e_vib = 0;  ///< thermal energies, hartree
  double s_elec = 0, s_trans = 0, s_rot = 0, s_vib = 0;  ///< entropies, hartree/K
  double cv = 0;                      ///< heat capacity at constant volume (harmonic), hartree/K
  double u = 0;                       ///< E0 + e_trans + e_rot + e_vib
  double h = 0;                       ///< u + k_B T
  double s = 0;                       ///< total entropy, hartree/K
  double g = 0;                       ///< h - T s
};

/// Rigid rotor - harmonic oscillator, ideal gas at o.temperature and o.pressure, as pyscf.hessian.thermo.thermo:
/// translations (Sackur-Tetrode), rotations (classical rotor with the rotational symmetry number, detected unless
/// given), vibrations (the real frequencies of f; imaginary ones are left out; quasi-RRHO if asked), electronic entropy
/// R ln(2S + 1) of m.multiplicity. CODATA 2018 constants. Throws std::invalid_argument for T, p, sigma (< 0),
/// symmetry_tolerance, qrrho_freq0 or qrrho_bav (< 0) out of range or f of another molecule.
Thermo thermo(const Molecule& m, const Frequencies& f, double energy, const ThermoOptions& o);
/// thermo(m, f, energy, o) with o.temperature = T, o.pressure = p, o.symmetry_number = symmetry_number (0: detected,
/// the default; until 2026-12-19 the default was 1), plain RRHO.
Thermo thermo(const Molecule& m, const Frequencies& f, double energy, double T = 298.15, double p = 101325.0,
              int symmetry_number = 0);

}  // namespace dusk
