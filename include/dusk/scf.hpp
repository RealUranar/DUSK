// dusk - molecular Hartree-Fock / Kohn-Sham SCF on bite integrals.
//
//   dusk::Molecule mol = dusk::read_xyz("water.xyz");
//   auto basis = dusk::load_basis(mol, "def2-svp");
//   dusk::SCF scf(mol, basis);                 // RHF by default; Options{.method = "r2scan"} for DFT
//   dusk::Result r = scf.run();
//
// Conventions: atomic units; basis functions in bite order (spherical, m = -l..l, Unit normalisation);
// matrices row-major. Spin: index 0 = alpha, 1 = beta; a restricted wavefunction stores index 0 only and
// D[0] is the ALPHA density (half the total). Use Wavefunction::total_density().
#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

#include <bite/basis.hpp>
#include <bite/basis_io.hpp>

#include "dusk/matrix.hpp"
#include "dusk/options.hpp"
#include "dusk/perturbation.hpp"

namespace dusk {

class FockModel;  // internal (src/scf/fock.hpp)

struct Molecule {
  std::vector<bite::Atom> atoms;  ///< positions in bohr
  int charge = 0;
  int multiplicity = 1;             ///< 2S+1
  /// Core electrons replaced by an ECP, per atom (empty = none; set by SCF::set_ecp). Atom::Z stays the true
  /// atomic number; nelectrons(), nuclear_repulsion() and the nuclear attraction use z_eff().
  std::vector<int> ncore;

  double z_eff(std::size_t i) const { return atoms[i].Z - (i < ncore.size() ? ncore[i] : 0); }
  int nelectrons() const;           ///< sum of z_eff - charge
  double nuclear_repulsion() const; ///< between the z_eff point charges
};

/// XYZ file (angstrom). Throws std::runtime_error with the line number on malformed input.
Molecule read_xyz(const std::filesystem::path& file, int charge = 0, int multiplicity = 1);

/// Directory searched by load_basis for "<name>.gbs" (case-insensitive name). Default: the DUSK_BASIS_DIR
/// environment variable, else the data/basis directory the library was built from.
void set_basis_directory(std::filesystem::path dir);
/// Spherical basis from a bundled or user Gaussian94 file. `name_or_file` is a basis name or a path.
bite::Basis load_basis(const Molecule& mol, const std::string& name_or_file);

struct Wavefunction {
  std::size_t nbf = 0, nmo = 0;  ///< nmo < nbf if linear dependencies were projected out
  int nalpha = 0, nbeta = 0;
  bool unrestricted = false;
  /// Reference::RestrictedOpen (EXPERIMENTAL, see options.hpp): held as unrestricted with C[0] == C[1]
  bool restricted_open = false;
  std::array<Matrix, 2> C;                  ///< nbf x nmo, MOs in columns
  std::array<std::vector<double>, 2> eps;   ///< orbital energies, ascending
  std::array<Matrix, 2> D;                  ///< nbf x nbf spin densities
  std::array<Matrix, 2> F;                  ///< converged Fock matrices (AO basis)

  Matrix total_density() const;
};

/// The five convergence quantities as the last iteration measured them (Convergence says which measure).
struct Criteria {
  double energy = 0, commutator = 0, gradient = 0, density_rms = 0, density_max = 0;
};

struct Result {
  bool converged = false;
  int iterations = 0;
  double energy = 0.0;  ///< total energy including nuclear repulsion and all perturbation terms
  /// "nuclear", "one_electron", "coulomb", "exchange", "xc", "perturbation" (sum over strength * E_p): they add up to `energy`
  std::map<std::string, double> components;
  /// Lowest eigenvalue of the orbital Hessian at the solution (negative: a saddle point). NaN unless the run converged
  /// and either the second-order solver was used (SecondOrder::On, or Auto after it took over) or
  /// Options::stability_check is on.
  double lowest_hessian_eigenvalue = std::numeric_limits<double>::quiet_NaN();
  /// J/K builds of this run(): of densities (one per iteration, plus the guess's) and of trial density changes
  /// (second-order micro-iterations, the first-step line search, the Hessian eigenvalue above)
  int fock_builds = 0, response_builds = 0;
  /// Of response_builds, those made with the density-fitting builders of Options::hessian_df (the others, and every
  /// Fock build, are exact when the main builder is). Exact J/K builds: fock_builds + response_builds - response_builds_df.
  int response_builds_df = 0;
  /// Smallest overlap eigenvalue that Options::linear_dependence keeps. Below 1e-4 the density-change criteria are
  /// judged on the orthonormal-basis density X^T S D S X instead of the AO density, whose change amplifies rounding
  /// noise by 1/eigenvalue and never met them (#18). Below 1e-6 near_linear_dependence is set and a warning is printed
  /// at verbosity >= 1. Energy and commutator carry rounding noise of order 1e-15 |E| / eigenvalue under full Fock
  /// builds (two centres 0.05 A apart, eigenvalue 1.5e-7: DUSK's own scatter about 5e-8 Eh and 3e-7), so
  /// Convergence::tight() with the second-order solver can stay out of reach there. That scatter is not the accuracy:
  /// pyscf differs by 1.1e-6 Eh there, 4.6e-7 at eigenvalue 1.4e-6, 4e-12 at 1.5e-5 (docs/crosscheck.md); a larger
  /// Options::linear_dependence lowers both.
  double smallest_overlap_eigenvalue = 0.0;
  bool near_linear_dependence = false;
  Criteria criteria;             ///< of the last iteration (the confirmation iteration with Options::confirm_convergence)
  /// The run converged with |dE| >= Convergence::energy: that threshold is below the resolution of the total energy
  /// (1000 x machine epsilon x |E|, 7.1e-11 Eh for |E| = 321.6 Eh), where |dE| scatters from rounding alone once the
  /// density is converged (#38). Then the energy criterion counts as met when |dE| is at most that resolution and the
  /// other four criteria are met (they are never relaxed); printed at verbosity >= 1. false for every other run.
  bool energy_resolution_limited = false;
  /// The run converged at the noise floor of its energy and Fock matrix (a model term evaluated on a grid, NoSpherA2's
  /// XCW criterion): under second order, with the energy criterion met, the steps predicted to gain less than the noise
  /// of a Fock build (1e-10 |E|, at least 1e-8 Eh) and the worst of the other four criteria within 10 times its threshold
  /// for 4 iterations, neither halved nor doubled, and E rising by 10 times the predicted change at least twice in them; the
  /// confirmation iteration accepts the same factor 10. `criteria` holds where it stopped.
  bool noise_floor_limited = false;
  /// <S^2> of the determinant: sz (sz + 1) for a restricted one, plus the spin contamination for an unrestricted one
  double s_squared = 0.0;
  int stability_follows = 0;     ///< saddle points followed downhill (Options::stability_check)
  int rescues = 0;               ///< rescues of a lost run (Options::rescues)
  /// Options set away from their defaults that this run did not use because the second-order solver (or SOSCF) took
  /// every step: level_shift, damping, diis_size, adiis, adiis_threshold, level_shift_off, damping_off, damping_eases,
  /// rescues. Also printed as a warning at verbosity >= 1. Empty when a DIIS iteration ran or no step was taken.
  std::vector<std::string> ignored_options;
  /// |H v - FD| / |FD| of the Hessian check (Options::check_hessian); NaN when no second-order step was taken
  double hessian_check = std::numeric_limits<double>::quiet_NaN();
  /// Run stamp: which run() made this Result. Different for every run() of every SCF object in the process (a counter,
  /// not a hash of the inputs); 0 for a Result that run() did not return. SCF::gradient accepts only the Result whose
  /// stamp is that of the same object's last run(), so the Result of another object (another geometry, basis or
  /// method) or of an earlier run() is refused instead of being differentiated with the wrong integrals.
  std::uint64_t run_stamp = 0;
  Wavefunction wfn;
};

/// What SCF::set_iteration_callback receives after each Fock build of run().
struct IterationInfo {
  int iteration;
  double energy, energy_change;  ///< total energy and its change from the previous iteration
  double commutator;             ///< max |FDS - SDF| in the orthogonal basis (AO basis with Convergence::commutator_ao)
  bool second_order;             ///< the iteration is a step of the second-order solver
  std::vector<double> perturbation_energies;  ///< E_p of each perturbation, without the strength, in add order
  double gradient = 0;           ///< orbital gradient, as Convergence measures it
  bool soscf = false;            ///< the iteration is a quasi-Newton (SOSCF) step
  bool confirmation = false;     ///< the confirmation iteration (Options::confirm_convergence)
};

/// Host-supplied Coulomb/exchange build, see SCF::set_jk_builder. Called as jk(D, nd, J, K):
///  - D: nd densities, each nbf x nbf row-major (Matrix::a[i * cols + j]), always SYMMETRIC (DUSK's own response
///    densities C_o kappa C_v^T + transpose are symmetric too, so no non-symmetric density ever arrives). They are
///    SPIN densities exactly as DUSK holds them: nd = 1 (Reference::Restricted): D[0] is the ALPHA density, half the
///    total; nd = 2 (Unrestricted, ROHF): D[0] alpha, D[1] beta. Never more than 2 per call.
///  - For each s < nd the host computes, with no factor 1/2, no sign change and no hybrid fraction (DUSK scales and
///    combines them itself, including the factor 2 of the restricted case):
///        J[s](m,n) = sum_{l,k} (m n|l k) D[s](l,k)       K[s](m,n) = sum_{l,k} (m l|n k) D[s](l,k)
///    with (m n|l k) the plain 1/r repulsion integral over DUSK's basis functions (bite order, spherical).
///  - J and K are arrays of nd matrices. K == nullptr: exchange is not needed (pure DFT), do not compute it. The
///    output matrices are preallocated nbf x nbf and zero; the host overwrites them (J and K of a symmetric D are
///    symmetric) and must not resize them.
///  - D is the density DUSK needs built, which is not always the current density: with Options::incremental_fock
///    (default) the SCF Fock builds pass the DIFFERENCE to the previous build's density (entries may be negative or
///    tiny, the matrix may even be zero) and DUSK accumulates; the second-order solver's products pass the symmetric
///    trial density change. The builder must therefore be linear in D (any exact J/K is). Screening that depends on
///    D is the host's business. Options::incremental_fock = false gives full densities in the SCF Fock builds
///    (response products are density changes regardless).
///  - Called synchronously from the thread that called SCF::run(), outside any OpenMP parallel region, one call at a
///    time; the host may use its own threads or a GPU. D, J and K are valid during the call only. An exception
///    propagates out of run().
using JKCallback = std::function<void(const Matrix* D, int nd, Matrix* J, Matrix* K)>;

class SCF {
 public:
  SCF(Molecule mol, bite::Basis basis, Options options = {});
  ~SCF();
  SCF(SCF&&) noexcept;
  SCF& operator=(SCF&&) noexcept;

  Options& options();
  const Options& options() const;
  /// Auxiliary basis for density fitting (JKMethod::RI or Auto).
  void set_aux_basis(bite::Basis aux);
  /// Auxiliary basis of Options::hessian_df (any fitting basis, usually the same set as set_aux_basis would take).
  void set_hessian_aux_basis(bite::Basis aux);
  /// Effective core potentials (see dusk/ecp.hpp, load_ecp): adds the ECP matrix to the core Hamiltonian and reduces
  /// charges and electron count by the cores (Molecule::ncore). Call before run(); electric_field and point_charges read the effective
  /// charges at every evaluation, so they may be created before or after; an empty list changes nothing.
  void set_ecp(std::vector<bite::EcpCenter> centers);
  const std::vector<bite::EcpCenter>& ecp() const;
  /// Start the next run() from these orbitals (same basis) instead of Options::guess.
  void set_guess(const Wavefunction& wfn);
  /// Basis of the Guess::SmallBasis calculation, instead of loading Options::guess_basis by name.
  void set_guess_basis(bite::Basis guess_basis);
  /// Use `jk` for every Coulomb/exchange build of the SCF instead of DUSK's own builders: the Fock matrices of all
  /// iterations and the second-order solver's and stability check's Hessian-vector products. The contract is at
  /// JKCallback. An empty function restores DUSK's builders. Takes effect at the next run().
  /// DEVIATION FROM ISSUE #5: the callback takes arrays (`Matrix* J`, `Matrix* K`, nd matrices each) instead of single
  /// matrices, since an unrestricted build needs two J and two K. All densities DUSK passes are symmetric, so no
  /// non-symmetric exchange is needed.
  /// While it is set, Options::jk, eri_file and the auxiliary basis are not used for J/K. Refused with
  /// std::invalid_argument at run(): Options::jk == RI (DUSK's own density fitting) and functionals with
  /// range-separated exact exchange (wB97X, ...), which need a long-range K the callback cannot give. Hybrids such
  /// as B3LYP work: K is requested and DUSK applies the exchange fraction. Not routed through it: the SAD and
  /// SmallBasis initial-guess densities (atomic / small-basis DUSK calculations) and the correlated methods (MP2, CC).
  void set_jk_builder(JKCallback jk);
  /// Called after every Fock build of run(), before the convergence test; an empty function removes it.
  void set_iteration_callback(std::function<void(const IterationInfo&)> f);

  /// Returns the index of the perturbation. May be called between runs.
  std::size_t add_perturbation(std::shared_ptr<Perturbation> p, double strength = 1.0);
  void set_strength(std::size_t index, double strength);
  double strength(std::size_t index) const;
  std::size_t perturbation_count() const;  ///< perturbations added so far

  /// Runs to convergence or Options::max_iterations. A later run() restarts from the previous orbitals and reuses the
  /// J/K builder, the DFT grid and the one-electron matrices unless set_aux_basis, set_ecp or an option they depend on
  /// (method, reference, jk, integral_threshold, memory_mb, eri_file, ri_single_precision, grid_level, grid_radial_points, nl_grid_level, threads,
  /// scratch_dir, spill) changed in between.
  Result run();

  /// Analytic nuclear gradient dE/dR of the energy of `r` (the Result of this object's last run()): natom x 3,
  /// hartree/bohr, rows in atom order; the force is its negative. First derivatives only.
  /// Covered: RHF, UHF and Kohn-Sham (LDA, GGA, meta-GGA, global and range-separated hybrids), with or without ECPs,
  /// with exact four-index integrals (JKMethod::Direct or Stored) or density fitting (JKMethod::RI: RI-J, and RI-K for
  /// full-range and short-range exchange), and with the perturbations that have a gradient (electric_field, point_charges:
  /// their effective-charge nuclear terms included). A density-fitted gradient is the exact derivative of the density-fitted
  /// energy, the response of the auxiliary basis included. Everything else throws instead of returning an
  /// approximate gradient: std::invalid_argument for ROHF, a perturbation without a gradient at a non-zero strength, a basis with
  /// projected-out linear dependencies (nmo < nbf), a linearly dependent auxiliary basis (dropped directions of the
  /// fitting metric), density-fitted exchange whose fitted tensor did not fit Options::memory_mb, and a Result whose
  /// Result::run_stamp is not that of this object's last run() (a Result of another SCF object, of an earlier run(),
  /// or one run() did not return); std::logic_error when run() has not been called, an option that rebuilds the
  /// integrals or the grid changed since, or a perturbation was added or its strength changed since;
  /// std::runtime_error for a Result that did not converge.
  /// The gradient is exact for the converged energy only: its error is of the order of the orbital gradient left by
  /// the SCF, so converge with Convergence::tight() (water/def2-SVP RHF: 1e-8 Eh/bohr against finite differences).
  /// grid_response (DFT only): true differentiates the quadrature as well - Becke weights and the points moving with
  /// their atoms - so the result is the derivative of the energy DUSK computes on any grid and sums to zero over the
  /// atoms (without external fields or charges); false holds weights and points fixed (pyscf's default), which leaves a grid-dependent error and a non-zero
  /// sum of forces.
  Matrix gradient(const Result& r, bool grid_response = true);

  /// strength * dE_p/dC of perturbation `term` with respect to its own source coordinates at the converged density of
  /// `r` (point_charges: ncharge x 3, hartree/bohr, the force on charge k is minus row k; empty for a term without
  /// sources). Exact for a converged energy (Hellmann-Feynman: the basis does not move with the sources). Same run-stamp,
  /// strength and convergence checks as gradient() (set_ecp after run() invalidates the Result); std::out_of_range for a
  /// bad index.
  Matrix source_gradient(const Result& r, std::size_t term);

  const Molecule& molecule() const;
  const bite::Basis& basis() const;
  const Matrix& overlap() const;            ///< S
  const Matrix& core_hamiltonian() const;   ///< T + V_nuc (without perturbations)

 private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
  /// Internal (dusk/response.hpp): the Fock model of the last run(), after the checks of SCF::gradient that concern it
  friend FockModel& response_model(SCF& scf, const Result& r);
};

struct ScanPoint {
  double strength;
  Result result;
};
/// Continuation in the strength of one perturbation: runs at start, start+step, ... while keep_going(point)
/// returns true. Each point starts from the previous orbitals (linearly extrapolated in the strength once two
/// points exist). If a point does not converge, the step is halved (at most max_halvings times) and retried
/// from the last converged point; the scan stops if that fails too. Only converged points are returned.
std::vector<ScanPoint> scan(SCF& scf, std::size_t perturbation, double start, double step,
                            const std::function<bool(const ScanPoint&)>& keep_going, int max_halvings = 4);

}  // namespace dusk
