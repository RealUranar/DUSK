// dusk - user options. Every field has a working default; a default-constructed Options runs RHF.
#pragma once

#include <cctype>
#include <stdexcept>
#include <string>

namespace dusk {

/// RestrictedOpen: ROHF / ROKS. WARNING - HIGHLY EXPERIMENTAL, DO NOT USE YET: not validated, not for production work;
/// read the warning at the top of src/scf/rohf.hpp before touching it (only Johannes Bartusel removes that warning).
enum class Reference { Restricted, Unrestricted, RestrictedOpen };
enum class JKMethod {
  Direct,  ///< integral-direct four-centre J/K (bite::build_jk)
  Stored,  ///< four-centre integrals held in memory; over memory_mb on disk (spill), else integral-direct
  RI,      ///< density fitting; needs an auxiliary basis (SCF::set_aux_basis)
  Auto,    ///< RI if an auxiliary basis was given, else Stored (in memory if it fits memory_mb, else as for Stored)
  /// Semi-numerical exchange (chain of spheres, sgX; docs/cosx.md): K on the grid of cosx_grid_level; J by RI-J with an
  /// auxiliary basis, else four-index as Auto without one. A functional without exact exchange runs as with
  /// Auto. Gradient (and optimize) with cosx_overlap_fit = false only (SCF::gradient throws with the fit); no Hessian.
  COSX
};
enum class Guess { Core, SAD, SmallBasis, Read };
/// Angular pruning of the DFT grid (Options::grid_pruning; docs/user-guide.md "Grid").
enum class GridPruning {
  On,   ///< grid levels 1-4: smaller Lebedev rules near the nucleus and far out (the default; level 5 is never pruned)
  Off,  ///< every radial shell of an atom has the level's largest Lebedev rule
  Core,  ///< as On, with the rule of the third region (not 50 / 110 points) in the two regions nearest the nucleus
  Light  ///< levels 1-3, XC and COSX: about half the points for about the same error (of COSX: less)
};
/// What a builder does with data that does not fit Options::memory_mb but could be kept on disk (in scratch_dir).
enum class Spill {
  Auto,    ///< write it once and read it back while reading is measured cheaper than recomputing (docs/conventions.md)
  Never,   ///< recompute it every time
  Always   ///< keep it on disk whenever there is room, however slow the disk
};
enum class SecondOrder {
  Off,
  Auto,  ///< switch to the trust-region augmented-Hessian solver when DIIS stalls or oscillates
  On     ///< second-order from the first iteration
};
/// One-electron Hamiltonian (docs/x2c.md).
enum class Relativity {
  None,  ///< non-relativistic T + V
  X2C    ///< spin-free exact two-component, one-electron variant (sfX2C-1e, as pyscf's sfx2c1e()); all-electron only
};

/// Polarisable continuum models of Options::solvent (docs/pcm.md); the names and formulas of pyscf's solvent.PCM.
enum class SolventModel {
  CPCM,    ///< conductor-like PCM: f(eps) = (eps - 1) / eps
  IEFPCM,  ///< integral-equation formalism PCM: f(eps) = (eps - 1) / (eps + 1), with the D matrix of the surface
  COSMO    ///< as CPCM with f(eps) = (eps - 1) / (eps + 1/2)
};

/// Implicit solvent (docs/pcm.md): a polarisable continuum around atom-centred spheres, discretised by Lebedev points
/// with switching functions (SWIG, Lange and Herbert 2010) as in pyscf. Off unless `name` or `eps` is set: the default
/// leaves every result unchanged. The reaction-field energy is Result::components["solvent"] and is part of the SCF
/// energy (its Fock matrix too); SCF::gradient differentiates it. C API: the solvent_* fields of dusk_options.
struct Solvent {
  /// A solvent of dusk::solvent_names() (dusk/solvent.hpp; case, spaces, '-' and ',' ignored: "water", "acetonitrile",
  /// "dmso", ...): sets the dielectric constant. Empty: none, unless eps is given.
  std::string name;
  double eps = 0.0;    ///< static dielectric constant (> 1, may be infinite); 0 = from `name`; with a name it overrides the table
  SolventModel model = SolventModel::CPCM;
  int lebedev_points = 302;   ///< points per atomic sphere: 50, 110, 194, 302, 434 or 1454 (pyscf lebedev_order 11 17 23 29 35 65)
  double radii_scale = 1.2;   ///< factor on the Bondi radii (H 1.1 A; elements without a Bondi radius 2.0 A)
  double probe_radius = 0.0;  ///< angstrom, added to every scaled radius
  bool active() const { return !name.empty() || eps != 0.0; }
};

/// All five must hold for convergence (the criteria of NoSpherA2's SCF_solver).
struct Convergence {
  /// |E_n - E_n-1|, hartree. A value below the resolution of the energy (1000 x machine epsilon x |E|) is met at that
  /// resolution once the other four hold: Result::energy_resolution_limited
  double energy = 1e-7;
  double commutator = 1e-6;   ///< max |FDS - SDF| in the orthogonal basis (DIIS error)
  double gradient = 7e-5;     ///< max occupied-virtual Fock element
  double density_rms = 1e-6;  ///< RMS change of the density matrix (AO; orthonormal basis when the smallest kept overlap eigenvalue is below 1e-4)
  double density_max = 1e-5;  ///< largest change of a density-matrix element
  /// NoSpherA2's measures instead of the two above: `gradient_norm` takes the norm of the occupied-virtual Fock block,
  /// 2 |C_v^T F C_o| restricted, sqrt(|alpha block|^2 + |beta block|^2) unrestricted; `commutator_ao` takes
  /// max |FDS - SDF| in the AO basis. The commutator measure also drives every gate that compares the commutator
  /// (adiis_threshold, soscf_start, level_shift_off, damping_off, full_rebuild_drop, the second-order hand-over).
  bool gradient_norm = false;
  bool commutator_ao = false;
  static Convergence sloppy() { return {1e-5, 1e-4, 7e-4, 1e-5, 1e-4}; }
  static Convergence tight() { return {1e-9, 1e-7, 7e-6, 1e-8, 1e-7}; }
  /// The `normal` preset of NoSpherA2's XCW settings file, with NoSpherA2's measures
  static Convergence nosphera2() { return {1e-6, 1e-5, 7e-5, 1e-6, 1e-5, true, true}; }
};

struct Options {
  /// "hf", or a density functional: a libxc name ("gga_x_pbe,gga_c_pbe", "hyb_gga_xc_b3lyp") or one of the
  /// aliases the library knows (pbe, blyp, b3lyp, pbe0, tpss, scan, r2scan, wb97x, wb97x-v, wb97m-v, b97m-v, vv10, ...).
  std::string method = "hf";
  Reference reference = Reference::Restricted;
  JKMethod jk = JKMethod::Auto;
  Guess guess = Guess::SAD;
  std::string guess_basis = "sto-3g";  ///< for Guess::SmallBasis

  Convergence convergence;
  int max_iterations = 100;

  int diis_size = 8;               ///< stored Fock/error pairs
  bool adiis = true;               ///< ADIIS while the commutator is above adiis_threshold, CDIIS below
  double adiis_threshold = 1e-1;
  double damping = 0.0;            ///< density damping in [0,1), eased as in NoSpherA2 (damping_eases); 0 = DUSK's damping only on energy rises
  double level_shift = 0.0;        ///< hartree, added to the virtual orbitals
  /// Under SecondOrder::On (and a warm start under Auto) the second-order solver takes the steps: level_shift, damping,
  /// level_shift_off, damping_off, damping_eases, rescues, diis_size, adiis and adiis_threshold act only in iterations that
  /// run DIIS (Auto: the first phase; On: only after a fall-back). If none did, the ones set away from their defaults
  /// are listed in Result::ignored_options and printed at the end of the run (verbosity >= 1); the numbers are not changed.
  /// Auto without perturbation terms (add_perturbation; a solvent is none) and ROHF: a cold DIIS run that stalls, that is lost, or
  /// whose commutator is below 3e-2 (unrestricted: soscf_start) goes on with quasi-Newton steps from a model Hessian,
  /// one Fock build each and marked as SOSCF in IterationInfo; the second-order solver only if those give up.
  SecondOrder second_order = SecondOrder::Auto;
  /// With SecondOrder::Auto, a run that starts from orbitals (a previous run of the same SCF object, SCF::set_guess)
  /// goes straight to the quasi-Newton steps of second_order, with perturbations to the second-order solver, as NoSpherA2 does (back to DIIS if it does not halve the commutator
  /// in 10 iterations); false: DIIS first, as from a guess. On by default: J/K builds of a scan after its first
  /// point, second order / DIIS: water/def2-SVP density-dependent scan of test_interface.cpp 53 / 61, XCW P1 scan
  /// (NoSpherA2, sto-3g) 115 / 149; a single restart after an electric-field step costs 1-2 more (HF 12 / 11,
  /// PBE 11 / 9).
  bool warm_start_second_order = true;
  /// Result::lowest_hessian_eigenvalue (the saddle-point check after a second-order run, a few response builds)
  /// also for a run that started from orbitals; false: skipped there, such a run follows a converged neighbour.
  bool warm_start_eigenvalue_check = false;
  /// Conjugate-gradient steps that refine the second-order solver's preconditioner on the Hessian without its J/K
  /// part (the orbital part, the responses of the perturbation terms, the J/K correction learnt so far); each step
  /// costs one Perturbation::response of every term, no J/K build. 0: the diagonal alone. Pays off where a term's
  /// response is cheap next to a J/K build; where it is not, fewer steps are faster: NoSpherA2's XCW P1 tests (sto-3g,
  /// the response costs 2-3 J/K builds) take the same 80 J/K builds with 2 steps as with 10 and 34-42 % less time
  /// (docs/CHANGES.md). Changes the path, not the minimum. Without perturbation terms any value above 0 means the model
  /// Hessian of the quasi-Newton steps instead.
  int trah_refine_steps = 10;

  // Solver features of NoSpherA2's SCF_solver; docs/conventions.md lists the values that reproduce NoSpherA2. On by
  // default: second_order = Auto, warm_start_second_order and its dynamic damping (damping_eases); the SOSCF rung of
  // its ladder Roothaan < DIIS < SOSCF < TRAH is opt-in (soscf). Taken over without an option: hand-overs start from natural orbitals, stalled
  // TRAH -> DIIS hand-offs end the run, the trust radius carries into the next run.
  /// After the run converged: the lowest eigenvalue of the orbital Hessian (Davidson, at most 40 response builds) into
  /// Result::lowest_hessian_eigenvalue, also after a DIIS-only run. A saddle point (eigenvalue < -1e-4) is followed:
  /// the orbitals rotate along its eigenvector by 0.1, 0.2, 0.4, 0.8 (the other sign if the first step rises) while the
  /// energy falls, and the run goes on from the lowest point, at most twice per run. Within the parametrisation of the
  /// run (RHF stays RHF); from a closed-shell UHF start it is what breaks the spin symmetry.
  bool stability_check = false;
  /// After the criteria hold: one more iteration with a full Fock build at the converged density and F C = S C eps
  /// without shift or damping; every criterion is judged again, the orbitals returned are canonical. Not confirmed:
  /// the run goes on from those orbitals as from a warm start.
  bool confirm_convergence = false;
  /// The SOSCF rung of NoSpherA2's ladder (opt-in: it cost 17 to 31 % SCF time on PBE and B3LYP, alanine and sucrose,
  /// docs/performance-cluster.md): quasi-Newton (L-BFGS) steps on the orbital rotations once the
  /// commutator of a cold start is below soscf_start, one Fock build per step. A step that raises the energy is halved
  /// once; a second rise, or a gradient not halved in 8 steps, hands the orbitals to the second-order solver (DIIS under
  /// SecondOrder::Off). At most three entries per run. false: DIIS until stuck or lost, then second order.
  bool soscf = false;
  double soscf_start = 3.3e-3;
  /// SecondOrder::Auto also hands over to the second-order solver once the commutator is below this (NoSpherA2 without
  /// SOSCF: its soscf_start, 3.3e-3); 0: only when DIIS is stuck or lost, or SOSCF gives up.
  double second_order_start = 0.0;
  /// A cold start whose energy rises more than 1 Eh above its lowest is restarted from the orbitals of that lowest
  /// point, at most this many times: DIIS cleared, level shift max(level_shift, 0.25) * 2^k and damping
  /// 1 - (1 - damping) / 2^k for rescue k, held until the commutator is below level_shift_off / 10^k and
  /// damping_off / 10^k (1e-2 and 1e-3 where those are 0). After the last rescue, second order takes over (Auto).
  int rescues = 0;
  /// The commutator below which level_shift, and a fixed `damping`, are switched off for the rest of the run; 0 keeps them on.
  double level_shift_off = 0.0;
  double damping_off = 0.0;
  /// NoSpherA2's dynamic damping of a set `damping` (also a rescue's): times 0.75 each time |dE| has fallen tenfold since
  /// the last easing (the second iteration sets the first reference), off once |dE| < 10 x convergence.energy or the
  /// commutator is below damping_off. false: held at its value until damping_off.
  bool damping_eases = true;
  /// The alpha HOMO and LUMO of the guess of a UHF run with nalpha = nbeta rotated by this angle (degrees, ORCA's
  /// GuessMix), so the run can leave the spin-symmetric solution; 0 = off. Not applied to a run started from orbitals.
  double broken_symmetry = 0.0;
  /// Finite-difference check of the Hessian-vector product at the first second-order step of a run, into
  /// Result::hessian_check (three more Fock builds). Under SecondOrder::Auto the hand-over then happens as soon as the
  /// commutator is below 1e-2, so a cold start has a step to check.
  bool check_hessian = false;
  /// NoSpherA2's hessian_df_basis: exact Fock builds and energies, density fitting (RI-J, RI-K, also the short-range
  /// K of a range-separated hybrid; the auxiliary basis of SCF::set_hessian_aux_basis, required: run() throws without
  /// it) only in the J/K part of the Hessian-vector products of the second-order solver, its preconditioner and the
  /// stability analysis (whose eigenvalue is then that of the fitted Hessian; with check_hessian the check reports
  /// the fitting error). The converged solution is set by the exact gradient, only the path changes. Redundant, and
  /// ignored, when the Fock builds are RI already (jk = RI, or Auto with SCF::set_aux_basis). No effect without
  /// second-order steps or stability_check (SecondOrder::Off). The first-step line search stays exact.
  /// Dropped (one line at verbosity 1, exact products) when the fitting tensor does not fit what the Fock builders leave
  /// of the J/K share of memory_mb: recomputed in batches it costs more than the exact products.
  /// Part of what makes the J/K builders (and so the model) rebuild.
  bool hessian_df = false;
  /// Screening threshold of the same products (all but the first-step line search) where they are exact and
  /// integral-direct; used when larger than integral_threshold, 0 = integral_threshold. The converged solution is set by
  /// the gradient, which keeps integral_threshold; far too loose a value (1e-5 in water) costs products. No effect
  /// with integrals in memory or on disk, or with RI, COSX or a host builder. Part of what makes the model rebuild.
  double hessian_threshold = 0.0;

  bool incremental_fock = true;    ///< build J/K and Vxc from the change since the last full build
  int full_rebuild_every = 8;      ///< iterations between full Fock rebuilds
  /// Also rebuild in full once the commutator has fallen by this factor since the last full build (NoSpherA2, occ: 10),
  /// so the screening error of the difference builds cannot accumulate; 0 = off.
  double full_rebuild_drop = 0.0;
  double integral_threshold = 1e-12;   ///< Schwarz/density screening threshold handed to bite
  double linear_dependence = 1e-7;     ///< overlap eigenvalues below this are projected out (canonical orthogonalisation)

  /// Relativity::X2C replaces T + V by the sfX2C-1e Hamiltonian (two-electron terms stay non-relativistic; point
  /// nuclei; no picture-change correction of properties). Refused with ECPs and by SCF::gradient. C API:
  /// dusk_options.relativity and light_speed.
  Relativity relativity = Relativity::None;
  /// Speed of light (atomic units) of Relativity::X2C, pyscf's value (CODATA 2014). Finite and > 0; rounding in the
  /// X2C decoupling grows as c^2 (docs/x2c.md), so very large values do not reproduce the non-relativistic limit.
  double light_speed = 137.03599967994;

  int grid_level = 3;              ///< DFT grid, 1 (coarse) .. 5 (reference)
  /// DFT grid: radial points per atom instead of the level's count (60 / 75 / 90 at level 3, 150 / 150 / 200 at level 5);
  /// the angular rules stay those of grid_level. 0 = from the level. SCAN needs more than level 5 gives: 300 to 400
  /// (water: 2.5e-7 and 5e-8 Eh from the converged value, level 5 2.3e-5; docs/crosscheck.md).
  int grid_radial_points = 0;
  /// Angular pruning of the DFT grid at levels 1-4 (level 5 is never pruned). On (default, the grid of before): the
  /// Lebedev rules of the two regions nearest the nucleus are 50 / 110 points at every level; Core: those regions get
  /// the rule of the third region (alanine 1.2-1.5x the points of On at levels 2-4); Off: the level's largest rule
  /// everywhere (1.7-1.9x). Core or Off shrink the gap between analytic frequencies on a fixed grid (grid_response = false) and finite-difference
  /// (grid-response) frequencies of an open-shell meta-GGA (CH2 triplet TPSS 10-14 -> 2-3 cm^-1 at levels 2-4), not that
  /// of closed-shell molecules (alanine PBE / TPSS: the same gap with all three); docs/user-guide.md "Angular pruning and
  /// frequencies". Not applied to the VV10 or COSX grids.
  /// Light is, to COSX's: another grid, energies differ from On's by about the error of either; docs/performance-xc.md "Light
  /// grids". C++ and CLI only.
  GridPruning grid_pruning = GridPruning::On;
  /// Grid of the VV10 double integral (functionals with VV10 non-local correlation only): 1..5, or 0 = two levels
  /// below grid_level, at least 1. Its cost grows with the square of the number of grid points.
  int nl_grid_level = 0;
  /// The memory limit of this process (all threads), MB: stored integrals, the RI tensor and its per-thread buffers, the
  /// integral-direct J/K buffers, the XC AO cache. The SCF never fails for lack of it: what does not fit is kept on disk
  /// (spill) or recomputed. Not yet covered: the RI gradient (throws when its tensor does not fit) and the spin-orbital
  /// post-HF path (ignores the limit, except that the CCSD(T) density recomputes the triples when keeping them would
  /// pass it); docs/conventions.md, "Threads, memory and scratch".
  double memory_mb = 8000;
  /// Directory for scratch files (data that does not fit memory_mb, see spill); empty = the current working directory.
  /// Files are named dusk-<pid>-<n>.tmp and deleted when no longer needed. On a cluster, point it at node-local disk.
  std::string scratch_dir;
  Spill spill = Spill::Auto;
  /// Spill::Auto: longest time in seconds to spend writing the file of the stored four-centre integrals. As soon as the
  /// measured write rate shows that it would take longer, the file is removed and J/K are integral-direct. 0 (default):
  /// no limit; negative or NaN: std::invalid_argument. The limit holds per file, so every geometry and every range-separated
  /// operator tries again, and not for an eri_file of integrals that fit memory_mb. The two J/K differ within
  /// integral_threshold, so with a limit the last digits can depend on the disk.
  double spill_write_seconds = 0;
  /// JKMethod::Stored (also when Auto picks it): read the integrals from this file if it holds a valid tensor for this
  /// basis, geometry and integral_threshold (bite::StoredJK checks), else compute them and write the file. The format
  /// is bite's; files of other programs are not readable. Empty: compute, write nothing.
  std::string eri_file;
  /// JKMethod::RI: keep the three-index tensor B in single precision (half the memory; relative rounding 6e-8 per element,
  /// energy error about 1e-6 Eh, water PBE 1.4e-6 Eh); J and K accumulate in double. The environment variable
  /// DUSK_RI_SINGLE (any value) switches it on as well and overrides a false here. Off by default.
  bool ri_single_precision = false;
  /// JKMethod::RI with B in core: K in single precision (float half-transform and syrk, about 2x faster) in the DIIS
  /// iterations whose previous commutator is above max(3e-5, 30 x convergence.commutator), and in the first iteration of
  /// a run without start orbitals. Later iterations are double precision from a full build and a single-precision
  /// iteration never ends the run, so the converged energy is that of the double path (to its convergence).
  /// Off by default: the single-precision Fock matrices stay in the DIIS subspace and hold the commutator at ~5e-7
  /// until they leave it (damped water/stretched N2: 1-2 more iterations), and the energies of those iterations
  /// (iteration callback, the energy-rise checks of the DIIS ladder) are off by up to 3e-5 Eh (FeCl4- def2-SVP).
  /// Also K of the second-order steps' Hessian products (JKMethod::RI, or hessian_df with exact J/K): they only shape a
  /// step, the gradient, the energy that judges it and the convergence test are double precision.
  /// Also for the fitted MP2 part (MP2Options::aux_basis) and K of its Z-vector, see dusk/mp2.hpp.
  bool ri_mixed_precision = false;
  /// JKMethod::RI: K of the guess Fock matrix and of the first step length in single precision, the guess density cut to
  /// its eigenvalues above guess_rank_cut times the largest one. Only the start orbitals see it. 0: exact.
  double guess_rank_cut = 1e-4;
  /// JKMethod::RI with B in core: in DIIS iterations (and the guess) K is built from its action on the occupied orbitals
  /// alone, K = V (C^T V)^-1 V^T with V = K C. Exact between occupied and any orbitals, so energy, commutator and density
  /// are those of the full K. One full build at the final density gives the virtual orbitals. Never under second order or
  /// SOSCF, and in the guess only where the run ends with quasi-Newton steps (SecondOrder::Auto without perturbations).
  /// From this many basis functions on (small molecules lose it again in extra iterations); 0: never.
  int ri_occ_k_from = 0;
  /// JKMethod::RI: J and the exchange of a range-separated hybrid (a K(1/r) + b K(erfc(omega r)/r), a > 0, a + b > 0) from one
  /// fitted tensor: the Coulomb fit, with the hybrid's operator between the auxiliary functions. Half the K work and
  /// memory, no erfc three-index integrals. Error of the energy against exact integrals, a fit
  /// per operator / one tensor, wB97X in 1e-6 Eh: water def2-SVP 14 / 51, alanine 61 / 62, glycine tripeptide 91 / 92,
  /// ferrocene 106 / 105. Free small ions and H2 are much worse, also next to a molecule (def2-TZVP): Cl- 47 / 492, Br- 151 / 781,
  /// H2 23 / 190, alanine + Cl- 152 / 328; H- (def2-SVPD) 113 / 1261. No analytic Hessian. False, or a functional without 1/r exchange: two tensors.
  /// With a symmetry (SCF::set_symmetry) the tensor of all auxiliary shells is made.
  bool ri_rsh_one_tensor = false;
  Solvent solvent;                 ///< implicit solvent; off by default (see Solvent)
  /// JKMethod::COSX: grid of the semi-numerical exchange, DUSK's DFT grid of this level (1..5), independent of grid_level.
  int cosx_grid_level = 1;
  /// JKMethod::COSX: overlap fit (Izsak and Neese 2011, ORCA's and pyscf's default): the density side of K uses
  /// P = S_n^-1 S, S_n the overlap summed on the grid; false: P = 1, needed for SCF::gradient. docs/cosx.md.
  bool cosx_overlap_fit = true;
  /// JKMethod::COSX: grid schedule (ORCA's): from a cold start the SCF builds K on a coarse grid (cosx_grid_level - 1;
  /// below level 1: level 1 with 20 radial points per atom) until its commutator first falls below 1e-4, then on
  /// cosx_grid_level to convergence. The converged energy is that of cosx_grid_level alone. docs/cosx.md.
  bool cosx_grid_schedule = true;
  /// Kohn-Sham: grid schedule of Vxc. > 0: from a cold start Vxc comes from the DFT grid of this level (below grid_level)
  /// until the commutator first falls below xc_grid_switch, then from grid_level to convergence. The converged energy is
  /// that of grid_level alone. 0: off. Ignored with a symmetry (SCF::set_symmetry).
  int xc_coarse_level = 0;
  double xc_grid_switch = 1e-3;
  /// > 0 (below xc_grid_switch): between the two commutators Vxc is the coarse grid's plus the difference of the two grids
  /// at the density of the switch (the energy corrected to first order in the density change), and grid_level takes over
  /// below this one: evaluated once, then again as a difference to the coarse grid if Convergence::commutator is 1e-6 or
  /// looser (energy within 1e-8 Eh; closed shells), else in every iteration. 0: straight to grid_level.
  double xc_grid_final = 0;
  int threads = 0;                 ///< 0 = OpenMP default
  int verbosity = 0;               ///< 0 silent, 1 one line per iteration, 2 timings
};

/// The DFT grid, its pruning and the COSX grid together by name (case does not matter): "DuskGrid1" (quick, for rough work), "DuskGrid2"
/// (the one to use), "DuskGrid3" (final energies, HF and hybrids above all) or "DuskGridClassic" (the defaults above, to repeat older
/// energies). Energies of different names do not compare. Times and errors: docs/user-guide.md "Named grids".
inline void set_grids(Options& o, const std::string& name) {
  std::string n;
  for (char c : name) n += (char)std::tolower((unsigned char)c);
  const int k = n == "duskgridclassic" ? 0 : n == "duskgrid1" ? 1 : n == "duskgrid2" ? 2 : n == "duskgrid3" ? 3 : -1;
  if (k < 0) throw std::invalid_argument("unknown grids '" + name + "': DuskGrid1, DuskGrid2, DuskGrid3 or DuskGridClassic");
  constexpr int dft[] = {3, 1, 3, 4}, cosx[] = {1, 1, 1, 3};
  o.grid_level = dft[k], o.cosx_grid_level = cosx[k], o.grid_radial_points = 0;
  o.grid_pruning = k ? GridPruning::Light : GridPruning::On;
}

}  // namespace dusk
