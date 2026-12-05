// dusk - user options. Every field has a working default; a default-constructed Options runs RHF.
#pragma once

#include <string>

namespace dusk {

/// RestrictedOpen: ROHF / ROKS. WARNING - HIGHLY EXPERIMENTAL, DO NOT USE YET: not validated, not for production work;
/// read the warning at the top of src/scf/rohf.hpp before touching it (only Johannes Bartusel removes that warning).
enum class Reference { Restricted, Unrestricted, RestrictedOpen };
enum class JKMethod {
  Direct,  ///< integral-direct four-centre J/K (bite::build_jk)
  Stored,  ///< four-centre integrals held in memory; over memory_mb on disk (spill), else integral-direct
  RI,      ///< density fitting; needs an auxiliary basis (SCF::set_aux_basis)
  Auto     ///< RI if an auxiliary basis was given, else Stored (in memory if it fits memory_mb, else as for Stored)
};
enum class Guess { Core, SAD, SmallBasis, Read };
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
  SecondOrder second_order = SecondOrder::Auto;
  /// With SecondOrder::Auto, a run that starts from orbitals (a previous run of the same SCF object, SCF::set_guess)
  /// goes straight to the second-order solver, as NoSpherA2 does (back to DIIS if it does not halve the commutator
  /// in 10 iterations); false: DIIS first, as from a guess. On by default: J/K builds of a scan after its first
  /// point, second order / DIIS: water/def2-SVP density-dependent scan of test_interface.cpp 53 / 61, XCW P1 scan
  /// (NoSpherA2, sto-3g) 115 / 149; a single restart after an electric-field step costs 1-2 more (HF 12 / 11,
  /// PBE 11 / 9).
  bool warm_start_second_order = true;
  /// Result::lowest_hessian_eigenvalue (the saddle-point check after a second-order run, a few response builds)
  /// also for a run that started from orbitals; false: skipped there, such a run follows a converged neighbour.
  bool warm_start_eigenvalue_check = false;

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
  /// Part of what makes the J/K builders (and so the model) rebuild.
  bool hessian_df = false;

  bool incremental_fock = true;    ///< build J/K and Vxc from the change since the last full build
  int full_rebuild_every = 8;      ///< iterations between full Fock rebuilds
  /// Also rebuild in full once the commutator has fallen by this factor since the last full build (NoSpherA2, occ: 10),
  /// so the screening error of the difference builds cannot accumulate; 0 = off.
  double full_rebuild_drop = 0.0;
  double integral_threshold = 1e-12;   ///< Schwarz/density screening threshold handed to bite
  double linear_dependence = 1e-7;     ///< overlap eigenvalues below this are projected out (canonical orthogonalisation)

  int grid_level = 3;              ///< DFT grid, 1 (coarse) .. 5 (reference)
  /// DFT grid: radial points per atom instead of the level's count (60 / 75 / 90 at level 3, 150 / 150 / 200 at level 5);
  /// the angular rules stay those of grid_level. 0 = from the level. SCAN needs more than level 5 gives: 300 to 400
  /// (water: 2.5e-7 and 5e-8 Eh from the converged value, level 5 2.3e-5; docs/crosscheck.md). Not available through the C API struct.
  int grid_radial_points = 0;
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
  /// JKMethod::Stored (also when Auto picks it): read the integrals from this file if it holds a valid tensor for this
  /// basis, geometry and integral_threshold (bite::StoredJK checks), else compute them and write the file. The format
  /// is bite's; files of other programs are not readable. Empty: compute, write nothing.
  std::string eri_file;
  /// JKMethod::RI: keep the three-index tensor B in single precision (half the memory; relative rounding 6e-8 per element,
  /// energy error about 1e-6 Eh, water PBE 1.4e-6 Eh); J and K accumulate in double. The environment variable
  /// DUSK_RI_SINGLE (any value) switches it on as well and overrides a false here. Off by default.
  bool ri_single_precision = false;
  int threads = 0;                 ///< 0 = OpenMP default
  int verbosity = 1;               ///< 0 silent, 1 one line per iteration, 2 timings
};

}  // namespace dusk
