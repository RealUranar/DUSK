# DUSK change log

Newest first. One entry per change that a user of the library or of the NoSpherA2 coupling would notice, with the test that
covers it. Commits and branches in brackets.

## 2027-01-02

- **Changed default in `dusk_cli`** (second digit of the version): `frozen_core = auto`. The post methods (`mp2` to `lccsd(t)`) leave the chemical core of each element out of the
  correlation, as ORCA does, counted by `dusk::chemical_core`; before, nothing was frozen without the key. `frozen_core=0` gives the old energies. The JSON of each method names the number used.
  The number equals ORCA 7's default for 27 atoms and ions from C to Cm, with and without core potentials. C++, C and Python: the options of the library stay at 0.
  It is the core of each element also where a correlated orbital lies below it (Zn 3s and Si 2p), as in ORCA: `dusk::core_first`. **Correction:** double hybrids with the automatic core
  froze the lowest orbitals instead; the energies of molecules with Cu or Zn and Al, Si or P change, by 6 to 32 kcal/mol in the correlation energy, all others stay.
  Tests: test_cli "frozen_core = auto ...", test_mp2 "core_first ...", test_dh "the automatic frozen core ...". [frozen-core-auto]
- `dusk_cli`: with `out=` a run ends with a summary on the screen (method, convergence, total energy, dipole moment, HOMO and LUMO, vibrations, barrier, files written) whose last
  line says how it went, e.g. "finished normally: this is a minimum". Without `out=` the screen has the JSON alone, as before. New JSON entry `total_energy`: always the energy to use,
  dispersion included, or that of the last method of `post=`; `energy` is unchanged. ROHF shows the right LUMO, and an optimisation with `post=` says that the structure is that of the SCF. Tests: test_cli "with out= the screen has a summary ...", "total_energy is ...". [cli-summary]
- `task=path+freq`, `saddle+freq`, `ts+freq` and `explore`: the JSON holds the vibrations and free energies of every minimum and transition state; before, only the files of `path_files` did.
  Test: test_cli "task=saddle+freq writes ...". [cli-summary]
- A search for paths or transition states that finds nothing at all ended with "path_json: an empty result" and no JSON if `path_files` was set; now as without it: exit code 1,
  `connected` false and the reason in `message`. Test: test_cli "a search that finds nothing ...". [cli-summary]
- Correction: `scan_relax = false` between two molecules. They move as rigid bodies now; before, a hydrogen bond counted as a bond to keep, and the scan was refused with "without
  relaxation the bond lengths cannot be kept at every value". Scans within one molecule are unchanged. Test: test_path "scan: without relaxation two molecules move ...". [rigid-molecules]
- New feature: key `hessian_aux_basis` of `dusk_cli` (`Options::hessian_df`): the stability check and second-order steps with fitted integrals, 100 atoms HF with the check 408 instead of 1174 s.
  Test: test_cli "hessian_aux_basis ...". [manual-chemists]
- New feature: `dispersion = d4` with `method = b3lyp5` (ORCA's B3LYP) takes the parameters of `b3lyp`, as D3 does; before it was refused. Test: test_d4 "d4: published parameters ...". [d4-b3lyp5]
- New feature: key `freq_molden = file` for `task=freq` and `opt+freq`: the vibrations for viewers that show the motion, as `path_files` writes them for a search; checked before the run; C++: `dusk::write_molden(file, molecule, frequencies)`. With an
  imaginary frequency the summary points to it. Test: test_cli "freq_molden ...". [freq-molden]
- `Options::verbosity` is 0 by default, in C and Python too: the library prints nothing unless asked for. **A program that relied on the lines of the SCF iterations sets it to 1.**
  Test: test_capi "nothing is printed unless asked for". [cli-summary]
- `verbosity=1` with D3 or D4 and `freq_method=analytic` no longer prints the finite-difference lines of the dispersion energy, which read like the energy of the molecule;
  `freq_step` is accepted there with D4 as with D3. Test: test_cli "freq_method=analytic ...". [cli-summary]
- Analytic Hessians in about 0.2 to 0.4 of the time: all coupled-perturbed equations as one block (`cphf_block`), XC response and RI exchange from
  occupied orbitals. RI Hessians that do not fit `memory_mb` run in batches, they were refused before. No crash when OpenMP gives fewer threads
  than asked for. Tests: test_cphf_block, test_ri_hessian_batches, test_hessian. [hessian-rik-trah-cc]
- RI exchange of long molecules with screening (SCF 0.6 to 0.8 of the time, compact ones unchanged); `spill_write_seconds` limits the time for
  writing stored integrals. Test: test_jk. [hessian-rik-trah-cc]
- `second_order=on`: 0.76 to 0.88 of the time; ROHF and ROKS with second-order steps can move by rounding (9e-11 Eh seen). Test: test_convergence. [hessian-rik-trah-cc]
- CCSD and CCSD(T) keep `(ac|bd)` and `(ia|bc)` without permutational duplicates (#54): benzene def2-TZVP peak 22.8 -> 9.9 GB, larger molecules
  stay off the disk. Tests: test_cc_closed_shell, test_cc_spin_blocked. [hessian-rik-trah-cc]
- Named grids: `set_grids(opt, "DuskGrid1" | "DuskGrid2" | "DuskGrid3" | "DuskGridClassic")`, `dusk_cli grids=`. Nothing changes without a name.
  Table of errors and times in docs/user-guide.md "Named grids". Test: test_cli "cli: grids= ...". [dusk-grid]
- H, H2+ and every other system with a spin without electrons crashed in the quasi-Newton steps since DUSK 66: the exchange of their model Hessian
  kept an orbital matrix of the wrong size. Test: test_convergence "convergence: a spin without electrons ...". [no-electrons-of-a-spin]
- A manual for chemists, `docs/manual`: sixteen pages from the first energy to excited states, each with an example to copy, a page that leads from a task to its keys, and a list of all keys, written by
  `tools/manual_keys.py`. `tools/check_manual.py` runs the examples as they are printed and compares the numbers: ctest `manual-<page>`, label slow. [manual]
- Messages of an open shell with RHF and of an analytic Hessian that is not available name the key of `dusk_cli` to set (`reference=uhf`, `freq_method=fd`). [manual]
- Three cases in which the quasi-Newton steps of a COSX run stopped for no good reason. (1) CsF B3LYP/def2-TZVP did not converge in 54 iterations,
  now 18: a rise of the energy up to 3e-7 Eh is the error of the fitted exchange and no longer a bad step. Test: test_cosx "the solver does not
  take back steps ...". (2) 476 atoms HF/def2-SVP gave up after 13 iterations and went on in second order for hours, now 14 iterations: the
  periodic full build on the coarse grid moved the energy by 1.3e-4 Eh, and the step before it is no longer judged by that. (3) 198 atoms
  HF/def2-SVP 15 -> 11 iterations: the final grid is taken from a commutator of 3e-4 on when it no longer falls fast. [exchange-gap]
- New bundled basis set `def2-qzvpp`, H to Rn with the def2 ECPs from Rb on, from occ's Basis Set Exchange file by tools/convert_occ_basis.py.
  HF of five molecules equal to pyscf 2.11 within 1e-9 Eh. Tests: test_ecp "ecp: HF/def2-qzvpp against pyscf ...", "ecp: every element ...".
  [def2-qzvpp]
- K of the final COSX grid is computed once more near convergence if it was first taken far from it: MnO4- HF/def2-TZVP was off by 4e-6 Eh. [exchange-gap]
- Analytic DFT Hessians include the response of the integration grid (`HessianAnalyticOptions::grid_response`, on). With the grid held
  fixed they were wrong for K to Kr and for soft modes at heavier atoms: Br2 had 673i instead of 334 cm^-1 (PBE0/def2-TZVP). This
  reaches `task=freq`, `ts`, `saddle`, `path` and `explore`, and the C API. HF unchanged. An analytic DFT Hessian takes longer now
  (alanine PBE/def2-SVP 39 s instead of 24 s; by differences 62 s). docs/hessian-analytic.md, "Grid response". Test: test_hessian
  "hessian: analytic DFT Hessian where tight functions move ...". [dft-hessian-grid]
- `dusk_bench` writes its output unbuffered, so that a long run shows where it is. [exchange-gap]
- Range-separated hybrids with COSX: both ranges of K in one pass, with the coarse grid, stored potentials and single precision of
  the other hybrids (before: the short range in double precision on the final grid in every iteration). Sucrose wB97X/def2-SVP
  141.5 -> 18.3 s, 100 atoms 2543 -> 69.5 s; energies within 1e-7 Eh, 4e-9 at `conv=tight`. Recompile everything (BITE's `ExecOptions` grew).
  Test: test_cosx "cosx: range-separated exchange ...". [rsh]

## 2027-01-01

- `GridPruning::Light` (`dusk_cli grid_pruning=light`, opt-in, default grids unchanged): about half the points at XC levels 1-3 and 10-31 % less time for K
  of COSX. Error of the XC energy about as before, of COSX at level 1 1.3 to 4.7 times smaller (11 cases, 6-12 orientations). Whole SCF 13-29 % less
  time, PBE of 200 atoms 9-11 % (docs/performance-xc.md, "Light grids"). Tests: test_dft "dft: grid_pruning Light ...",
  test_cosx_gradient "cosx: gradient against finite differences ...", test_cli "cli: grid_pruning=...". [light-grids]
- Exchange in the model Hessian of the quasi-Newton steps from zero differential overlap instead of a fitted tensor of
  4 nbf^2 bytes per auxiliary function: no memory, and time as nbf^3 instead of nbf^4 (105 atoms HF/def2-SVP: 6.7 -> 1.1 s a run). Small `memory_mb` no longer
  changes the state reached (ferrocene+ B3LYP/def2-SVP at 1000 MB ended 20 mEh too high). Energies of COSX runs move by up to
  9e-8 Eh, their scatter at the default convergence; tightly converged they agree within 3e-9. Test: test_convergence "the model Hessian ...". [exchange-gap]
- `memory_mb` counts the COSX builder with its RI-J tensor, and RI-J of a functional without exact exchange without the
  buffers of K. 100 atoms B3LYP/def2-SVP with COSX at 10000 MB needed more than 16 GB, now 9.8 GB; large pure functionals get a larger AO
  cache. [exchange-gap]
- RI-J that is not in core takes the auxiliary functions far from a shell pair through multipoles (BITE's
  `ExecOptions::far_field`): a third of the time for 198 atoms PBE/def2-SVP, energy within 4e-9 Eh. Recompile everything.
  Test: BITE's test_far_field. [exchange-gap]
- COSX and XC of large molecules: the coarse COSX grid is screened by the elements of K (300 x `integral_threshold`), AO values
  below 1e-9 are left out (was 1e-12), and only functions within reach of a block of points are evaluated. 198 atoms
  B3LYP/def2-SVP 200 -> 159 s (220 s before all of these changes), energies within 1e-8 Eh. [exchange-gap]
- `method` knows the usual names of many more functionals (M06-2X, M06, M06-L, CAM-B3LYP, HSE06, BP86, TPSSh, r2SCAN0, PW6B95, ...); case, `-` and
  `_` do not matter, also for the D3 parameters. The message for an unknown name lists them. Test: test_dft "functional names mean what
  pyscf 2.11 means by them". [functional-names]
- D4 has a nuclear gradient: `d4_dispersion(mol, params, charge, true).gradient`, two- and three-body terms with the response of the coordination
  numbers and of the EEQ charges (`eeq_add_gradient`, one linear solve). `dusk_cli dispersion=d4` now works with `gradient`, `task=opt`, `freq`
  (by differences of this gradient, as D3), `scan` and the searches for paths and transition states. Energies unchanged. Test: test_d4
  "d4: gradient against central finite differences" (2e-13 Eh/bohr). [d4-gradient]

## 2026-12-31

- UFF force field as an energy for the geometry optimiser, new header `dusk/uff.hpp`: `uff`, `optimize_uff`, `parse_bonds`, `guess_bonds`;
  `dusk_cli task=opt method=uff [bonds=...]`. docs/geomopt.md, "UFF". Tests: suite `uff`, test_cli "cli: method=uff ...". [uff]
- `optimize` in Cartesian coordinates with a given Hessian no longer makes the internal coordinates it does not use. Where many atoms lie
  on top of each other there were thousands, with an eigenvalue problem of that size before the first step. Results unchanged. [uff]
- BITE 804815e -> 97a3c03 (its `main` with W53, RealUranar/BITE#57, and the symmetry quartets, #56). Recompile everything.
  `JKMethod::Stored` keeps small integrals in single precision (less memory; error within the integral threshold), and
  `eri_file` files of older versions are computed anew. 21 small cases, old against new: energies within 3.4e-11 Eh,
  gradients within 3e-12. Speed not measured.
- A run whose lowest Hessian eigenvalue was computed and is negative prints a warning at verbosity 1, with or without a symmetry
  (not `Reference::RestrictedOpen`). A symmetry that was dropped on the way no longer hides it. [symmetry-scf]
- `ri_rsh_one_tensor` changed between two `run()` calls takes effect; the old builders were kept. Test: test_symmetry "symmetry:
  a range-separated hybrid with one RI tensor takes the whole builder". [symmetry-scf]
- Symmetric runs with RI exchange: another root of the fitting metric. J was off by up to 3e-9 Eh in coronene and 2e-7 Eh in
  C60 (HF, def2-SVP), now 4e-10 and 2.5e-9 (C60 varies by 2.8e-9 with its orientation without symmetry). Test:
  test_symmetry "symmetry: J of the unique auxiliary shells does not amplify the rounding of the integrals". [symmetry-scf]

## 2026-12-30

- The symmetry of `SCF::set_symmetry` together with the SCF changes below (docs/symmetry.md, "Together with the other SCF
  features"): quasi-Newton steps from the model Hessian are put back among the invariant rotations; COSX's one K of the final
  grid and its stored potentials work on the unique atoms' grids; J and K of damped densities and of the first step's length
  also come from the reduced builders; `ri_rsh_one_tensor` takes the whole tensor; the VV10 pairs over images are summed
  once per outer point in double precision; `set_fock_projector` acts after the average. Tests: test_symmetry
  "symmetry: quasi-Newton steps ...", "symmetry: COSX with the K of the final grid ...", "symmetry: a range-separated hybrid
  with one RI tensor ...", "symmetry: together with set_fock_projector", "symmetry: densities averaged in the first
  iterations and damping". [merge of symmetry-scf with #49, #50, #55, #56]
- C API `dusk_symmetrise` (python `Lib.symmetrise`): exact operations and symmetric coordinates from the host's own
  operations, before `dusk_set_symmetry`. Test: test_capi "capi: symmetry operations given by the caller (NH3)". [symmetry-scf]
- Symmetric runs: `FockModel::build` averages the density over the group before the reduced builders, grids and the
  energy use it. What rounding left of its asymmetry (1e-11) gave up to 2e-8 Eh with exact J/K in diffuse or large
  basis sets. Test: test_symmetry "slow-symmetry: exact builders with a diffuse basis far from the origin". [symmetry-scf]
- The point-group symmetry reaches the interfaces: `dusk::find_symmetry` (detect and symmetrise), `dusk_cli
  symmetry=off|auto` (default off; `symmetry_tolerance`), C API `dusk_find_symmetry`, `dusk_set_symmetry`, appended
  `dusk_result.symmetry_order` / `symmetry_broken`, and the python ctypes wrappers. Tests: test_symmetry "symmetry:
  find_symmetry ...", test_capi "capi: symmetry ...", test_cli "cli: symmetry=auto ...". [symmetry-scf]
- A symmetric run with DUSK's exact J and K (direct or stored) computes the symmetry-unique shell quartets only (needs
  BITE's `ShellSymmetry`), as does the exact J of COSX without an auxiliary basis; energies and gradients are those of the
  whole builders (8e-11 Eh). The whole stored tensor is made only when something needs it. Not with a J/K callback,
  `eri_file` or integrals on disk. Runs without a symmetry are unchanged. Tests: test_symmetry "symmetry: exact ...",
  "symmetry: SCF with the exact builders ...", "symmetry: no exact builder ...". [symmetry-scf]
- A symmetric run whose RI tensors do not fit `memory_mb` computes RI-J from one shell pair per orbit (from PR 52 by
  Florian Kleemiss; needs BITE's `ExecOptions::pair_mask`). K of the direct builder and runs without a symmetry are
  unchanged. Tests: test_symmetry "symmetry: J not in core from the unique shell pairs ...", "symmetry: SCF with J from
  the unique shell pairs ...". [symmetry-scf]
- `optimize_scf` and `hessian_fd_scf` throw `std::invalid_argument` when the factory's SCF does not have the requested
  atoms (1e-8 bohr); before, a factory that moved them gave wrong gradients silently. Test: test_symmetry "symmetry: a
  factory that moves the atoms is refused". [symmetry-scf]
- `SCF::set_symmetry` (C++): the Fock matrices are averaged over a point group given as `dusk/symmetry.hpp` operations,
  so that the densities are exactly invariant; `Result::symmetry_order`, `symmetry_broken`; `SCF::gradient` is projected.
  Perturbations reduce the group (judged by strength times operator, again at convergence), a spin density without the
  symmetry ends it (warning; restored once if the converged density has it after all). Unrestricted symmetric runs check
  for a saddle point. Runs without operations are unchanged. Tests: test_symmetry "symmetry: ...", "slow-symmetry: ...". [symmetry-scf]
- Such a run computes XC, VV10 and COSX exchange on the grids of the symmetry-unique atoms only, and `SCF::gradient`
  differentiates those quadratures. Its energy differs from the run without symmetry by the orientation error of the grid
  (up to 7e-5 Eh with COSX's level-1 grid for orbits of up to 6 atoms; docs/symmetry.md, "Reduced quadratures"). Orbits
  of 10 atoms and more take finer reduced grids (XC + 1; COSX + 1, above 24 atoms + 2; while that is
  smaller than the whole grid). Every added
  perturbation reduces the group whatever its strength, so that a scan through 0 keeps one quadrature; a group of order 1
  is no symmetry; reduced objects are built only when used. [symmetry-scf]
- Such a run builds RI-J and RI-K from the auxiliary shells of the unique atoms (B smaller by naux_U/naux: benzene 1/6,
  C2H4 0.42), when that is at most 0.7 and the tensor fits `memory_mb`; energies and gradients are those of the whole
  builder (6e-10 Eh). Tests: test_symmetry "symmetry: RI...", "symmetry: SCF with the RI builders...". [symmetry-scf]
- `Options::ri_mixed_precision` also covers K of the Hessian products of second-order steps (`jk = RI` or `hessian_df`): B Co
  is kept as float, so it needs half the memory (52 atoms/def2-SVP: peak 13.6 -> 10.3 GB). Gradient, energy and the
  convergence test stay double. Two equal spin densities take one build there too, which keeps a UHF run at a closed-shell
  solution. Tests: test_jk "jk: second-order products keep equal spins equal", "jk: Options::ri_mixed_precision in the
  second-order steps ends at the double-precision solution ...". [single-precision-second-order]
- `SCF::set_fock_projector`: the host projects the spin Fock matrices, the Hessian products and the starting densities, for
  orbitals that keep a symmetry it knows, also one that exchanges the spins. The change of F at the switch to the final
  COSX or XC grid (`xc_grid_final`) is projected too (test_solver "... also projects the change to the final COSX and XC
  grids"; before, it left the density 3e-8 to 1e-7 outside the projection there). C++ only. Test: test_solver "solver:
  set_fock_projector keeps the symmetry it projects onto". [fock-projector]
- COSX: the potentials of the coarse grid are kept between builds in the memory that `memory_mb` leaves (docs/cosx.md, "Grid
  schedule"; test_cosx). A larger `memory_mb` makes COSX runs faster up to about 35 GB for 100 atoms def2-SVP, 120 GB for
  def2-TZVP.
- COSX exchange of large molecules two to three times faster. [xc-grid-schedule]
  - Matrix products and the overlap fit only over the functions that reach a window of 128 points (7 % of 4720 functions at
    476 atoms), in single precision on the coarse grid.
  - One full K on the final grid; later density changes from the coarse grid (docs/cosx.md, "Grid schedule").
  - BITE's `ExecOptions::single_below`: weak shell pairs, and all pairs on the coarse grid, in single precision.
  - A hybrid screens the build on the final grid 1/c times as loosely, c its part of K. Not the coarse grid: there it cost
    3 more iterations (100 atoms B3LYP/def2-TZVP).
  - The switch to the final grid no longer waits for a commutator that the coarse grid cannot reach.
  - A functional without exact exchange runs as with `JKMethod::Auto`, without the COSX grid (test_cosx).
- Becke weights over all atoms at once and without atoms that cannot change a weight: 26 -> 7.6 s for 476 atoms at level 3.
- The `dusk` target takes the compile options of the BITE submodule (instruction set, contraction), and `win-clang-release`
  builds with /Ob2: CMake's default for RelWithDebInfo is /Ob1, which inlines nothing that is not marked inline.
- Reaction paths: `dusk::find_path` (`dusk/path.hpp`, `dusk_cli task=path`), minima, transition states and the lowest route between two structures, on a
  Gaussian process trained as the search goes, several energies and gradients at a time. docs/reaction-path.md, suite `path`.
- Transition states from one structure, a guess or a minimum: `dusk::find_saddles`, `task=saddle`; from the top of a scan: `scan_saddle=true`. Suite `saddle`.
- A selection of transition states out of a minimum below a given barrier, without methyl rotations and the like: `task=ts`.
- `task=explore`, `dusk::explore`: a network of minima and transition states from one structure or between two, with alternative routes, frequencies and free energies.
- `dusk::external_forces` (`dusk/external.hpp`): energies and gradients from another program for every function that takes them; `path_external=`: searches with them, results with the method asked for. `tools/dusk_forces.py` for MACE models and ASE calculators. Suite `external`.
- Reaction path searches with a functional run on a coarse grid; what they show is refined with the settings asked for (`path_rough=false`: one level).
- `path_files=stem`: the result as one JSON object, xyz and Molden files (docs/reaction-path.md, "Files"). Suite `explore`.
- Relaxed scans of a bond, an angle or a dihedral: `dusk::relaxed_scan` (`dusk/scan.hpp`, `task=scan`), `OptOptions::hold`, `hold_direction`; without relaxation: `scan_relax=false`. Suite `scan`.
- Optimiser: a DFT grid's small net torque no longer sends larger molecules to Cartesian coordinates (glycine trimer PBE/def2-SVP 62 -> 30 steps).

## 2026-12-29

- DEFAULT CHANGE: `SecondOrder::Auto` without perturbation terms (`add_perturbation`) and without ROHF ends its cold runs with
  quasi-Newton steps from a model Hessian instead of DIIS, and takes them instead of the trust-region solver where DIIS stalls
  or is lost and from a warm start. The model is the orbital-energy part plus J and K in a minimal auxiliary basis (an s and a
  p function per valence shell for J, the s function for K; the "ris" model of Zhou, Della Sala and Parker,
  doi:10.1021/acs.jpclett.2c03698, used for SCF steps in arXiv:2612.42158), solved by a few conjugate-gradient steps; memory at
  most a quarter of `memory_mb`; J alone for closed shells beyond that; DIIS as before when that
  does not fit either. A step that raises the energy shrinks the radius, one that finds negative curvature is followed further, so that runs
  leave saddle points DIIS stops at. A run with a nearly singular overlap stays with DIIS. 157 runs
  of small molecules, ions and metal complexes (HF, B3LYP, PBE0, PBE, r2SCAN, wB97X, def2-SVP): all converge, 9 end 1.5e-4 to
  0.27 Eh lower than before, 2 with a freely turning d shell 0.9e-6 and 1.7e-6 Eh higher, second-order steps 118 -> 7.
  Timings: docs/performance.md. `second_order = On` and `Off` and every run with a perturbation behave as before, except that
  the second-order solver's preconditioner without perturbations is the same model (10 to 45 % fewer response builds).
  `soscf = true` changes nothing for runs that have the model. `Result::lowest_hessian_eigenvalue` is set only when the
  second-order solver ran or these steps took over from a DIIS that was stuck or lost, so most runs no longer pay for it. Not
  every run leaves a saddle point (NiO and CrO, HF): for open shells and 3d metals use `stability_check`. Tests: test_solver "quasi-Newton steps with the model
  Hessian ...", "a warm start at a moved geometry ...", test_convergence "the model Hessian ...". [area-hf]
- `xc_grid_final`: the energy of the corrected coarse grid now fits its Fock matrix (first order in the density change; a
  constant shift was off by 6e-6 Eh at a commutator of 1e-4), the energy criterion no longer counts the difference of the two
  grids at the switch, and below `xc_grid_final` the final grid is evaluated once instead of in every iteration (commutator
  thresholds of 1e-6 and looser). One iteration less for most Kohn-Sham runs. Test: test_jk "the cheap guess K, ...". [area-hf]
- `ri_occ_k_from` acts on the guess only in runs that end with these quasi-Newton steps. [area-hf]
- J and K of damped densities and of the first step from the parts already built, J of unrestricted RI runs once from the total
  density. [area-hf]
- `Options::ri_rsh_one_tensor` (default off): J and the exchange of a range-separated hybrid from one RI tensor, the Coulomb fit
  with the hybrid's operator between the auxiliary functions. Error against exact integrals, a fit per operator / one tensor, in
  1e-6 Eh: wB97X/def2-SVP water 14 / 51, alanine 61 / 62, glycine tripeptide 91 / 92, ferrocene 106 / 105; CAM-B3LYP 11 / 31,
  49 / 51, 65 / 70, 92 / 92. Free small ions and H2 are much worse, also next to a molecule (wB97X/def2-TZVP): Cl- 47 / 492,
  Br- 151 / 781, H2 23 / 190, alanine + Cl- 152 / 328. Tests: test_jk "J and K of a range-separated hybrid from one fitted tensor", test_gradient
  "a range-separated hybrid with J and K from one tensor ...". [area-rsh]
- VV10: with `xc_coarse_level` the pairs are summed only when the final grid is evaluated, each pair once with one division,
  in single precision between far tiles and before the last switch of grids, and the potential is kept while the density moves by less
  than 3e-5. A run has 2 to 4 passes over the pairs instead of 16 to 18; the converged energy is the same to 3e-10 Eh. [area-rsh]
- Vxc assembled in pieces of 64 rows that stay in the cache, in single precision on the coarse grid; the RI tensor
  multiplied in blocks of up to 512 rows. Results change by rounding. [area-rsh]
- Closed shells without perturbations: DIIS no longer damps a swinging density below a commutator of 1e-3, and with
  `xc_grid_final` the last iterations stay on the coarse XC grid with its correction (commutator thresholds from 1e-6 on).
  Converged energies to 2e-9 Eh; a molecule of light atoms takes about as many iterations, a metal complex up to 6 more (each cheaper). [area-rsh]
- `Options::ri_mixed_precision`: single-precision K down to a commutator of 3e-5 instead of 1e-4, not in runs with a
  perturbation. [area-rsh]
- Meta-GGA: the first step's length takes the curvature from D forward. TPSS could stand still for four iterations
  (sucrose/def2-TZVP: 16 iterations, now 12). [area-rsh]
- RI-MP2 and the fitted part of double hybrids rewritten (`src/post/ri_mp2.cpp`): every occupied pair once, one amplitude per
  pair type, off-diagonal densities from the Lagrangian over orbital-energy differences, the virtual part of the Lagrangian
  from the AO integrals in blocks. `double_hybrid` with `relaxed_density` makes one MP2 pass instead of two; open shells no
  longer build n^4 integrals (gly3+ B2PLYP/def2-SVP 54 -> 2.2 GB). Same energies and densities in double precision; single
  precision with `Options::ri_mixed_precision`. More than twice `memory_mb` is refused with the size needed, now also for the
  energy of an RI double hybrid, which had no limit. Tests: test_mp2 "RI-MP2 relaxed density and energy equal pyscf's", "RI-MP2
  density of six degenerate occupied orbitals", "single-precision RI-MP2". [area-mp2]
- `mp2` and `df_correlation` (MP2 only) with `aux_basis` accept RI-JK and COSX Hartree-Fock references. [area-mp2]
- The Z-vector of `z_vector`, TDDFT and the relaxed MP2 densities on an RI reference: K in the occupied columns only
  (`FockModel::occupied_response`), the coarse XC grid of `xc_coarse_level` for the inner steps with the residual on the full
  grid. `mp2` and `double_hybrid` on a Kohn-Sham, RI or COSX reference solve it to 10 x `convergence.commutator` (at most 1e-5
  relative, 1e-9 before). Tests: test_jk "RIBuilder::exchange_occupied = K Co", test_dh "the coarse XC grid and single
  precision of the Z-vector leave the relaxed density". Timings: docs/user-guide.md, "RI-MP2 with the relaxed density". [area-mp2]

## 2026-12-28

- RI-J without exact exchange (LDA, GGA, meta-GGA) keeps the raw three-index integrals and puts the inverse metric on the
  fitted vector; the tensor is multiplied by M^-1/2 only when something asks for K. Sucrose PBE/def2-TZVP, 8 threads:
  B tensor 7.9 -> 1.2 s. J of a builder that later makes a K changes by rounding at that point (4e-14); a build that asks
  for J and K together is bit-identical to later ones, as before. RI-J runs its two passes in row blocks on the threads
  that own the pages (4.1 -> 1.6 s for 14 builds there). [xc-grid-schedule]
- `Options::guess_rank_cut` (default 1e-4): RI-K of the guess Fock matrix from the leading eigenvectors of the SAD density
  (193 instead of several hundred for sucrose/def2-TZVP, 91 occupied) and in single precision, as is the K of the first step
  length. Only the start orbitals change. HF 46.3 -> 38.4 s there. 0 restores the exact K. [xc-grid-schedule]
- `SecondOrder::Auto` no longer leaves DIIS for an energy more than 1 Eh above the lowest one in the first 7 iterations
  of a cold start. Ferrocene, Ni(CO)4 and MnO4- (PBE) overshoot once and come back: def2-TZVP, 8 threads, ferrocene PBE
  24.0 -> 7.3 s, Ni(CO)4 PBE 13.4 -> 1.8 s, same energies; 8 other metal complexes unchanged. [xc-grid-schedule]
- Density fitting of large molecules: above 1000 auxiliary functions the condition limit of the metric's Cholesky factor
  (1e12) grows with their number, and past 1e12 the factor is kept when a test fit returns a known density to 1e-8 (Coulomb norm), instead of always going to the eigen-decomposition. The estimate grows with the
  size of the molecule: 476 atoms/def2-SVP (23452 auxiliary functions, 1.4e12) spent 358 s there, now 15 s.
  [occ-ri-k]
- RI-J without exact exchange takes the density difference between the periodic full builds when the three-index integrals
  are not in memory: 341 -> 289 s of J for 476 atoms PBE/def2-SVP. [occ-ri-k]
- `Options::ri_occ_k_from` (default 0 = off): from this many basis functions on, RI-K of the DIIS iterations is built from
  its action on the occupied orbitals (occ-RI-K, Manzer, Horn, Mardirossian and Head-Gordon 2015, compressed as in Lin's
  ACE), and a full K once at the end for the virtual orbitals. The first step's line search then also uses one K of rank
  nocc instead of two of rank 2 nocc. Test: test_jk "the cheap guess K, ...". [occ-ri-k]
- `Options::xc_coarse_level`, `xc_grid_switch`, `xc_grid_final` (off by default): Vxc of the early iterations from a lower
  grid level, the converged energy that of `grid_level`. Test: test_jk "the cheap guess K, the coarse XC grid and J from
  raw integrals end at the energy of the plain run". [xc-grid-schedule]

- CCSD(T) on disk: (ac|bd), (ia|bc) and their half-transformed file hold the symmetric last index pair once, (ac|bd) is
  applied in its symmetric and antisymmetric parts: half the scratch space and half the reading per iteration (39 occupied,
  441 virtual orbitals: 708 -> about 355 GB at the peak). The space is checked before the integrals; without room, integrals
  above twice `memory_mb` now stop the run with a message instead of being held in memory (four runs ended in `bad_alloc` or
  were killed after hours). Test: test_mp2 "integral blocks on disk equal ...". [#53, first part of #54]
- `stability_check` with `ri_occ_k_from`: the full K is built before the analysis. Without it the lowest eigenvalue was
  wrong (NO/def2-SVP HF 0.79 instead of 0); the energies were not affected. Test: test_jk "the cheap guess K, ...".
- `hessian_df` with integral-direct Fock builds: the fitting tensor and the buffers of these builds share the J/K part of
  `memory_mb`; the tensor no longer takes all of it on top of the buffers. Test: test_jk "hessian_df's tensor and ...".

- Second order with a perturbation that has a response (XCW, PCM) computes 3 instead of 5 perturbation responses per
  Hessian product: `Trah::learn` no longer repeats those of `solve`. Results change by rounding only. Tests: the
  existing ones of test_solver and test_convergence. [trah-single-response]

- Second order no longer repeats a rejected step. A step whose predicted gain is below the noise of a Fock build was
  rejected when the energy rose, but the trust radius stayed, so the same step came back until `max_iterations`. Seen in
  DFT runs of linear open-shell molecules (S2+, S2-, O2+, NO, CrS, CoF, TiBr), 31 of about 4600 runs of the accuracy
  comparison with ORCA and occ. The radius now shrinks to a quarter of the rejected step. Test: test_convergence "a
  rejected second-order step below the noise is shortened, S2- TPSS". [scf-stuck-step]
- A second-order step may use up to 100 Hessian products (30 before). Five of those 31 runs (CoF, TiBr, CrS) also have
  an orbital rotation that costs almost no energy (curvature ~1e-6); 30 products did not resolve it and the gradient
  stayed just above the threshold. Steps that reach their tolerance earlier are unchanged. Test: test_convergence "a
  nearly free orbital rotation is resolved within a second-order step, CoF TPSS". [scf-soft-mode]

## 2026-12-27

- `Options::hessian_threshold` (new, default 0 = off): the second-order solver's exact, integral-direct Hessian products
  may be screened more loosely than the Fock builds; the gradient, and so the converged solution, keeps
  `integral_threshold`. Test: test_solver "solver: hessian_threshold leaves the converged energy alone".
  [low-memory-second-order]
- `hessian_df` when memory is short: the fitting tensor is planned against what the Fock builders hold between builds
  (integral-direct: nothing, their chunk buffers were counted before), and the option is dropped, with one line at
  verbosity 1, when the tensor does not fit in core. Before, it was recomputed in batches several times per product.
  Test: test_solver "solver: hessian_df gives way to exact products when its tensor does not fit memory_mb".
  [low-memory-second-order]

## 2026-12-20

- Semi-numerical (not analytic) Hessians and frequencies for meta-GGAs of the laplacian (AG1): the exchange-correlation
  second derivatives are finite differences, the rest of the Hessian is analytic. `hessian_analytic`, `dusk_cli task=freq
  freq_method=analytic` and `dusk_frequencies` with `DUSK_FREQ_ANALYTIC` no longer refuse `scan-l`, `r2scan-l`,
  `mgga_x_br89` and the other laplacian functionals, RKS and UKS. BITE evaluates AO derivatives to third order and the
  fixed-density second derivatives of these functionals need the fourth: `dft::XC::hessian()` /
  `hessian_unrestricted()` now take them from five-point differences (step 1e-4 bohr) of the analytic XC gradient and
  Vxc with one atom moved together with its shells and grid points (new `XC::hessian_displaced`, 12 natom XC passes on
  grids built for the displaced geometries); the CPHF kernel stays the central difference of Vxc. These Hessians
  include the grid response (the other functionals' hold the grid fixed): the fixed-grid variant put water
  r2SCAN-L/def2-SVP (grid 3) at translation sums of 1.3 Eh/bohr^2 and its bend 34 cm^-1 above differences of the SCF
  gradients; with the moving grid 0.009 cm^-1 and 6e-10. Against differences of DUSK's own SCF gradients (pyscf has
  no laplacian functionals), def2-SVP, Core pruning: grid 3 water BR89 3.6e-7, r2SCAN-L 2.9e-6, CH2 triplet UKS r2SCAN-L
  4.8e-6 Eh/bohr^2 (3-point at 1e-3), frequencies <= 0.012 cm^-1; grids 4 and 5 (Core pruning) against 5-point differences <= 9.0e-6 (SCAN-L), 7.5e-6 (r2SCAN-L), 8.5e-8 (BR89) Eh/bohr^2 and <= 0.019 cm^-1 (water RKS, CH2 triplet UKS BR89 and r2SCAN-L). Closed-shell UKS = RKS 1.4e-10.
  The fixed-grid mode of `hessian_displaced` matches the analytic PBE and TPSS terms to 4.8e-9 (step 1e-5). LDA, GGA
  and tau meta-GGA Hessians are unchanged bit for bit (dusk_cli analytic Hessians of water PBE/TPSS/r2SCAN and CH3 UKS
  PBE/TPSS identical to the integration build). Water r2SCAN-L grid 3, 16 threads: analytic 1.9 s, `fd` 2.7 s.
  Against `freq_method=fd` (F6, 6N differences of SCF gradients), review measurements (r2SCAN-L / def2-SVP, grid 4, Core
  pruning, 16 threads, Hessian stage): water 4.0 s against 5.7 s, NH3 8.5 against 10.3 s, alanine (13 atoms) 331 s
  against 542 s, peak resident memory 2.4 against 4.4 GB: only 1.2-1.6x faster than F6, and no more accurate (alanine
  1.9e-6 Eh/bohr^2 and 0.009 cm^-1 from `fd`; NH3 r2SCAN-L / SCAN-L 2.7e-6 / 1.4e-6 from 5-point differences, where
  `fd` at its default step is 5.9e-7 / 9.1e-6 off); translation sums 5e-8 against 3e-7. Bit-identical at a fixed thread
  count, 1e-10 between 1 and 16 threads. VV10
  and double hybrids stay refused; the C API refusal test now uses VV10 and runs SCAN-L. Tests: test_hessian "analytic
  Hessian of laplacian meta-GGAs against differences of DUSK's gradients (...; grid 3)", "slow-hessian: analytic
  Hessians of laplacian meta-GGAs against 5-point differences of DUSK's gradients (...; grids 4 and 5, Core pruning)"
  (new ctest entry slow-hessian-lapl), "analytic Hessian, what is refused and the options"; test_dft "XC second
  derivatives by displaced shells equal the analytic ones (PBE, TPSS; restricted, unrestricted); laplacian step
  study"; test_capi "dusk_frequencies method analytic refuses what hessian_analytic refuses ...". Renamed: "hessian:
  analytic Hessian refusals (dependent fit) and meta-GGA FD" (was "... (dependent fit, laplacian meta-GGA) ...").
  [ag1-lapl-mgga-hessian]
- UHF CCSD(T) densities (unrelaxed and orbital-relaxed) need less memory in the (T) step (AG2; NoSpherA2 `ccsd(t)`
  and `ccsd_density = "relaxed"` with triples on a doublet or triplet): the (T) step of cc_uhf.cpp still runs the
  spin-orbital triples_energy, but no longer holds the blocks that are zero by spin. The <ei||bc> slices and
  dE/d<ei||bc> (also each thread's copy) are stored by their S_z-conserving spin blocks (about 3/8 of o v^3), the t and
  z kept for the occupied-occupied Fock block and the rows of that pass by the spin boxes of abc where a triple can be
  non-zero (about 3/8 of v^3 or less), so the triples are kept at a third of the memory and more threads fit
  memory_mb. `ccdetail::uhf_triples_density_bytes` (now per-spin counts) and `ccrelax::uhf_relaxed_bytes` count the
  spin-blocked sizes (Y1 refusal rule unchanged). The closed-shell and spin-orbital routes are unchanged. Same density
  as before to <= 2.5e-14 (CH3, NO2 def2-SVP frozen core 0/1, unrelaxed and relaxed; allyl frozen core 1 unrelaxed,
  0 relaxed), 1 vs 16 threads <= 4.2e-16 (NO2, allyl). Estimates def2-SVP all electrons before -> after: NO2 (T)
  derivatives 201 -> 127 MB, NO2 relaxed CCSD(T) 898 -> 799 MB, allyl relaxed CCSD(T) 3525 -> 2927 MB; allyl
  def2-TZVP (T) derivatives 6863 -> 3220 MB, relaxed CCSD(T) 28348 -> 23490 MB. Peak RSS / wall, 16 threads,
  `dusk_post ... uhf 2 cc <nfc> new T|Tr`, before -> after: default memory_mb (8000): NO2 T 6.90 GB / 7.9 s -> 2.65 GB
  / 6.0 s, NO2 Tr 7.80 GB / 10.0 s -> 3.27 GB / 7.5 s, allyl Tr 7.45 GB / 55.5 s -> 5.32 GB / 47.6 s, allyl nfc 1 T
  2.81 GB / 34.3 s -> 2.67 GB / 30.0 s; at the estimate: NO2 T 311 MB / 89.8 s -> 234 MB / 92.3 s, NO2 Tr 876 MB /
  12.2 s -> 851 MB / 9.7 s, allyl Tr 2.80 GB / 102.4 s -> 2.87 GB / 58.6 s. allyl def2-TZVP: T at the default 8.08 GB /
  2705 s -> 7.32 GB / 878 s (more threads fit), Tr at the estimate 23.96 GB / 843 s -> 21.86 GB / 492 s (same density
  to 4.9e-16; still refused at the default). Tests: test_cc_t_density
  "UHF CCSD(T) density with memory_mb at its (T) estimate" (now also checks kept triples in the default run and
  recomputed ones at the estimate), the UHF spin-blocked vs spin-orbital (T) density and relaxed-density tests of
  test_cc_t_density, test_cc_relaxed and test_cc_spin_blocked. Benchmarks: bench/20261220-ag2 of the run directory.
- Relaxed density of double hybrids (AH1; for NoSpherA2 `-occ` with `method = "b2plyp"` and the other DHs):
  `dusk::double_hybrid(scf, r, {.relaxed_density = true}).D_relaxed` (AO, per spin, total) is D_KS plus the relaxed
  MP2 correction on the KS reference, same- and opposite-spin parts weighted by c_ss and c_os (B2PLYP family and
  DSD/SCS alike), with the KS Fock response (J, exact exchange, XC kernel of the SCF part) in the Lagrangian and the KS
  orbital Hessian (`z_vector`) in the Z-vector; RKS and UKS, exact or RI (`aux_basis`) MP2 part, any J/K in the SCF part.
  `mp2(scf, r, {.relaxed = true})` on a double-hybrid reference is no longer refused (unscaled correction).
  `dusk_cli method=b2plyp density=relaxed` prints and dumps it (`double_hybrid.densities`, `double_hybrid_relaxed`).
  Dipole minus the Richardson finite field of e_total (def2-SVP, grid 2): water B2PLYP frozen core 0 / 1 1.2e-10 /
  1.2e-10 au, OH UKS -6.9e-10, RI MP2 part 1.0e-10, CH3CHO frozen core 0 / 1 -8.8e-12 / -2.2e-11; DSD-PBEP86 MP2 part -3.3e-9 (its SCF part alone is
  8.4e-7 au off its own finite field on grid 2, pre-existing, docs/double-hybrids.md). HF-MP2 densities byte-identical
  (dusk_cli RHF frozen core 1 and UHF). Tests "dh: relaxed B2PLYP density dipole is dE/dF (water RKS, OH UKS, frozen
  core)", "dh: relaxed density of a spin-component-scaled double hybrid and with an RI MP2 part (water)", "slow-dh:
  relaxed B2PLYP density dipole is dE/dF (CH3CHO RKS, frozen core 0 and 1)", "cli: density=relaxed with a double hybrid
  gives double_hybrid's relaxed density (water B2PLYP)". Not in the C API (it has no MP2 density either).
  Review fixes: the Z-vector right-hand side is scaled to max 1, its residual is max(1e-9, 10 integral_threshold), and
  `z_vector` multiplies unit search directions (absolute J/K screening made it fail at integral_threshold 1e-8 to 1e-12);
  tests "dh: relaxed density at the default integral threshold (CH3CHO def2-SVP B2PLYP)", "dh: relaxed density at
  integral_threshold 1e-8 and 1e-10 (water B2PLYP, exact and RI MP2 part)".

- Documentation only (AE4): user guide, geometry optimisation, now states the geometry accuracy of the default
  `opt_convergence = normal` (geomeTRIC GAU, identical thresholds to the reference): water HF/def2-SVP distances 4.3e-4 A
  from the minimum at 7e-8 Eh, 5.1e-7 A with `tight`. No code or default changed. Numbers from scratch/y5/ae4.py; no test
  (existing opt tests cover the criteria).

- Orbital-relaxed CCSD densities of a UHF reference need about a quarter of the memory, CCSD(T) estimates below half (AE1;
  NoSpherA2 `ccsd_density = "relaxed"` on a doublet or triplet): `cc()` with `relaxed_density`, an unrestricted
  reference, `spin_adapted` (default) and no `frozen_orbital_perturbation` now also does the reverse pass of the
  Lagrangian with the integral leaves on in the spin blocks of cc_uhf.cpp (every integral spin block in memory and
  differentiable, one more reverse pass at the converged lambda) and builds W from the derivatives of the stored spin
  blocks and of the (T) step (cut into spin blocks) with the integrals of one general index cut from the three
  spin-pair MO blocks, a few orbitals at a time (at most 256 MB); those MO blocks are made after the tape is given back
  (not held through CCSD, (T) and Lambda). The Z-vector is unchanged (stored MO integrals, not AO J/K builds). No
  spin-orbital t, lambda, integral block or derivative of the CCSD part is built any more (the (T) step keeps its
  spin-orbital slices and derivatives, as for the unrelaxed density). New estimate `ccrelax::uhf_relaxed_bytes`, the
  larger of the reverse pass and the W stage (Y1 refusal rule unchanged), def2-SVP all electrons before -> after: NO2
  CCSD 1744 -> 631 MB, CCSD(T) 1975 -> 898 MB; allyl 7587 -> 2172 MB, 8767 -> 3525 MB; 1-methylallyl 25157 -> 6752 MB,
  29152 -> 11335 MB. Same density as `spin_adapted = false` to <= 3.3e-13 (CH3, CH2 triplet, OH, frozen core 0/1,
  CCSD and CCSD(T); NO2 within the 1e-10 of its slow-cc test), as the AC1 route to <= 9.3e-16 (allyl CCSD and CCSD(T), 1-methylallyl CCSD), 1 vs 16
  threads 3.3e-16 (allyl CCSD), dipole of OH UHF STO-3G (frozen core) vs finite field 5.1e-11 a.u. (CCSD and CCSD(T)).
  Peak RSS / wall, def2-SVP, all electrons, 16 threads, default memory_mb, AC1 -> AE1 in one job (mean of 2,
  `dusk_post ... uhf 2 cc 0 new dr|Tr`): NO2 CCSD 1.77 GB / 5.1 s -> 0.45 GB / 4.4 s; allyl CCSD 7.26 GB / 16.7 s ->
  1.83 GB / 11.9 s; 1-methylallyl CCSD at memory_mb 27000 (refused before at the default) 23.95 GB / 67.9 s -> 5.93
  GB / 49.3 s (default memory_mb: 5.89 GB). CCSD(T): the (T) step plans its kept triples and threads within all of
  memory_mb, so the peak stays near memory_mb (NO2 7.79 -> 7.80 GB, 12.4 -> 11.5 s; allyl 7.46 -> 7.45 GB, 76.8 ->
  72.0 s; 1-methylallyl at 27000 25.4 GB / 344 s -> 25.5 GB / 410 s, other nodes; at the default 6.78 GB, 1452 s: the (T) step recomputes its triples on fewer threads); at memory_mb = the new
  estimate (refused before) NO2 0.88 GB, allyl 2.80 GB (116 s); 1-methylallyl 9.13 GB at 11335 MB, 840 s (the (T) step then recomputes its triples instead of keeping them); peaks within max(estimate, memory_mb) + 0.38
  GB at memory_mb = estimate and half of it. Tests: test_cc_relaxed.cpp "cc: UHF relaxed CCSD density from
  spin-blocked amplitudes equals the spin-orbital route (frozen core too)", its CCSD(T) twin, the NO2 slow-cc case,
  "cc: UHF relaxed density on the spin blocks that exceeds memory_mb is refused before the CC iterations", "cc: UHF
  relaxed CCSD(T) density on the spin blocks on one thread equals the default run", "cc: relaxed density built one q
  at a time equals the one-chunk build" (OH: add_w one orbital per chunk) and the OH/CH3 UHF field-derivative tests.
- (T) density, occupied-occupied block (AD2, RHF and UHF): the o x o dgemm over v^3 per occupied pair is split into 16 fixed
  chunks of the summed index (sequential dgemm each, added in chunk order) instead of one threaded dgemm; with the pthreads
  OpenBLAS of config B that call took 19.3 s of allyl UHF CCSD(T) density (3.3 s on MKL). Density equal to rounding
  (summation order of the chunks); covered by the (T) density tests of test_cc_t_density.cpp.
- Faster DFT SCF (XC block loop; NoSpherA2 `-occ` HAR wavefunctions): block scratch is grown, never shrunk (vector::resize
  zero-filled it anew on most blocks; the AO cache is allocated without zero-fill), incremental passes read the kept
  functions' AO components in place instead of gathering all of them, the scatter into Vxc adds whole runs of functions,
  the Vxc block product is a dgemm plus symmetrisation instead of dsyr2k, and each accumulation chunk computes its
  largest blocks first. alanine / gly3 PBE0 def2-TZVP RI SCF 0.950x / 0.928x (config A, 8 threads), SCF energies
  bit-identical on config A, within 7e-12 Eh on config B. Tests "dft: AO cache and thread count do not change E_xc,
  Vxc or the response", "dft: incremental Vxc has the same E_xc and stays within its bound", "dft: Vxc is the
  derivative of E_xc". [claude/ad1-vxc-assembly]
- Faster orbital-relaxed CCSD and CCSD(T) densities of a UHF reference (AC1; NoSpherA2 `ccsd_density = "relaxed"` on
  a doublet or triplet): `cc()` with `relaxed_density`, an unrestricted reference, `spin_adapted` (default) and no
  `frozen_orbital_perturbation` now solves CCSD, (T) and Lambda with the spin-blocked equations (cc_uhf.cpp, as the
  unrelaxed density) instead of on full spin-orbital tensors; the converged t and lambda are written into spin-orbital
  tensors (the mixed blocks as antisymmetric copies of abab), one spin-orbital residual is recorded at them and one
  reverse pass of the Lagrangian with the integral leaves on gives gamma and dL/d<pq||rs> for the unchanged orbital
  response (`ccrelax::relaxed_density`); with `triples_density` the spin-blocked (T) step also differentiates with
  respect to <ei||bc>, <ma||jk>, <ij||ab>. Memory estimate, Y1 refusal and the spin-orbital blocks of the response
  are unchanged; `spin_adapted = false` keeps the old route. Same densities as that route to <= 1.2e-12 (CH3, CH2
  triplet, OH, NO2, allyl def2-SVP, CCSD and CCSD(T), frozen core 0/1, converged to 1e-12); dipole of OH UHF def2-SVP
  vs finite field 1.7e-9 a.u. (CCSD and CCSD(T)). UHF def2-SVP, all electrons, 16 threads, wall / peak RSS before ->
  after (new: median of 3): NO2 CCSD 11.9 s / 1.98 GB -> 5.6 s / 1.77 GB, CCSD(T) 26.0 s / 8.27 GB -> 14.0 s / 7.79 GB;
  allyl CCSD 72.4 s / 7.26 GB -> 18.1 s / 7.26 GB, CCSD(T) 208 s / 7.76 GB -> 89 s / 7.48 GB (n = 1);
  1-methylallyl CCSD at memory_mb 27000 (estimate 24.6 GB) 264 s / 24.0 GB -> 61 s / 24.0 GB, at 13500 (over, with a
  note) 57 s / 23.2 GB; allyl on one thread 62 s (density equal to 16 threads to 2e-16); at the default convergence
  the two routes' densities differ by <= 7.3e-11.
  Tests "cc: UHF relaxed CCSD density from spin-blocked amplitudes equals the spin-orbital route (frozen core too)",
  "cc: UHF relaxed CCSD(T) density from spin-blocked amplitudes equals the spin-orbital route (frozen core too)",
  "slow-cc: UHF relaxed CCSD and CCSD(T) density from spin-blocked amplitudes equals the spin-orbital route, NO2"; the
  field-derivative tests of OH and CH3 UHF. [claude/ac1-uhf-relaxed-ccsd]
- Closed-shell relaxed CCSD and CCSD(T) estimate with `spill = Never` (AB4): `closed_shell_relaxed_bytes(..., spill_never)`
  adds the packed (ac|bd) (v^4/2 and a little more) and 2 o v^3 ((ia|bc) with the solver's copy) that then stay in memory
  through the reverse pass; they were missing, so the refusal beyond twice `memory_mb` (Y1 rule, message names the needed
  value) missed real need (benzene def2-SVP relaxed CCSD: peak 3576 MB against estimate 2657). Spill Auto estimate and
  results unchanged. Test "cc: closed-shell relaxed density with spill = Never counts the in-memory integral blocks in its
  estimate". Measured peaks in the report of AB4 (`$D/bench/ab4`).
- Slow tests split into per-area ctest entries (AB1): the single `slow` entry (`dusk_tests -tc=slow*`) hit the 3600 s per-test
  timeout inside test_jk in a full verify (job 2697201) and the remaining cases never ran. Now 35 entries (labels `slow` and
  `slow-<area>`, e.g. `ctest -L slow-cc`; the dft, gradient, hessian areas in case groups plus a remainder entry that excludes
  the groups, so no case can fall out), each with TIMEOUT 3600, PROCESSORS 4-8 and OMP_NUM_THREADS of the same size, run by
  `ctest -L slow -j16`; wall of the full verify 72 min (A) / 77 min (B), the slow part of it ~65 min. Longest entries A / B (s):
  slow-lindep 1228 / 1275 (8 threads, was 2078 at 4), slow-hessian-rik5 915 / 939, slow-hessian-charges5 814 / 870,
  slow-hessian-rest 808 / 832, slow-hessian-mgga 779 / 877, slow-gradient-lapl 625 / 661, slow-dft-sad 537 / 630,
  slow-response 374 / 531; all others below 500 s on both; all at most 36 % of the timeout. Before the split: dft 2009 s,
  gradient 1372 s (B 1917 s), hessian beyond 3000 s as single entries. All 103 cases are kept, none weakened. Test: the new
  fast entry `slow-guard` (every `slow-*` case is in exactly one entry; a new `slow-<area>` prefix must be added to
  `DUSK_SLOW_AREAS` in tests/CMakeLists.txt). [ab1-slow-label-split]
- Faster DFT SCF for small and medium molecules (NoSpherA2 `-occ` HAR wavefunctions): `XC::evaluate` factors each
  density D = L L^T (pivoted Cholesky; an SCF density has rank nocc) and takes a grid block's density from phi L
  (LDA, meta-GGA: np x nb x r; GGA: phi0 L, then (phi0 L) L^T for the gradient, 2 np nb r) instead of phi D (np nb^2)
  where that product is smaller by 1.25. A D that is not positive semidefinite (to 1e-13 max D_ii), laplacian
  meta-GGAs and blocks without the saving keep the dense route bit for bit. Same values up to rounding: E_xc and Vxc
  of water def2-TZVP within 2e-15 / 9e-16 (LDA, PBE, r2SCAN, B3LYP, one and two spins); alanine PBE0 def2-TZVP RI SCF
  energy changes by 7e-12 Eh, gly3 by 8e-12 Eh. XC density time alanine -50 %, gly3 -31 % (head node, 4 threads).
  Test "dft: densities from the low-rank factor of D equal the dense route". [claude/ac2-occ-har-scf]
- Unrelaxed CCSD(T) density of a UHF reference on the spin-blocked route (AB2; NoSpherA2 `ccsd(t)` on a doublet or
  triplet, which sets `triples_density`): `cc()` with `triples_density`, an unrestricted reference, `spin_adapted`
  (default), no `relaxed_density` and no `frozen_orbital_perturbation` now runs the spin-blocked CCSD and Lambda
  equations (cc_uhf.cpp) instead of the full spin-orbital ones. The (T) energy and its derivatives come from the
  spin-orbital formula (`ccdetail::triples_energy`, new overload on `TriplesSlices`) on t1, t2, <ij||ab> and the (T)
  slices assembled from the spin blocks, with the matrix products restricted to the spin blocks that are not zero
  (`TriplesSlices::sectors`); dE/dt is mapped back to the stored t2 blocks (abab: the four mixed blocks summed) as the
  constant Lambda source, dE/df into the density. The (T) part's memory (`uhf_triples_density_bytes`, 8 (3 o v^3 +
  5 o^2 v^2 + o^3 v) bytes over spin orbitals) is checked before any integral: refused above twice `memory_mb`, a
  note above it. Also on every route: the recomputed rows of the occupied (T) block no longer take two integer
  divisions per element, and their o x o product runs on the BLAS threads (it ran on one). UHF def2-SVP, all
  electrons, 16 threads, default `memory_mb`, wall / peak RSS before -> after (same node, alternating, n = 3): allyl
  205 s / 6.8 GB -> 78 s / 3.1 GB, NO2 32 s / 8.1 GB -> 15 s / 7.0 GB (triples kept within `memory_mb`);
  1-methylallyl not done in 51 min / >= 16.9 GB -> 628 s / 6.8 GB (n = 1); allyl on one thread 285 s. Same density as the
  spin-orbital route (OH, CH2 triplet, both (T) choices, frozen core: <= 6.4e-13; CH3, NO2 frozen core in slow-cc) and
  as pyscf (OH, CH3; NO2 dipole 1.1e-9 a.u. at nfc 0 and 1, outside the tests); 1 vs 16 threads 1.9e-16. Tests "cc:
  UHF CCSD(T) unrelaxed density through the spin-blocked route equals the spin-orbital one (frozen core too)",
  "slow-cc: UHF CCSD(T) unrelaxed density through the spin-blocked route equals the spin-orbital one, CH3 and NO2",
  "cc: ccsdt-density OH UHF against pyscf", "cc: ccsdt-density options that do not fit are refused" (no test
  compares time or memory). [claude/ab2-uhf-ccsd-t-density]
- UHF CCSD(T) density (AB2 review): the CCSD blocks (ovvv, vovv, vvvo, <ab||cd> and their read buffers) are placed in
  memory or on disk by `memory_mb` less the (T) derivatives' estimate, since they stay through the (T) part (Lambda
  reads them). Before, allyl def2-SVP at `memory_mb` = the estimate (979 MB) peaked at 1598 MB RSS (blocks in memory on
  top of the (T) buffers; Y1 allows 979 + 380). Same density. Test "cc: UHF CCSD(T) density with memory_mb at its (T)
  estimate (CCSD blocks on disk) equals the in-memory run". [claude/ab2-uhf-ccsd-t-density]
- A UHF/UKS singlet (nalpha = nbeta) without `stability_check` and `broken_symmetry` that converged to the spin-restricted
  solution (max|D_alpha - D_beta| < 1e-8) prints, at verbosity >= 1, "UHF converged to the restricted solution;
  stability_check = true (or broken_symmetry) looks for a lower broken-symmetry one" (N2 at 2.5 A: -108.0040 vs -108.6699
  with stability). Note only, no result changes, no Result flag. Test "hard: UHF singlet on the restricted solution is
  reported". [claude/ac4-uhf-singlet-note]
- Local correlation says at verbosity >= 1 when its clusters gain nothing ("local correlation gains nothing here: the
  clusters average N of M occupied orbitals and ...; cc() gives the canonical density faster", closed shell, `ccsd`),
  and `LocalCorrelationResult::clusters_untruncated` reports it (clusters average >= 90 % of the active occupied orbitals
  and of the basis functions). No default changes: `domain_threshold` 0.02 on alanine def2-SVP is slower (226 s) than the
  defaults (147 s) and truncates nothing; measured numbers in the user guide. Test "local: the note on untruncated
  clusters". [claude/ab5-local-screening]
- Relaxed CCSD(T) closed-shell estimate (`closed_shell_relaxed_bytes(..., true)`) also counts the (T) derivative with
  respect to (ia|bc) (o v^3): it is held beside the reverse pass's own (ia|bc) derivatives, so benzene def2-SVP at
  memory_mb = the old estimate (2729 MB) peaked in that pass 0.48 GB above it (8 threads; RSS and heap traces in
  `$D/bench/aa4rev`). The (T) step of the CCSD(T) density also subtracts the converged t1, t2 (held beside the tape)
  from what memory_mb leaves it. Review of AA4. Test "cc: closed-shell relaxed density that exceeds memory_mb is refused
  before the CC iterations" (the estimate in the message).
- Relaxed CCSD(T) density of an RHF reference on the closed-shell route (AA4; NoSpherA2 `ccsd(t)` with `ccsd_density =
  "relaxed"`): `cc()` with `relaxed_density` and `triples_density`, a restricted reference and `spin_adapted` (default) now
  runs the spin-adapted CCSD, Lambda and relaxed pass of Z1/Z2 instead of the spin-orbital equations (no (2 nmo)^4
  blocks, no nmo^4 MO integrals). `ccdetail::triples_closed_shell_grad` gains the derivatives of the closed-shell (T)
  energy with respect to (ia|bc) and (ia|jk) (the adjoint of the W build) and (ia|jb) (V) (`ClosedShellTriplesGrad::ints`);
  they start the chemists' derivative blocks of W, the (T) Fock derivatives go into gamma, and with
  `triples_semicanonical = false` the closed-shell Z-vector step fixes the active occupied-occupied and virtual-virtual
  rotations as the spin-orbital route does. Estimate (`closed_shell_relaxed_bytes(..., true)`): the CCSD one plus
  8 (2 o^2 v^2 + 2 o^3 v) bytes for the (T) derivatives held through Lambda and the pass (CH3CHO / benzene / alanine
  def2-SVP all electrons 483 / 2729 / 3541 MB), Y1 rule as before. Same density as the spin-orbital route: <= 6.4e-13
  (water def2-SVP, frozen core 0/1, invariant and canonical-formula (T)), CH3CHO <= 4.2e-13 (slow-cc); dipole against the
  finite-field derivative of E_CCSD(T) 1.4e-9 a.u. (water def2-SVP, frozen core 0/1, slow-cc; STO-3G 6.2e-11); CH3CHO
  at the bench's default convergence: relaxed dipole within 9.5e-11 a.u., Tr(D h) 1.1e-10 of the spin-orbital route. Peak RSS and wall, def2-SVP,
  all electrons, 8 threads, default memory_mb 8000 (`dusk_post ... cc 0 so|new Tr`, AA1's review commits merged),
  before (spin-orbital, n = 1) -> after (median of 3): CH3CHO 6.2 GB, 195 s -> 1.09 GB, 3.1 s; benzene (spin-orbital
  estimate 72 GB: refused at the default; the unrelaxed spin-orbital (T) density alone did not finish in 110 min, AA1)
  -> 4.27 GB, 86 s ((T) step 58 s); alanine (estimate 90 GB, refused) -> 5.01 GB, 148 s ((T) step 95 s). The adjoint in
  the integrals doubles the adjoint work of the (T) step (per occupied triple 12 more dgemm, as many as one W build).
  At memory_mb = the estimate / half of it: CH3CHO 488 / 396 MB, benzene 3154 / 3020 MB (152 / 258 s), alanine 3785 /
  3722 MB (227 / 422 s); the same relaxed dipole and Tr(D h) to 1e-12 at every memory_mb. Benzene at its estimate is
  0.43 GB above it (before AA1's review commits 0.60 GB): the (T) step plans its threads and oo-pass rows within all of
  memory_mb, as for the unrelaxed CCSD(T) density (0.53 GB above the same memory_mb before that review; RSS traces in
  `$D/bench/aa4`). Tests "cc:
  closed-shell (T) integral derivatives are the finite differences of its energy; kept equals recomputed", "cc:
  closed-shell relaxed CCSD(T) density equals the spin-orbital route (frozen core too)" (frozen core 1 also with the
  blocks on disk, triples recomputed), "slow-cc: closed-shell relaxed CCSD(T) density equals the spin-orbital route,
  CH3CHO (frozen core too)", the field checks of test_cc_relaxed.cpp (RHF ones now on this route); "cc: relaxed density
  that exceeds memory_mb is refused before the CC iterations" asks for the spin-orbital route explicitly, the closed-shell
  refusal test covers CCSD(T). UHF and `spin_adapted = false` keep the spin-orbital route.
  [claude/aa4-cc-rhf-relaxed-triples]
- CC tape contractions whose operand was copied into dgemm order (the o v^3 integrals against singles and doubles) run
  as loops of dgemms on strided views when a time model says that is faster (AA3, docs/performance.md): closed-shell
  CCSD density (NoSpherA2 `ccsd`) `t_tn_permute` -35 to -40 %, wall time benzene / alanine def2-SVP 0.92-0.94x at the
  default memory_mb, 0.97-0.99x at 1600; local -occ density (alanine LNO-CCSD) 0.90-0.93x. The sums run in another order: densities change by <= 3e-16 (unrelaxed), 6e-15
  (relaxed alanine), energies not in the printed digits. Peak RSS: alanine lower, benzene at memory_mb 1600 +50 MB.
  Test "cc: einsum through strided dgemm loops equals the permuted-copy path to 1e-14 (all 4-index orders)"; extents 1
  and odd extents: "cc: strided dgemm loops over labels of extent 1 and odd extents equal the permuted-copy path to
  1e-14"; config B (OpenBLAS's count set to 1 before the parallel loops, else 210 threaded dgemms from inside them in
  that test): "cc: strided dgemm loops make no threaded OpenBLAS call from inside their OpenMP regions (config B)".
  [claude/aa3-tape-operand-permutes]
- The (T) part of the closed-shell CCSD(T) density says at verbosity >= 1 when `memory_mb` leaves room for fewer threads
  than asked ("(T) density: memory_mb leaves room for N of M threads ..."; below what the CCSD part holds: one thread,
  benzene def2-SVP at memory_mb 1500 135 s instead of 46 s for the (T) part); review of AA1. Test "cc: closed-shell (T)
  derivatives are the finite differences of its energy; kept equals recomputed" checks the thread count
  (`ClosedShellTriplesGrad::threads_used`). [claude/aa1-cc-rhf-triples-density]
- Closed-shell CCSD(T) density within `memory_mb` (review of AA1): the (T) part plans its kept triples, its threads and
  the rows of the occupied-block pass within `memory_mb` less what `cc()` holds, but (ac|bd), packed in memory, is no
  tape variable and was not counted, and the heap pages freed by the CCSD iterations and by the first loop's threads
  stayed with the process (glibc). Now counted, and the heap is trimmed before (T) and after its first loop. CH3CHO
  def2-TZVP, all electrons, 16 threads, peak RSS at memory_mb 16000 / 8000 (the default) / 4000 / 1500: before 9972 /
  9842 / 4761 / 2276 MB, now 8950 / 8520 / 4038 / 2261 MB (at 8000 0.19 GB of the 0.52 GB above memory_mb are the
  SCF's stored integrals, which `cc()` does not count); benzene def2-SVP at 8000: 4.2 GB, 59 s. Same density (<= 2.1e-16).
  Tests "cc: closed-shell CCSD(T) density with the blocks on disk equals the in-memory run", "cc: closed-shell CCSD(T)
  unrelaxed density equals the spin-orbital route (frozen core too)" (no test compares memory).
  [claude/aa1-cc-rhf-triples-density]
- Unrelaxed CCSD(T) density of an RHF reference on the closed-shell route (AA1; NoSpherA2 `ccsd(t)`, which sets
  `triples_density`): `cc()` with `triples_density`, a restricted reference, `spin_adapted` (default), no
  `relaxed_density` and no `frozen_orbital_perturbation` now runs the spin-adapted CCSD and Lambda equations instead of
  the spin-orbital ones (no (2 nmo)^4 tensors, no (2v)^4 ladder). The derivatives of the closed-shell (T) energy with
  respect to t1, t2, f_ia and the Fock blocks are typed in cc_rhf.cpp (`ccdetail::triples_closed_shell_grad`: the
  adjoint of the W build, the orbital-invariant oo and vv blocks, or their diagonals with `triples_semicanonical =
  false`); dE_(T)/dt is the constant source of the closed-shell Lambda equations. Keep rule as on the spin-orbital route:
  t~ and Y of every occupied triple i <= j <= k (16 v^3 bytes each, spatial v) are kept for the occupied block when
  they fit what `memory_mb` leaves, else recomputed (`CCResult::triples_kept`); the first loop's threads are capped by
  the same budget. UHF, relaxed CCSD(T) and `spin_adapted = false` keep the spin-orbital route. Same density as the
  spin-orbital route: <= 1.3e-12 (water def2-SVP, frozen core 0/1, invariant and canonical-formula (T)), CH3CHO
  frozen core in slow-cc; at the bench's default convergence CH3CHO dipole 1e-10 a.u. Against pyscf 2.15.1
  (`ccsd_t_lambda_slow` + `ccsd_t_rdm_slow`, `for_grad=True`): CH3CHO def2-SVP dipole 2e-10 a.u. (frozen core 0 and 1),
  the water pyscf cases of test_cc_t_density.cpp now run this route. Peak RSS and wall, def2-SVP, all electrons, 8
  threads, default memory_mb 8000 (`dusk_post ... cc 0 new T`), before (spin-orbital) -> after, median of 3: CH3CHO
  5.09 GB, 109 s -> 1.05 GB, 2.4 s (0.73 GB of it the kept triples; CCSD density + (T) energy: 0.37 GB, 1.7 s);
  benzene (not finished in 110 min, peak RSS >= 44.5 GB when stopped) -> 3.7 GB, 68 s (CCSD density + (T) energy 3.1 GB, 31 s); alanine (spin-orbital not run: its
  (2v)^4 block alone is 10 GB) -> 4.2 GB, 117 s (4.2 GB, 68 s). The (T) part costs 4-5 times the (T) energy (benzene 46
  s against 10 s, alanine 74 s against 19 s, triples recomputed; CH3CHO 0.7 s against 0.14 s, kept). When the triples
  are recomputed, the occupied-block pass also does the first loop's work (each triple built three times, not four) over
  batches of pairs (j, k) with eight times the threads in tasks (their rows, 16 o v^3 bytes per pair, within what
  memory_mb leaves: benzene +0.4 GB peak). Lower memory_mb: CH3CHO at 600 recomputes (peak 0.54 GB, 3.9 s, same
  density to the printed digits); benzene at 3000 peaks at 3.3 GB (CCSD density + (T) energy: 2.7 GB), at 1500 at 2.5
  GB (2.3 GB; the CCSD part alone is over memory_mb there, so the (T) part runs on one thread: 135 s). Tests "cc: closed-shell (T)
  derivatives are the finite differences of its energy; kept equals recomputed", "cc: closed-shell CCSD(T) unrelaxed
  density equals the spin-orbital route (frozen core too)", "cc: closed-shell CCSD(T) density with the blocks on disk
  equals the in-memory run", slow-cc CH3CHO; "cc: triples density with the triples kept
  equals the recomputed one" asks for the spin-orbital route explicitly now. [claude/aa1-cc-rhf-triples-density]
- ctest `python` now runs (AB3): it skipped in every static build (no `DUSK_PYTHON_LIB`), so the ctypes mirror of the C API
  and its `check_layout()` (161 fields against dusk.h) were never executed. A static Linux test build now compiles
  position-independent and links `tests/libdusk_py.so` from the static archive (whole-archive, link only; option
  `DUSK_PYTHON_TEST_SHARED`, default ON; `-DDUSK_PYTHON_LIB=` still wins). Covered by ctest `python` (passed in verify fast,
  A and B); no layout drift found.

- Energy-only DF-CCSD / DF-(T) memory (AA5): `df_correlation` with `ccsd` and no `density` (RHF and UHF) now estimates its
  memory (fitted (pq|rs), integral blocks and amplitudes, as the density's estimate without the Lambda terms and with
  three v^4) before any integral: refused with a message naming the needed `memory_mb` and `cc()` above twice
  `memory_mb`, a note at verbosity >= 1 between once and twice; before, `memory_mb` was ignored. Estimate vs peak:
  alanine def2-SVP nfc 6, 3967 MB vs 3903 MB (CCSD and (T)); acetaldehyde nfc 2, 316 MB vs 342 MB above the SCF.
  Energies bit-identical. Test: "df: energy-only DF-CCSD beyond memory_mb is refused before the integrals (RHF, UHF)".
  [aa5-df-ccsd-energy-memory]
- Closed-shell relaxed CCSD density within `memory_mb` (review of Z2): at memory_mb = the estimate the peak was 1.2-1.7
  GB above it, since the CCSD part planned (ac|bd) / (ia|bc) in memory and its pool within all of memory_mb and kept
  them through the relaxed pass, and glibc kept the freed o^2 v^2 buffers of the iterations and the reverse pass under
  the integral rows of W. Now the CCSD part plans within memory_mb less what the relaxed pass adds, the heap is trimmed
  (glibc malloc_trim) before the reverse pass, W and the Z-vector, and the estimate counts 60 instead of 56 o^2 v^2
  (alanine was 0.40 GB above it at half). Peak RSS, def2-SVP, chemical core frozen, 16 threads, before -> after (MB) at
  memory_mb = estimate: CH3CHO 538 -> 424 (estimate 385 -> 391), benzene 2734 -> 1909 (1537 -> 1597), alanine 3751 ->
  2562 (2092 -> 2182); at half of it 539 -> 424, 1789 -> 1833, 2360 -> 2498; at the default 8000 551 -> 458, 4.6 -> 3.8
  GB, 5.8 -> 4.6 GB. So the peak stays within max(estimate, memory_mb) + 0.38 GB, of which the process with its SCF
  object is 0.20-0.23 GB. Cost: at memory_mb = estimate the blocks now go to disk (benzene 21 -> 70 s, alanine 40 -> 98
  s); default unchanged (15 s, 32 s). Densities equal to 8e-14 across these memory_mb, 1 against 16 threads 2e-15
  (CH3CHO) and 7e-14 (benzene), against the spin-orbital route 1.8e-11 (benzene), 6.1e-11 (alanine); against pyscf
  2.15.1's relaxed CCSD density (bench geometries, CC converged to 1e-12): alanine dipole <= 1.3e-10 a.u., E_CCSD
  1.0e-11 (benzene 1.0e-11; its dipole is zero by symmetry); UHF, relaxed CCSD(T) and `spin_adapted = false` relaxed
  densities byte-identical to claude/integration (CH3 UHF, water RHF). Test "cc: closed-shell relaxed CCSD density on
  one thread and with the blocks on disk equals the default run" (1e-12 / 1e-10). [claude/z2-cc-rhf-relaxed-route]
- Correlated methods refuse a density-fitted reference also when it comes from `jk = Auto` with `SCF::set_aux_basis`
  (before only `jk = RI` and COSX were refused; with Auto the CC / MP2 part ran with exact integrals on RI-JK orbitals,
  and the relaxed densities' Z-vectors with exact J/K on them). New `SCF::density_fitted()`. Test test_combo "mp2:
  refusals on RI, DFT and ROHF-for-CC references, one per correlation method (R5, R9)" (Auto block, relaxed CC
  included). [claude/z2-cc-rhf-relaxed-route]

- `Options::grid_pruning` (W2): angular pruning of the DFT grid at levels 1-4, `On` (default: the grid and every
  energy of before, bit for bit; NoSpherA2 unchanged), `Core` (the two regions nearest each nucleus get the third
  region's Lebedev rule instead of 50 / 110 points) or `Off` (the level's largest rule on every shell). C API
  `dusk_options.grid_pruning` (appended with `reserved5`; `DUSK_GRID_PRUNING_ON` / `_OFF` / `_CORE`; an older
  struct_size keeps On), python ctypes mirror, CLI `grid_pruning=on|off|core`; the SCF rebuilds its grid when it
  changes. Measured analytic-vs-finite-difference frequency gaps (def2-SVP, levels 2 / 3 / 4): CH2 triplet TPSS
  10.6 / 14.5 / 10.4 cm^-1 On, 2.4 / 2.7 / 1.6 Core, 1.8 / 3.2 / 2.4 Off; alanine at its minimum unchanged by the
  pruning (PBE 7.1 / 16.5 / 0.66 with all three, TPSS 44.8 / 12.0 / 2.1 On, 44.0 / 11.2 / 3.2 Core); Core / Off cost 1.05-1.6x / 1.25-1.9x the analytic Hessian. So
  Hessian and frequency runs keep `On`; the user guide (section 3, "Angular pruning and frequencies") has the table
  and advises grid 5 (or 4 for GGAs) for analytic frequencies, `grid_pruning=core` for open-shell meta-GGAs below 5.
  Tests "dft: grid_pruning: the default On is the pruned grid and energy bit for bit; Core and Off have more points;
  level 5 unpruned", "hessian: grid_pruning Core and Off shrink the analytic / finite-difference frequency gap of the
  pruned grid (CH2 triplet TPSS, grid 3)", "cli: grid_pruning=on|off|core reaches the grid ...", "capi: grid_pruning
  reaches Options and dusk_frequencies", python `check_layout`. [w2-hessian-grid-pruning]
- C API, dusk_cli and python mirror (AA2): `dusk_freq_options` gains `method` (`DUSK_FREQ_FD` default / `DUSK_FREQ_ANALYTIC`:
  `hessian_analytic` on the handle's last run), `cphf_max_iterations`, `cphf_tolerance`, `cphf_batch`; `dusk_freq_result`
  gains `cphf_iterations` (appended; older `struct_size` keeps finite differences and writes no new field; the python
  `FreqOptions`/`FreqResult` follow, `check_layout` in ctest python). `dusk_frequencies` also fills the fields an older
  `struct_size` does not cover with the defaults (before, the qrrho fields of a pre-2026-12-19 struct were uninitialised).
  `dusk_cli`: `post=df-mp2 density=unrelaxed|relaxed|both` (RI-MP2 densities, `dusk::mp2` with `aux_basis`) and
  `post=df-ccsd density=unrelaxed` (`df_correlation{.density}`); `df-ccsd(t)`, relaxed `df-ccsd` and ROHF stay refused (exit
  2); keys `freq_cphf_max_iterations`, `freq_cphf_batch`. Tests "capi: dusk_frequencies with method analytic equals
  hessian_analytic; an older struct gets finite differences", "cli: df-mp2 and df-ccsd densities equal the library's",
  "cli: freq_method=analytic gives ..." (new keys). [aa2-capi-cli-features]
- CCSD density speed (Z7, no numerical change): the tape adds a contraction's product into a gradient, into the rows of
  a streamed contraction's output, or into a streamed batch sum in permuted order directly instead of through a permuted
  copy, and a streamed batch sum is permuted once instead of once per batch. Alanine def2-SVP CCSD density at
  memory_mb 1600: tn_permute 27.2 -> 22.2 s, wall 161 -> 159 s; at the default memory no measurable change (operand
  permutations for dgemm, two thirds of the permutation time, are unchanged). Densities and energies byte-identical
  (docs/performance.md). Test: "cc: permute_add, the streamed sums and the fused gradient adds equal permuted copies
  added, bit for bit (all orders of a 4-index tensor)". [z7-cc-tape-permutes]
- Nuclear gradients of laplacian meta-GGAs (Z8): `SCF::gradient` / `XC::gradient` no longer refuse `scan-l`, `r2scan-l`,
  `mgga_x_br89` and the other functionals of the density laplacian (RKS and UKS, with and without the grid response).
  The Pulay term gains vlapl [d_x chi lap chi + lap(d_x chi) chi + 2 grad d_x chi . grad chi] from bite's AO third
  derivatives (order 3, evaluated per block, not cached); `optimize` and `hessian_fd` take these functionals now, the
  analytic Hessian still refuses them. pyscf 2.15.1 runs no laplacian functional (libxc `_eval_xc`:
  NotImplementedError), so the references are five-point differences of DUSK's energies: def2-SVP, grids 3 and 5,
  water, NH3, CH3 and CH2 triplet (UKS): r2SCAN-L <= 1.9e-8 Eh/bohr, BR89 2.7e-10, SCAN-L <= 2.4e-7 (tolerance 3e-7).
  Known limitation (libxc 6.2.2, not DUSK): the SCAN-L / r2SCAN-L energy density is discontinuous. Their kinetic energy
  density, mgga_k_pc07_opt, cuts its switching function to 0 below z = a/40, a cut chosen for PC07's b = 3
  (fab0 ~ 1e-51 there); with PC07-OPT's b = 0.258 fab0(a/40) = 4.6e-5, so F_s jumps by 2.05e-6 and e_xc by 1e-7 - 1e-6
  relative. Grid points crossing that surface inside a difference stencil add jump / step to finite differences
  (fixed density: 1e-8 - 1e-6 Eh/bohr at steps 1e-3 ... 1.25e-4); at step 6.25e-5, where none crosses, the gradient
  agrees to <= 3.3e-9 (BR89 at 5e-4: 7e-11), so the fast test uses that step with the 1e-8 written first. The analytic
  gradient is the derivative of the smooth pieces; energies along a path (scans, line searches) carry the jumps, about
  1e-8 Eh/bohr on average. The gradient costs 0.08-0.16 of one SCF (water SCAN-L grid 5: 0.25 s against 72 s for the 36
  SCFs of a five-point difference). Tests "gradient: laplacian meta-GGA (SCAN-L, r2SCAN-L) gradient equals finite
  differences (RKS, UKS)", "slow-gradient: laplacian meta-GGA SCF gradients against finite differences ...",
  "slow-gradient: laplacian meta-GGA optimisation and finite-difference Hessian (water r2SCAN-L, grid 3)"; the refusal
  cases left test_gradient "unsupported combinations throw" and the O6 case (renamed "opt: COSX, ROHF, double hybrid and a
  host J/K builder are refused by optimize and hessian_fd (R1, R6, R11, R16)"). [z8-laplacian-mgga-grad]
- Relaxed CCSD density of an RHF reference on the closed-shell route (Z1 + Z2; NoSpherA2 `ccsd_density = "relaxed"`):
  `cc()` with `relaxed_density`, a restricted reference, `spin_adapted` (default) and no `triples_density` now runs the
  spin-adapted equations: one reverse pass over a residual at the converged amplitudes with the integrals differentiable
  ((ac|bd) never differentiated as a v^4 array: two o^2 v^2 factors), W from (q t|r s) rows in memory or on disk, then the
  frozen core-active rotations and the Z-vector in spatial orbitals from AO J/K builds (`ccrelax::closed_shell_relaxed_density`),
  no MO integral array. Its estimate (`closed_shell_relaxed_bytes`: 8 (5 o v^3 + 60 o^2 v^2 + 4 o^3 v + 2 o^4) bytes (56 before the review entry above)
  plus a chunk of at most 256 MB, only what cannot go to disk) takes the Y1 rule (refused above twice `memory_mb`, a
  note above once). UHF, relaxed CCSD(T) and `spin_adapted = false` keep the spin-orbital route. Same density as the
  spin-orbital route: <= 2.0e-13 (water def2-SVP, frozen core 0/1, tight convergence), CH3CHO in slow-cc; at the bench's
  default convergence 5.7e-12 (water), 1.2e-10 (CH3CHO), 1.8e-11 (benzene), 6.1e-11 (alanine). Against pyscf 2.15.1's relaxed CCSD density
  (`pyscf.grad.ccsd`, its CPHF refined): water dipole <= 8.1e-11 a.u., Tr(D h) <= 7.7e-10, natural occupations
  <= 1.2e-12, |D_MO| <= 4.6e-12 (frozen core 0/1); CH3CHO dipole <= 5.2e-10, Tr(D h) <= 4.3e-9, occupations <= 4.5e-12,
  |D_MO| <= 9.4e-12; dipole against the field derivative (water def2-SVP, frozen core 0/1) 1.3e-9 a.u. Peak RSS and
  wall, def2-SVP, chemical core frozen, 16 threads, default memory_mb 8000, before (spin-orbital) -> after: water 0.34
  GB, 0.7 s -> 0.05 GB, 0.1 s; CH3CHO 4.96 GB, 24 s -> 0.55 GB, 2.7 s; benzene 43.5 GB, 548 s (memory_mb 45000, refused
  at the default) -> 4.6 GB, 16 s; alanine 54.3 GB, 1196 s (memory_mb 57000) -> 5.8 GB, 34 s (n = 1-3 per point). Against the estimate (CH3CHO 384, benzene 1537,
  alanine 2092 MB): at about half of it as memory_mb the peak is the estimate + 0.15-0.27 GB (CH3CHO 539, benzene 1789,
  alanine 2360 MB; benzene 74 s), at memory_mb = estimate + 0.15-1.7 GB (538, 2734, 3751 MB): the CCSD part keeps
  (ac|bd) in memory there, its budget does not count the relaxed pass (fixed by the review entry above). Tests
  "cc: closed-shell relaxed CCSD density equals the spin-orbital route (frozen core too)", "cc: closed-shell relaxed CCSD
  density equals pyscf's (water, frozen core 0 and 1)", "cc: closed-shell relaxed density that exceeds memory_mb is
  refused before the CC iterations", slow-cc CH3CHO versions; the RHF field-derivative checks (test_cc_relaxed.cpp,
  test_ecp_post.cpp) now run this route. [claude/z1-cc-rhf-relaxed-gamma, claude/z2-cc-rhf-relaxed-route]

## 2026-12-19

- Local CCSD density (NoSpherA2's `-occ` LNO-CCSD) closer to `memory_mb` (V3; heap profiles in
  `$D/logs/v3`). Each cluster's dense (pq|rs) (nc^4) was held through its whole CCSD, the transform from the kept AO
  tensor held nbf^3 nc + nbf^2 nc^2 at once, and bite's integral caches stayed allocated through the cluster loop. Now
  the cluster's (pq|rs) is freed once CCSD has cut its blocks; `MOSource` transforms such blocks in batches of the first
  index (at least 32 columns each); `bite::release_memory()` runs before the cluster loop; and without the kept AO
  tensor a cluster whose dense CCSD does not fit `memory_mb` runs on cc()'s per-block route instead (its blocks one by
  one, (ac|bd) and (ia|bc) on disk when needed; `LocalCorrelationResult::n_block_clusters`). Where the dense route
  still runs the numbers are unchanged (alanine: every printed energy and density sum equal to %.17g); the per-block
  route agrees to rounding (alanine memory_mb 1000: 4e-16). Peak RSS, alanine def2-SVP, frozen core 6, LNO 1e-6,
  8 threads: default 5079 -> 4259 MB, memory_mb 3000 2815 -> 2058, 1000 2396 -> 1861 (per-block route, slower:
  1.060 [1.048, 1.071], n = 5); def2-TZVP at the default 8000: 11897 -> 8597 MB, wall 746 -> 787 s (n = 1, one
  node: its largest clusters now on the per-block route, more integral passes). Wall at the default 1.001 [0.988,
  1.015] (n = 5). Left above 1000: the SCF's stored integrals (195 MB, the caller's), MKL's thread buffers (~300 MB)
  and CCSD's own estimates. Tests "local: cluster
  CCSD on the per-block route equals the dense route (small memory_mb)", "mp2: MOSource's batched transform from its
  AO tensor equals the one-pass transform". Review: def2-TZVP default, n = 3 alternating on one shared node: wall 720 / 654 / 678 -> 774 / 735 / 708 s (1.08), all in t_post_mo_eri (+40 to +66 s, the per-block clusters' extra integral passes), peak 12.1 -> 8.6-8.8 GB: the price of staying near memory_mb 8000 where the dense route took 12 GB; at memory_mb 20000 (no cluster on blocks) 751 -> 770 s (n = 1). One pass for the per-block (ka|jb) and singles blocks instead of four gave 0.98 (n = 2, noise) and was reverted. [v3-local-cluster-memory]
- Unrelaxed DF-CCSD density (Z4): `DFCorrelationOptions::density` (with `ccsd`, not with `triples`) gives
  `DFCorrelationResult::D` (AO alpha/beta, HF occupations and frozen core as `CCResult::D`) and `iterations_lambda`: the
  Lambda equations and dL/df on the fitted integrals, RHF (spin-adapted solver) and, with `open_shell`, UHF (spin-orbital
  solver, whose Lambda/density pass is now shared with `cc()`'s instead of copied). Energies are unchanged (bit-identical
  with and without the density). Against pyscf 2.15.1 `dfccsd.RCCSD` / `dfuccsd.UCCSD` `make_rdm1` with
  data/basis/def2-svp-rifit.gbs (water nfc 0/1, NH3, UHF NH3+ def2-SVP): natural occupations <= 1.3e-12, dipole
  <= 2.2e-11, Tr(D h) <= 8.3e-10, |gamma_MO| (water) <= 3.9e-11, energies <= 4.7e-12. No (T), MP2 or orbital-relaxed
  fitted density (refused with a message). Memory: the n^4 fitted (pq|rs) is still built, so no saving over `cc` (see
  user guide s.8), and there is no disk route: an up-front estimate (alanine def2-TZVP 42.7 GB, 45.1 GB measured) is
  refused above twice `memory_mb` with the memory_mb it needs (the relaxed-CC rule, Y1), a note between once and twice
  (test "cc: fitted CCSD density refused above twice memory_mb, runs between once and twice (RHF water, UHF water+)";
  at the default 8000 MB the alanine TZVP case is refused). `dusk_post` variant `df`. Tests: "cc: fitted CCSD unrelaxed density equals pyscf's dfccsd make_rdm1
  (RHF water, frozen core 0 and 1; NH3)", "cc: fitted CCSD unrelaxed density of a UHF reference equals pyscf's dfuccsd
  make_rdm1 (NH3+)", "cc: fitted CCSD density refusals" (tests/test_df_cc_density.cpp, refs tools/gen_df_ccsd_density_refs.py).
  NoSpherA2 needs a patch to use it (`ccsd_backend = "df"` / `df-ccsd`; series in the run's logs/z4). [z4-df-ccsd-density]
- `hessian_analytic` (and `dusk_cli freq_method=analytic`) now covers meta-GGAs of tau (tested: TPSS, r2SCAN, M06-L,
  and with RI-JK the range-separated M11; SCAN and others by the same code), restricted and unrestricted; they were
  refused before (V9). The XC second
  derivatives at fixed density (`dft::XC::hessian` / `hessian_unrestricted`) gain the tau terms (libxc's
  v2rhotau, v2sigmatau, v2tau2 and the AO derivatives GGA already uses); the grid stays fixed as for GGA. Against
  pyscf 2.15.1 `hessian.rks` / `uks` on DUSK's grid of level 5: water, NH3 TPSS and r2SCAN, water M06-L, CH2 triplet
  UKS TPSS, r2SCAN, M06-L <= 1.9e-9 hartree/bohr^2, M11 with RI-JK (`df.hessian`, DUSK's short-range fit) water
  and CH2 triplet <= 3.7e-9; grid 3 <= 3.2e-10. Against 5-point differences of DUSK's own
  gradients (grid response, grid 5): frequencies within 0.014 cm^-1 (TPSS) and 0.28 cm^-1 (r2SCAN, grid-sensitive).
  Alanine/def2-SVP TPSS with RI-J, grid 5, 16 threads: RKS 496 s against 1452 s for `hessian_fd` (frequencies within
  0.17 cm^-1; 85 % of it the coupled-perturbed equations, one meta-GGA kernel pass per trial), UKS cation 1147 s against 2916 s (0.36 cm^-1). Laplacian meta-GGAs (SCAN-L, r2SCAN-L) stay refused. M11 with an auxiliary basis, refused in V8 (entry below), is now covered: it left the refusal list of "hessian: analytic Hessian, what is refused and the options" (wB97X-V and COSX stay). Review: finite differences of pyscf's gradients on a grid frozen in space match the references at element level (<= 3.9e-7: TPSS UKS, M11 RI-JK, r2SCAN; `tools/check_hessian_frozen_grid.py`), so pyscf's meta-GGA Hessian is complete and not an approximation shared with DUSK. Tests "hessian: analytic meta-GGA Hessian against pyscf
  (TPSS, r2SCAN)", "hessian: analytic UKS meta-GGA Hessian against pyscf (CH2 triplet: TPSS, r2SCAN)", "slow-hessian:
  analytic meta-GGA Hessians against pyscf at grid level 5 (TPSS, r2SCAN, M06-L; water, NH3, CH2 triplet) and finite
  differences", "slow-hessian: analytic RI-JK Hessian of a range-separated meta-GGA hybrid against pyscf (M11;
  restricted, unrestricted)", TPSS in "hessian: unrestricted analytic Hessian of a closed shell equals the restricted
  one" (2.9e-13), the laplacian refusals in "hessian: analytic Hessian, what is refused and the options". Finding: the
  fixed-grid error of analytic frequencies comes from the pruned angular grids near the nuclei (levels 1-4 use the
  same 50- and 110-point rules there, so level 4 is no better than 3; CH2 triplet TPSS/STO-3G 16.4 / 17.2 / 0.002
  cm^-1 from `fd` at levels 3 / 4 / 5, 0.6 / 0.6 with pruning switched off; docs/hessian-analytic.md stage 10).
  [v9-hessian-meta-gga]
- A background `save_eri` write whose builder is destroyed before `SCF::run` collects it (FockModel reset, exception path, direct
  `StoredJK` use) no longer loses its error (Z5): the destructor collects its own entry, never throws, removes the target and its
  `.tmp` (no truncated file stays behind) and prints "dusk: warning: integral file ... not written: ..." on stderr (verbosity >= 0);
  no pending entry outlives its builder. Normal collection by `SCF::run` is unchanged. An older file at the target is removed too: bite's reader would reject a file of another basis, geometry, omega or threshold (header fingerprint + checksum), so the removal is not needed for safety, only conservative (the state after a failed write/rename is unknown, the next run recomputes and rewrites). Test: "jk: a background integral save
  whose builder goes first reports its error and leaves no pending entry".
- Analytic Hessian in point charges (Y8): `hessian_analytic` no longer refuses `point_charges` with a non-zero strength
  (RHF / UHF / RKS / UKS, exact integrals and RI). The charges are held fixed in space: no derivatives with respect to their
  positions, and the Hessian is not translationally invariant. New virtual `Perturbation::nuclear_hessian` (default
  false: refused as before); `electric_field`, one-electron and callback terms and `Options::solvent` stay refused (BITE
  has no second derivative of the dipole integrals, docs/hessian-analytic.md request 4). Against five-point differences
  of DUSK's gradients with the charges (pyscf 2.15.1 has no QM/MM Hessian): water and NH3 in 2-20 charges, RHF and PBE
  (grid 5, the charges' part), CH2 triplet UKS PBE, def2-SVP: <= 7.2e-8 hartree/bohr^2 at h = 2e-3. `dusk_cli task=freq`
  with point charges stays refused (R14). Tests "hessian: analytic Hessian with point charges against finite differences
  (RHF water, UHF CH2 triplet); fields refused", "slow-hessian: analytic Hessians in 2-20 point charges against 5-point
  differences of DUSK's gradients ...". [y8-hessian-point-charges]
  Review: the chain's anchor, DUSK's gradient in point charges, agrees with pyscf `qmmm.mm_charge` to 2.9e-9 Eh/bohr
  (water RHF/def2-SVP in the five test charges; one-off check); a charge 0.5 Angstrom from an H atom, exact and RI-JK,
  is within 2.6e-7 of 5-point differences (test "hessian: analytic Hessian with a point charge 0.5 Angstrom from an atom
  ..."); the charges' dF/dR is no longer held through the two-electron stage (`nuclear_hessian` with an empty H or hx).

- COSX frequencies by finite differences (Y7): `hessian_fd` / `hessian_fd_scf` and `dusk_cli task=freq` (freq_method=fd)
  take `jk = COSX` with `cosx_overlap_fit = false` (central differences of the analytic COSX gradient; the grid moves with
  the atoms and the gradient carries its response). Still refused, before any SCF: the overlap fit (new message
  "hessian_fd: COSX with the overlap fit ... set cosx_overlap_fit = false"; `dusk_cli`: "task=freq with jk=cosx needs
  cosx_overlap_fit=false") and the analytic Hessian (`hessian_analytic`, `freq_method=analytic`). COSX grid level 1 now
  warns in `dusk_cli task=opt/freq` (stderr) and in `optimize_scf` / `hessian_fd_scf` at verbosity >= 1. B3LYP def2-SVP
  at level 2 against exact-K differences: water, NH3 <= 0.12 cm^-1, alanine <= 1.5 cm^-1 above 300 cm^-1 (3.8 on its
  lowest torsion), asymmetry 3e-7 as exact K; alanine 1456 s against 361 s exact-K FD (docs/cosx.md "Frequencies").
  Tests: "cosx: finite-difference frequencies (fit off) agree with exact exchange within the COSX error", "slow-cosx:
  finite-difference frequencies, water B3LYP and CH3 UHF at levels 2 and 3, step study", "cosx: refusals: gradient and
  finite-difference Hessian with the overlap fit (default), analytic Hessian" (tests/test_cosx_gradient.cpp); "cli:
  jk=cosx task=freq without the overlap fit gives dusk::hessian_fd's frequencies; cosx_grid=1 warns", "cli: jk=cosx
  refuses gradient, task=opt and task=freq with the overlap fit, and freq_method=analytic ..." (tests/test_cli.cpp).
  [y7-cosx-fd-freq]
- RI-MP2 energy and relaxed density (Z3): `MP2Options::aux_basis` makes `mp2` fit every MP2 integral (amplitudes and
  Lagrangian; Z-vector with the exact J/K of the exact-integral SCF), RHF and UHF, frozen core; ROHF refused; refused
  above 2 x `memory_mb` of its estimate. Equals pyscf's dfmp2_native / dfump2_native relaxed density within 5e-9 per AO
  element (water, NH3, NH2, alanine def2-SVP / def2-svp-rifit). User guide section 8, "RI-MP2 with the relaxed density".
  For NoSpherA2 `ri-mp2` / `df-mp2` (it still refuses them; patch proposal in the run's delivery, `df-basis` required). Tests: test_mp2 "mp2: RI-MP2
  relaxed density is the field derivative of the RI-MP2 energy (RHF, UHF, both with frozen core)", "mp2: RI-MP2 relaxed density and
  energy equal pyscf's DF-MP2 (water and NH3 RHF, NH2 UHF, frozen core)", "mp2: RI-MP2 refuses an ROHF reference and a
  memory_mb far below its estimate", "mp2: RI-MP2 refuses an RI or COSX reference (its Z-vector needs the exact-integral
  SCF)", "slow-mp2: RI-MP2 relaxed density of alanine def2-SVP (frozen core) equals pyscf's
  DF-MP2". [claude/z3-ri-mp2-relaxed]
- Documentation pass over the run's features (Y4, docs only, no test): README feature list, "What is supported" table and a corrected
  "Not supported" list (gradients, optimisation, Hessians, solvent and X2C are supported); user guide section 3 gets the compact support table,
  the NoSpherA2 solver options (`second_order_start`, `trah_refine_steps`, `warm_start_*`, `check_hessian`, `full_rebuild_drop`,
  `gradient_norm`, `commutator_ao`, `density_rms/max`), the memory rules in short (documented overhead, relaxed-CC refusal only above
  2 x `memory_mb`, `MKL_DISABLE_FAST_MM`) and the grid advice for Hessians (level 5); the gradient table lists PCM, X2C and COSX
  without the fit; `conventions.md` and `HANDOVER.md` lose their statements that Hessians, X2C gradients, the shared library and
  `find_package(dusk)` do not exist. Checked by: `verify.sh quick` (build and unit tests unchanged).
- RI with `Options::ri_single_precision` (float B tensor) is bit-reproducible run to run at any thread count (Y6): J
  merged per-thread partial sums under `omp critical` in arrival order (alanine HF, 16 threads: 10 distinct energies in
  10 runs); now fixed row blocks summed in a fixed order, so J is also the same for every thread count. Opt-in
  `ri_mixed_precision` (single-precision K) was already reproducible for a fixed thread count; 20 runs at 16 threads of
  RI-HF, RI-PBE0, UKS, TDA and the float-B cases give one result each in configs A and B (docs/performance-rijk.md).
  Different thread counts still differ in the last bits of K (double and float, as before). Double path unchanged.
  `dusk_cli` accepts `ri_mixed_precision`. Test "jk: RI with single-precision B / mixed-precision K is bit-identical
  over repeated builds at several threads". [y6-ri-float-determinism]

- Hessian eigenvalue check reports an unconverged stop (W1): `Result::hessian_eigenvalue_converged` (JSON key
  `hessian_eigenvalue_converged`, appended `int dusk_result.hessian_eigenvalue_converged`, python mirror) is false only when the
  Davidson behind `lowest_hessian_eigenvalue` stopped at its product cap (60 post-run, 40 stability) with a residual above
  1e-5, and a verbosity-1 run prints a warning; the value is then only an upper bound. It is true when no check ran (first-order solver, checks off; value NaN).
  A result struct of the previous size is neither written past nor overrun (tested in "capi: a dusk_options of the previous size ..."). Values themselves are unchanged. Test:
  "convergence: the Hessian eigenvalue check reports an unconverged stop" (cap forced by the test-only environment variable `DUSK_HESSIAN_CHECK_PRODUCTS`;
  the python ctest `python` runs `check_layout()` first, also when it then skips for want of a shared library), "capi: ..." second-order case.
- `Options::eri_file` (NoSpherA2 `save_eri`): stored integrals computed by an SCF are written to the file on a
  background thread while the SCF iterates, instead of before its first iteration (Y2). The file is byte for byte the
  one written before (bite's `<path>.tmp` + rename), complete when `SCF::run` returns, and a write error still leaves
  `run()` as the same `std::runtime_error`; the tensor is streamed from memory, no copy. NoSpherA2 XCW P1 with
  `save_eri` (2.8 GB file): first run 25.3 -> 23.0 s, 0.911 [0.876, 0.948] (docs/performance.md). Test "jk: stored
  integrals saved in the background equal the synchronous file and are read back". [y2-xcw-eri-save]

- Lower peak memory of the CCSD amplitude iterations (V2), so NoSpherA2's -occ CCSD / CCSD(T) / LNO-CCSD density
  runs stay closer to `memory_mb`. Every iteration recorded the whole residual on the tape and kept all its
  intermediates until the next one. Now the residual's structure is planned once (`Tape::begin_plan`) and each
  iteration is a pass that gives every intermediate back after its last read: without density nothing is recorded,
  with density only what the Lambda/density backward pass reads is kept (no extra residual evaluation). The pool cap
  also counts the intermediates a pass holds at once. Sums take over a term's buffer when it is read for the last time,
  and a sum's backward step its gradient's, instead of copying. Energies and densities are bit-identical (density dumps
  byte-equal). Peak RSS, def2-SVP, 8 threads, integration aece045 -> V2: benzene CCSD(T)+density at memory_mb 1600
  2756 -> 2483 MB, default 3483 -> 3098, CCSD(T) without density at 1600 2755 -> 2068; alanine density at 1600
  2204 -> 1679, 3000 3569 -> 3172, default 4937 -> 4331; local CCSD density of alanine (NoSpherA2 -occ) 5359 -> 5241
  at the default, 2665 -> 2390 at memory_mb 1000. Wall (ab, n = 5, new/old): benzene and alanine CCSD(T)+density at
  memory_mb 1600 1.02 [0.99, 1.05] and 1.00 [0.96, 1.04], alanine at the default 0.96 [0.94, 0.98]. Closed-shell (also local and DF) and spin-blocked UHF CC; the
  spin-orbital route is unchanged. Tests "cc: amplitudes without recording equal the recorded iterations (energy,
  density; closed and open shell)" and "cc: a tape pass gives intermediates back after their last read and computes
  what recording computes" (tests/test_tape.cpp). [v2-cc-iteration-tape]
- `hessian_analytic` (and `dusk_cli freq_method=analytic`) now covers range-separated hybrids (wB97X, CAM-B3LYP, ...)
  with density fitting (`jk = RI` / `aux_basis`), restricted and unrestricted; this was refused before. The short-
  range exchange is differentiated as the SCF fits it (erfc(omega r)/r in the three-index integrals and in the
  metric), the exact second derivative of the fitted energy. Against pyscf 2.15.1 `df.hessian` (made to fit the same
  way, grid level 3): water, NH3 wB97X, water CAM-B3LYP, CH2 triplet UKS wB97X / CAM-B3LYP <= 2.9e-9 hartree/bohr^2;
  H_RI - H_exact against DUSK's finite differences <= 1.6e-7. Alanine def2-SVP wB97X (16 threads): RKS 40.5 s against
  109.7 s for `hessian_fd`, UKS cation 156 s against 274 s. A short-range fitting metric with dropped directions is
  refused. Tests "hessian: analytic RI-JK Hessian of range-separated hybrids against pyscf (wB97X, CAM-B3LYP;
  restricted, unrestricted)", "hessian: analytic Hessian of a range-separated hybrid with RI-K against finite
  differences (restricted, unrestricted)", and (review, independent of pyscf) "slow-hessian: RI-K range-separated
  Hessians against 5-point differences of DUSK's gradients (water, CH2 triplet; step study; grid 3 and 5)":
  H_RI - H_exact within 1.5e-7 (grid 3) / 2.7e-9 (grid 5) at every step. wB97X-V, M11 and COSX stay refused with an
  auxiliary basis ("hessian: analytic Hessian, what is refused and the options"). Analytic frequencies hold the grid
  fixed: alanine wB97X differs from `hessian_fd` by 4.8 / 5.7 / 0.14 cm^-1 at grid 3 / 4 / 5 (RI and exact integrals
  alike), so `dusk_cli`'s advice for analytic frequencies is now grid 5 (was 4 or 5). [v8-hessian-rsh-ri]
- Orbital-relaxed CC density (`CCOptions::relaxed_density`, NoSpherA2 `ccsd_density = "relaxed"`) (Y1): no more dense
  (2 nmo)^4 arrays in the relaxed part (the symmetrised two-particle derivative and <tq||rs> are built a few indices at
  a time), and a job whose memory estimate exceeds twice `memory_mb` throws `std::runtime_error` before any integral, naming the
  `memory_mb` it needs, instead of ending in bad_alloc / an OOM kill after the whole CC run; between once and twice
  `memory_mb` it runs with a note (NoSpherA2 passes half of the available memory, so it refuses only estimates above the
  whole memory, which the old route, peak 1.2-1.7 times the new one, could not run either). The tape pool takes only what
  `memory_mb` leaves above the estimate. Estimate against peak RSS at memory_mb = estimate / half of it (MB, def2-SVP,
  core frozen, 16 threads): water CCSD 169: 315 / 324, CCSD(T) 186: 338 / 327; CH3CHO CCSD 4255: 4534 / 4529, CCSD(T)
  4912: 5172 / 4692; allyl UHF CCSD 5782: 6130 / 6127, CCSD(T) 6609: 6834 / 6414; benzene CCSD 43518: 43217; alanine CCSD 55462:
  54217, so the peak stays within the estimate plus the ~0.33 GB process overhead (before: CH3CHO CCSD(T) 406 MB, allyl 642 MB
  over it, the (T) buffers were not counted; benzene 5.5 GB over, the pool). At half the estimate the (T) part runs on one
  thread (CH3CHO 272 s instead of 96 s), and at memory_mb = estimate the pool is off: alanine 1174 s (730 s with the 9.6
  GB pool of the earlier rule at memory_mb 55500, 1173 s before Y1), benzene 504 s (428 s); above the estimate the pool
  gets half the difference (NoSpherA2 on a 171 GB AKL node: memory_mb about 85 GB, 15 GB of pool for alanine). D_relaxed against the code before Y1: <= 2.2e-16 for CH3CHO CCSD and CCSD(T), allyl
  UHF CCSD and CCSD(T) with and without frozen core, water CCSD(T); 1 against 16 threads differs by <= 3.2e-16, as before Y1
  (also the unrelaxed density). Earlier measurement, peak RSS, def2-SVP, chemical
  core frozen, 16 threads (`dusk_post ... cc <nfc> new r`, flag new in Y1): CH3CHO CCSD 7.8 -> 5.0 GB, CCSD(T) 8.5 -> 6.9
  GB; benzene CCSD 74.0 -> 45.2 GB (memory_mb 40000; estimate 43.5 GB), alanine CCSD 90.6 -> 57.4 GB (memory_mb 55500 =
  the estimate; 32000: refused after the SCF, naming 55462); water unchanged
  (0.34 GB, process overhead). Wall the same or lower (CH3CHO 30.7 -> 27.7 s, interleaved on one node; alanine 1173 -> 730 s on
  one node; benzene density step 111 -> 43 s). Measured before the V2 merge. D_relaxed unchanged (<= 2.2e-16, water and CH3CHO, CCSD and CCSD(T)). Still the spin-orbital equations:
  benzene needs about 44 GB; the closed-shell route is planned in docs/TODO.md. Tests "cc: relaxed density that exceeds
  memory_mb is refused before the CC iterations" (both sides of the threshold) and "cc: relaxed density built one q at a
  time equals the one-chunk build" (tests/test_cc_relaxed.cpp); the relaxed field-derivative tests (also slow-cc) cover
  the density; NoSpherA2's CcsdDensity.LocalAndRelaxedCcsdDensities runs the relaxed path. [y1-relaxed-cc-density]
- Config B (GCC + OpenBLAS, BITE built with `BITE_BLAS=NONE`): RI-JK setup no longer runs BITE's scalar fallback for the
  metric product of the B tensor. `RIBuilder` takes the three-index integrals and the Cholesky/eigen choice from BITE
  and forms X = L^-T (LAPACK dpotrf + dtrtri, sequential) and B = (mu nu|P) X (sequential dtrmm, or dgemm on the eigen
  path, per fixed block of nonzero rows, OpenMP over the blocks) with DUSK's BLAS. The B tensor of sucrose def2-SVP
  takes 1.7 s instead of 16 s at 8 threads. Ratio B/A, same node, n = 5: sucrose RI-HF 2.78 -> 1.07, sucrose RI-PBE
  2.47 -> 1.32, alanine RI-HF 1.72 -> 1.30. Config A (MKL) runs the same calls as before, with bit-identical energies.
  Config B energies change by the rounding of B only (sucrose RI-HF, tight convergence: 1.4e-10 Eh of 1290 Eh; before
  the change B and A already differed by 1.2e-10). Profile and tables: docs/performance.md, V10. Test "jk: RI B tensor
  equals bite's b_tensor_pairs, screened rows zero, 1 and 4 threads bit-identical" and, for the eigen-pseudo-inverse path
  (aux basis of two H atoms 5e-5 A apart, condition ~1e12), "jk: RI B tensor of an ill-conditioned auxiliary basis equals
  bite's b_tensor_pairs". The switch DUSK_BITE_NO_BLAS is set by CMake only when BITE's BLAS is NONE (a consumer with
  MKL, e.g. NoSpherA2, takes the unchanged path). The 1e-10 Eh shift is a config-B-only difference. [v10-cfgb-rik]
- X2C gradients: `SCF::gradient`, `optimize` and `hessian_fd` (and `dusk_cli` gradient / opt / freq) work with
  `Relativity::X2C` (V6); they threw before. The X2C correction h_X2C - T - V of the one-electron Hamiltonian is
  differentiated by central differences (step 1e-2 bohr; 6 natom rebuilds of the decoupling, one per thread), the rest
  analytically, since BITE has no `pnucp` derivative. Against pyscf's analytic sfx2c1e gradient <= 1.5e-8 Eh/bohr (HF
  and PBE: HBr def2-SVP, HI DZP-DKH, CH3I DZP-DKH; HI+ UHF), against four-point differences of the X2C energy
  <= 1.7e-7; HBr optimisation ends 8e-6 bohr / 4e-11 Eh from pyscf's minimum, its FD force constant within 3.2e-6
  Eh/bohr^2 of pyscf's. Step study and cost in docs/x2c.md (iodobenzene: the X2C term 0.7 s at 16 threads against an SCF
  of 1.0 s). `hessian_analytic` still refuses X2C. Tests "x2c: gradient against pyscf and finite differences of the
  energy (HBr HF, def2-SVP)", "x2c: optimisation reaches pyscf's minimum (HBr HF/def2-SVP)", "slow-x2c: gradient against
  pyscf and finite differences (...)", "slow-x2c: gradient step study ...", "slow-x2c: finite-difference Hessian at
  pyscf's minimum (HBr HF/def2-SVP); the analytic Hessian is refused" (tests/test_x2c.cpp). [v6-x2c-gradient]
- X2C gradient term with `Options::threads` = 1 (or a memory_mb that fits one build): BLAS now follows the thread
  count there; it used the global count before, so a 1-thread run differed from the multi-thread one by 9e-10 Eh/bohr
  on iodobenzene. Test "slow-x2c: the gradient's X2C term of iodobenzene (DZP-DKH) is the same bits for 1 and 16
  threads"; RI, C-PCM and bent-CH3I coverage in tests "x2c: gradient with RI and with C-PCM ...", "x2c: the gradient's
  X2C term is reproducible ...", "slow-x2c: gradient of bent CH3I ..." (docs/x2c.md, "Review"). [v6-x2c-gradient review]

- Tests only (V4, no code change): the remaining "U" cells of the combination table in user-guide s.3 are now tests or
  documented decisions. TDDFT with an electric field and point charges (water HF and PBE, TDA and RPA) agrees with pyscf
  (field and charges in hcore) to 1.9e-10 Eh; TDDFT with `ri_mixed_precision` equals the double-precision excitation energies
  to 9e-11 Eh; MP2 and CCSD on a `set_jk_builder` reference equal the run without it (a host K scaled by 0.9 changes them by
  0.89 Eh, so the hook is in effect); COSX with VV10 (wB97X-V) shows the exact-K VV10 term and a COSX error as without VV10
  (1.5e-8 against 1.2e-8 Eh at level 2); `dusk_cli` with an ECP (`ecp = auto`) and with VV10 equals the C++ API in energy
  and gradient. Tests "tddft: field and point charges ...", "tddft: ri_mixed_precision ...", "mp2: MP2 and CCSD on a
  reference made with set_jk_builder ...", "cosx: wB97X-V (VV10) with COSX exchange ..." (tests/test_combo.cpp), "cli: an ECP ...
  and VV10 ..." (tests/test_cli.cpp); references tools/gen_combo_refs.py tdf -> tests/ref/combo_v4_td.inc. [v4-combo-tests-3]
- The SCF's memory plan (`memory_mb`) now counts two parts that sat on top of it (V5 inventory, docs/user-guide.md
  "Memory of the SCF"): integral-direct J/K keeps at most 4 chunk buffers a thread (before: up to 3/4 of `memory_mb`,
  planned as 0 next to the XC share), and the XC object takes its work scratch (each thread's block scratch, kept by
  the thread, and the response kernel; `work` in the verbosity 2 line) out of its share before the AO cache. Peak RSS,
  alanine def2-TZVP, 16 threads, at `memory_mb` 300 / 1000: B3LYP integral-direct 619 -> 432 / 1156 -> 1100 MB, UKS
  B3LYP integral-direct 848 -> 598 / 1318 -> 1251, PBE RI 433 -> 419 / 918 -> 802; unchanged at 4000 and the default;
  energies bit-identical, default-size runs as fast (`ab.sh` n = 5). What stays on top is documented (largest: MKL's
  fast memory manager, 70-240 MB at 16 threads, `MKL_DISABLE_FAST_MM=1`); `verbosity` 2 prints the resident memory at
  the end of `run()`. Test "jk: the SCF memory plan counts the XC work scratch and the integral-direct buffers;
  energies do not change". [v5-scf-memory-inventory]
- NoSpherA2's confirmation iteration (`Options::confirm_convergence`) keeps the last iteration's J/K (and a full Vxc)
  when that was a full double-precision build of the same density (always after second-order steps; SOSCF; RI-K from
  the orbitals) instead of building them again; the terms are evaluated again and the build is still counted in
  `Result::fock_builds`. One J/K build fewer per SCF run: XCW at a realistic size (P1 fixture, def2-SVP, 6 lambdas)
  0.94 [0.90, 0.99] with RI-JK, 0.96 [0.90, 1.04] with stored integrals (J/K builds 66 -> 60). Runs without confirm_convergence are unchanged (bit-identical); with it and RI the confirmation's
  J/K now come from the orbitals instead of the factored density (equal to rounding). Profile of that XCW case and
  NoSpherA2 proposals (trah_refine_steps 2: 0.86-0.89 there; integral file; hessian_df_basis): docs/performance.md, V1.
  Test "jk: the confirmation iteration keeps the full J/K build of its density (one J/K call fewer)". [v1-xcw-realistic]
- Lower peak memory of the CC Lambda equations and density (U12), so NoSpherA2's ccsd_density and LNO-CCSD density
  (-occ) runs stay closer to `memory_mb`. `Tape::backward` used to keep the gradient of every intermediate until the
  next backward pass. Now it gives each one back as soon as the operation that made it has been processed. Before the
  Lambda iterations, the closed-shell (also local) and spin-blocked CC also give back the forward values that no
  backward step reads (`Tape::release_unread_values`). Densities are bit-identical (all elements, %.17g). Peak RSS,
  def2-SVP CCSD + density, 8 threads, before -> after: benzene 3821 -> 2843 MB at memory_mb 1600, 3798 -> 2968 at
  3000, 3981 -> 3449 at the default; alanine 3548 -> 2202 at 1600, 4965 -> 3646 at 3000, 5172 -> 4885 at the default
  (there the tape pool's free buffers, 2.5 GB under its cap, dominate); local CCSD density of alanine (frozen core 6,
  LNO 1e-6, NoSpherA2 -occ) 5920 -> 5363 MB at the default, 3281 -> 2699 at memory_mb 1000. The peak is now in the
  CCSD iterations: a run without density peaks within 5 MB of these. Tests "cc: backward keeps only the leaves'
  gradients, and they match finite differences" and "cc: release_unread_values keeps the gradients and stops
  recording" (tests/test_tape.cpp), plus the cc and local density tests. [u12-tape-backward-memory]
- Faster local CCSD density (NoSpherA2's `-occ`; U5 profile in docs/performance.md): the CC amplitude and Lambda
  solvers' DIIS (overlaps, extrapolation) and their element loops run on the threads instead of one, the DIIS history
  takes its vectors without a copy, and `transform_eri` no longer zero-fills its quarter-step intermediates. Results
  bit-identical (every sum keeps its serial order; energies and densities %.17g equal for water dimer, alanine and
  C6H14 def2-SVP). Alanine def2-SVP LNO-CCSD density, 8 threads: 181 -> 151 s (cc_amplitudes + cc_lambda 32 -> 9.5 s,
  transform 16.6 -> 8.2 s), C6H14 232 -> 213 s; canonical CC and MP2 on the AO route get the same solver and transform
  changes. Test "cc: DIIS steps of long vectors are the same on one thread, on several and on disk"
  (tests/test_cc_closed_shell.cpp); slow-local and slow-cc pass. [u5-local-ccsd-profile]
- Second-order SCF (TRAH) with DFT: fewer response builds, and a correct `Result::lowest_hessian_eigenvalue` (U10).
  (1) With an XC functional and no perturbation response the preconditioner is the diagonal: the CG refinement on the
  memory of earlier J/K + XC products (stale, the kernel depends on the density) cost Davidson products. (2) The
  saddle check after a converged second-order run started its Davidson from 1e-2 noise per rotation (norm 0.48 on
  alanine) and stopped unconverged at 60 products, reporting e.g. 4.0 where stability_check finds 0.40 (PBE alanine);
  now noise of norm 1e-2 as in the stability analysis, converged in ~11-15 products to the same value. (3) Meta-GGA
  Hessian products form the density change on the grid from the trial vector's orbital factors (`XC::response(...,
  Co, Y)`, 4 np x nb x 2 nocc instead of x nb). Alanine def2-SVP RI `second_order=on` from SAD, all response builds of
  the run: r2SCAN 101 -> 35, PBE 110 -> 39; energies within 1e-10 of before (path changes only). HF, DIIS runs and runs
  with a perturbation response (NoSpherA2 XCW) keep their path. Tests "solver: second-order DFT without perturbations
  takes the diagonal preconditioner and reaches the DIIS energy", "slow-solver: second-order meta-GGA and GGA on alanine
  reach the DIIS energy with fewer response products" (eigenvalue against stability_check), "dft: meta-GGA XC response
  from orbital factors equals the response of their density change"; the finite-field SCFs of the relaxed-dipole tddft
  checks are converged to 1e-11 (they sat at the 1e-7 tolerance through SCF noise). [u10-trah-dft-cost]
- Analytic Hessian frees the SCF's XC AO cache while it runs when the cache crowds `memory_mb` (U9 review): when
  what the SCF object keeps, cache included, leaves less than 1/4 of `memory_mb`, `hessian_analytic` switches the cache
  off (`dft::XC::suspend_ao_cache`; the response products evaluate the AO values per call, the next SCF call fills it
  again) and computes its work budget without it. Alanine/def2-TZVP PBE, 16 threads, peak resident memory at
  `memory_mb` 1000 / 4000: 1.31 / 3.52 GB (was 1.62 / 4.26), Hessian 151 / 121 s, frequencies bit-identical. At 300
  the cache is empty and the peak stays 0.95 GB (0.14 GB above `memory_mb` + 0.5 GB): the RKS SCF object's
  uncounted ~0.3 GB and BITE's per-thread scratch in the four-index second derivatives, not the cache
  (docs/hessian-analytic.md, stage 5). Tests "dft: AO cache and thread count do not change E_xc, Vxc or the
  response" (suspended and refilled cache) and "hessian: analytic Hessian, what is refused and the options" (now
  also UHF / UKS with VV10, C-PCM, COSX and RI short-range exchange). [u9-uhf-analytic-hessian]
- Analytic Hessian for unrestricted references (U9): `dusk::hessian_analytic` and `dusk_cli freq_method=analytic` now
  take UHF (exact integrals and RI-JK) and UKS (LDA, GGA, hybrids; the grid held fixed as for RKS) and return the same
  `HessianResult`. Against pyscf 2.15.1 `hessian.uhf` / `df.hessian.uhf` (auxbasis_response = 2): NH2, CH2 triplet,
  CH3, allyl def2-SVP <= 1.0e-9 hartree/bohr^2; UKS PBE (CH2 triplet, NH2) and B3LYP (CH2 triplet) against
  `hessian.uks` on DUSK's level-3 grid (pyscf's points of weight < 1e-15 removed, as DUSK drops them) <= 7e-10; CH2
  triplet against DUSK's finite-difference Hessian 5.2e-7 (exact and RI). Alanine cation UHF/def2-SVP, 16 threads: 43 s
  against 137 s for the 79 gradients (RI-JK 55 s against 69 s), frequencies within 0.004 cm^-1. ROHF / ROKS stay
  refused (`reference=rohf` ends `freq_method=analytic` with exit code 2; `reference=uhf` now runs). NO was dropped from
  the planned test set: pyscf's UHF did not converge along geomeTRIC's path. Tests "hessian: analytic UHF Hessian
  against pyscf (NH2, CH2 triplet, CH3, allyl; exact and RI)", "hessian: analytic UKS Hessian against pyscf (PBE: CH2
  triplet, NH2; B3LYP: CH2 triplet)", "hessian: analytic and finite-difference UHF Hessians agree (CH2 triplet; exact
  and RI)", "hessian: unrestricted analytic Hessian of a closed shell equals the restricted one (HF, PBE, B3LYP,
  wB97X; RI; ECP)" (<= 7.6e-13), "slow-hessian: analytic UKS PBE Hessians at grid level 5 against pyscf and finite
  differences (CH2 triplet, NH2)" (FD with grid response 6.6e-7); references from `tools/gen_hessian_refs.py`. [u9-uhf-analytic-hessian]
- Analytic Hessian honours `memory_mb` (U11, F7 review): the 3N coupled-perturbed right-hand sides go through the
  response products in batches that fit 1/4 of `memory_mb` (`HessianAnalyticOptions::cphf_batch` sets the size), the
  per-thread derivative Fock and XC accumulators and BITE's pair views of the four-index second derivatives
  (`ExecOptions::buffer_bytes`, before the 4 GiB default) are bounded by 3/4 of what `memory_mb` leaves beside the
  SCF object's own memory, and free heap pages go back to the system after every part and CPHF batch. Alanine/def2-TZVP, 16
  threads, peak resident memory (whole process) at `memory_mb` 300 / 1000 / 4000: HF 0.66-0.70 / 1.42 / 3.45 GB (before 1.40 / 2.11 / 3.62), PBE 0.98 / 1.62 / 4.26 GB (before 1.47 / 2.14 at 300 / 1000; the RKS SCF alone holds 0.67 / 0.93 GB there, so PBE stays 0.1-0.2 GB above `memory_mb` + 0.5 GB); wall time 1-15 % longer, PBE at 300 41 %. The batched Hessian equals the unbatched one to rounding (water HF / PBE:
  2.8e-16 / 1.0e-14). `verbosity = 1` prints the resident memory of every part. The refusals that hessian_analytic shares
  with SCF::gradient (ROHF, COSX, X2C, double hybrids, host J/K) now say "analytic Hessian" instead of "gradient". Test
  "hessian: analytic CPHF in batches (memory_mb) gives the unbatched Hessian; refusals name the Hessian".
  [u9-uhf-analytic-hessian]
- More feature-combination tests (U7, tests only, no code change): X2C with RI-JK, wB97X-V, an electric field and COSX, C-PCM
  with COSX and with VV10, a double hybrid with COSX in the SCF part (supported), opt and finite-difference Hessian with VV10
  and with `ri_mixed_precision`, a finite-difference Hessian in a field, and the TDDFT polarisability with laplacian
  meta-GGAs, all against pyscf 2.15.1 or finite differences (<= 2.8e-7 Eh/bohr^2 for Hessians, <= 1e-10 Eh for energies;
  grids matched including DUSK's weight cut-off, tools/gen_combo_refs.py `vv|x2cx|cosx`). Tests: the "combo" cases
  at the end of tests/test_combo.cpp ("x2c: RI-JK, wB97X-V ...", "x2c: COSX ...", "pcm: C-PCM with COSX ...", "pcm: C-PCM
  with VV10 ...", "dh: B2PLYP with COSX ...", "opt: ri_mixed_precision ...", "opt: VV10 ...", "hessian: ... with VV10 ...",
  "hessian: ... in a uniform electric field ...", "tddft: z_vector polarisability with laplacian meta-GGAs ..."); matrix
  cells in docs/user-guide.md section 3. [u7-combo-tests-2]
- COSX gradient (U8): `SCF::gradient` with `jk = COSX` and `cosx_overlap_fit = false` (RHF/UHF, HF, hybrids,
  range-separated hybrids, RI-J or four-index J, ECPs; grid response on or off), so `optimize` runs COSX; the gradient
  is that of the final grid of the schedule. With the overlap fit (still the default) `SCF::gradient` throws with a
  hint (the fitted K is not self-adjoint; its gradient needs a Z-vector term, not implemented). `hessian_fd` and
  `hessian_analytic` refuse COSX (no tested Hessian). The gradient is the derivative of the COSX energy to 4e-9 Eh/bohr (five-point
  differences, water, CH3, HI, alanine; exchange term alone 3e-11); its distance to the exact-K gradient is the COSX
  error of the grid without the fit (alanine HF level 1 / 2 / 3: 1.6e-3 / 2.2e-4 / 8.2e-5 Eh/bohr, B3LYP 3.1e-4 /
  4.5e-5 / 1.6e-5). Water HF opt: minimum 3.9e-6 Eh below the exact-K one, distances within 7e-4 bohr. Sucrose
  def2-SVP HF, 16 threads: gradient 45 s (RI-J + COSX) against 22 s four-index and 4.8 s RI-JK; 79 % of it in bite's
  unscreened `contract_point_potential_gradient` (BITE request 3 in docs/cosx.md). Tests "cosx: gradient against finite differences
  (water HF and B3LYP, CH3 UHF)", "cosx: exchange gradient at a fixed density against finite differences, frozen and
  moving grid ...", "slow-cosx: gradient against finite differences (HI with ECP ...)", "cosx: opt reaches the exact-K
  minimum ...", "cosx: refusals of the gradient ..." (tests/test_cosx_gradient.cpp). docs/cosx.md "Gradient".
  Use `cosx_grid_level = 2` or higher for gradients and optimisations: alanine HF opt at level 1 ends on a different
  structure (distances up to 0.96 angstrom from the exact-K minimum), level 2 within 8e-3 angstrom (review, not a test).
  [u8-cosx-gradient]
- `dusk_cli` refuses `jk=cosx` with `gradient=true` or `task=opt` while `cosx_overlap_fit` is on, and `jk=cosx` with
  `task=freq`, before the SCF (exit code 2, no molden, density or trajectory file written; they used to fail after
  the SCF with those files written). Test "cli: jk=cosx refuses gradient and task=opt with the overlap fit, and
  task=freq, before the SCF (no output files)". [u8-cosx-gradient review]
- Closed-shell CC on the per-block route (all nmo^4 does not fit `memory_mb`; alanine def2-SVP already at the default
  8000) makes fewer integral passes (U4): ovov, ovoo and oooo come from one bite pass over (o act|o act), ovvo is ovov
  with its last pair swapped, the (vv) blocks held in memory (oovv, ovvv, vvvv) from one pass over the union of their
  columns, and those on disk from one `MOBlock::on_disk` half transform (with oovv when it would be alone). Passes with
  the blocks in memory 7 -> 2; (ac|bd) on disk 6 + 1 -> 2 + 1; (ia|bc) on disk too 5 + 2 -> 1 + 1. A group whose pass
  would exceed both `memory_mb` and the iterations' own need falls back to one pass per block. Energies and densities
  identical to all printed digits. CCSD(T) + density, 8 threads: integral phase benzene 6.6 -> 3.4 s and alanine
  7.2 -> 4.1 s at memory_mb 3000 (alanine 7.5 -> 4.1 s at the default), 10.7 -> 8.3 s and 18.6 -> 13.1 s at 1600;
  total new/old n = 5: 0.940 [0.929, 0.951] and 0.963 [0.959, 0.968] at 3000, 0.99 / 0.94 (inside the interval,
  shared node) at 1600; peak RSS unchanged (within 70 MB). Test "cc: grouped integral passes equal the in-memory
  blocks (closed shell, small memory_mb)" (tests/test_cc_closed_shell.cpp, also checks the pass counts).
  [u4-cc-grouped-passes]
- New `Options::trah_refine_steps` (default 10 = the previous fixed number, results unchanged): conjugate-gradient
  steps refining the second-order (TRAH) preconditioner, each one `Perturbation::response` of every term and no J/K
  build; 0 = the diagonal alone. A profile of NoSpherA2's XCW tests (U3, docs/performance.md) found 85 % of their
  perturbation responses and 54 % of P1_test_XCW's wall time in this refinement, while 2 steps instead of 10 left the
  J/K builds unchanged (80) and took 34-39 % off the TOML XCW tests (n = 5); NoSpherA2 chooses (patch proposal in the U3
  report). Other settings change the path, not the minimum: the XCW F2 scan's total energies move by up to 1.5e-6 Eh at
  NoSpherA2's `normal` thresholds (the minimised target by <= 1.3e-7), and agree to <= 1e-10 Eh with thresholds
  1e-9..1e-11 and the double grid (docs/performance.md, U3). A cost-blind adaptive stop as the default was measured and
  not taken (half the XCW gain, more J/K builds where a response is cheap). Not in the C API: NoSpherA2 uses the C++
  API, and no C caller has a response costly enough to need it (dusk.h unchanged). New timer
  sections `perturbation_response`, `trah_precondition` (verbosity 2). Test "convergence: trah_refine_steps changes the
  second-order path, not the minimum". [u3-xcw-profile]
- C API fix (ABI): `dusk_options_default` wrote the library's whole `dusk_options`, so a program compiled against an
  older (smaller) `dusk.h` that loads a newer shared library had its struct overrun; the same held for
  `dusk_opt_options_default` and `dusk_freq_options_default`. New `dusk_options_init(out, struct_size)`,
  `dusk_opt_options_init`, `dusk_freq_options_init`: the defaults of the first `struct_size` bytes (at most the
  library's struct), `out->struct_size = struct_size`, nothing written beyond; `struct_size < 2 * sizeof(size_t)` (also refused by dusk_set_options, dusk_optimize, dusk_frequencies) or NULL is
  `DUSK_ERR_INVALID_ARGUMENT`. Every C API function now writes or reads at most the caller's `struct_size`. MIGRATION:
  C/C++ source needs no change: `dusk_options_default(&o)` (and the opt/freq ones) are now macros in `dusk.h` for
  `*_init(&o, sizeof(...))` of the compiling header. The exported functions of those names (the ABI of existing binaries)
  write only the struct of the last published header: `dusk_options` of main 6567afa (up to `spill`; the fields appended
  since keep their defaults through `struct_size`), `dusk_freq_options` without the qrrho fields. Bindings that call the
  symbols directly (ctypes, Fortran `bind(C)`) must switch to the `*_init` functions with their own struct size to get
  the newer fields; `examples/python_ctypes/dusk_ctypes.py` does. NoSpherA2 uses the C++ API only (unaffected). Tests
  "capi: dusk_options_default never writes past an older caller's struct (guard bytes)" and "capi: dusk_opt_options_default
  and dusk_freq_options_default never write past an older caller's struct" (guard bytes; exact-size heap blocks under
  ASan); ctest `python`. Docs: user guide section 10; stale `warm_start_second_order` default (on) in conventions.md
  and STATUS.md, HANDOVER.md on `build_response`. [u6-capi-default-abi]
- Local correlation without a fitting basis (NoSpherA2's `-occ` LNO-CCSD density) no longer recomputes the whole AO
  tensor (nbf^4) for every localised orbital, and no longer holds it whatever `memory_mb` says: the closed-shell canonical
  (ia|jb) step and the clusters without domains share one AO tensor (read in place, no copy per block) while it fits
  `memory_mb` with what the largest cluster's CCSD holds (two AO tensors, three nc^4, CCSD's amplitudes; the kept tensor
  also counts in the tape pool's budget), else every block comes from BITE's mo_eri without it; with domains each cluster basis
  follows mo_eri's rule; the open-shell path likewise. Same results: default `memory_mb` bit-identical energies and
  densities (water dimer, alanine def2-SVP, frozen core, LNO 1e-6), the mo_eri route within 4.4e-16 Eh / 1.4e-14 in the
  density. Alanine (8 threads, n = 5, new/old [95 %]): 0.969 [0.886, 1.058], post_ao_eri 12.6 -> 0.65 s (timing of the
  first version, which copied the kept tensor per cluster); peak RSS (n = 1, 4 runs on one node) 4849 -> 5913..6338 MB at
  the default `memory_mb` 8000; at `memory_mb` 5950 mo_eri (3505 MB), from 6050 the AO tensor kept (6050: 5718, 6200:
  5552 MB); the first version kept it from 5400 with peaks 6139..6417 MB (5400..6000), over `memory_mb`. Three runs
  each at 8 threads bit-identical (water dimer default and mo_eri route, alanine default and `memory_mb` 1000); at `memory_mb` 1000 1.004 [0.949, 1.062], peak 5068 -> 3282 MB (the
  cluster's own nc^4 block and CCSD intermediates, not the AO tensor; MP2 only: 2208 -> 359 MB). gly3 (237 functions,
  AO tensor 25 GB, default `memory_mb`), LMP2 + density: peak 29508 -> 2936 MB, wall 31.9 -> 32.1 s, |dE| 1.3e-15 (its
  LNO-CCSD, about 37 clusters of up to ~140 orbitals, was not timed: hours). The per-cluster transform (nbf^4 nc, 8 % of
  the alanine run) stays. Test "local: cluster integrals without the AO tensor equal the
  in-memory route (small memory_mb), closed and open shell" (tests/test_local.cpp). [u1-local-corr-integrals]
- Faster RI SCF at high thread counts (P3): the RI tensor B is zeroed by the threads (rows split statically) instead
  of one thread, so on two-socket nodes its pages are spread over both sockets' memory and the bandwidth-bound RI-J
  and RI-K passes read them locally; CDIIS keeps the overlaps of its stored error vectors between iterations. Results are
  bit-identical. Alanine, 23 threads, n = 5, new/old [95 %]: def2-TZVP HF 0.79 [0.76, 0.83], PBE 0.90 [0.89, 0.92];
  def2-SVP HF 0.86 [0.84, 0.89], PBE 0.93 [0.90, 0.96]; 1 thread unchanged; RI-J 0.42-0.66, B tensor 0.54-0.64, DIIS
  0.39-0.54 (docs/performance.md). Covered by the existing RI-JK and SCF tests ("jk: ..." in tests/test_jk.cpp,
  "convergence: ..." in tests/test_convergence.cpp, the DIIS cases of tests/test_unit.cpp). [p3-fixed-costs]
- Post-HF methods and densities on an ECP reference are tested against independent references (tests only, no source
  change; before, only the MP2 frozen-core energy was). HI and CH3I def2-SVP with the def2 ECP on I, frozen core =
  `chemical_core` (4 and 5 orbitals; pyscf's `chemcore` gives the same). CCSD and CCSD(T) energies and the unrelaxed CCSD
  (HI, CH3I) and CCSD(T) (HI) densities against pyscf 2.15.1: largest differences 5e-12 Eh (energies), 1.2e-10 (dipole
  and natural occupations). MP3, MP4(SDQ) and MP4 energies, all electron and frozen core, against ORCA 6.1.1 AutoCI: 3e-10
  (HI) and 1.6e-9 (CH3I) for E3 and E4; E2 of CH3I differs from ORCA by 1.9e-8 but equals pyscf's MP2 (ORCA's value is
  reproducible with tighter cutoffs), so there pyscf is the judge. Relaxed MP2, CCSD and CCSD(T) dipoles of HI equal
  the finite-field -dE/dF of DUSK's own energy to 3.3e-9, 4.6e-10 and 1.5e-9 au; untruncated local CCSD and MP2 densities
  equal the canonical ones to 4e-13 (domain projection on) and the TDDFT relaxed difference dipole of HI equals dw/dF to
  2e-9 (HF) and 3.7e-9 au (PBE). No deviation found. Tests "ecp: CCSD and CCSD(T) energies and CCSD density with an ECP
  against pyscf (HI, CH3I)", "ecp: MPn energies with an ECP against ORCA" (CH3I: slow-ecp), "ecp: relaxed MP2, CCSD and
  CCSD(T) dipoles are dE/dF with an ECP", "ecp: untruncated local CCSD density equals the canonical one with an ECP",
  "ecp: TDDFT relaxed difference dipole is dw/dF (HI HF, PBE)"; references from `tools/gen_ecp_post_refs.py` and
  `tools/gen_ecp_post_orca.py`. [u2-ecp-posthf-densities]
- Analytic Hessian (review): the coupled-perturbed equations work on unit-scaled trial densities, so the
  absolute integral screening of the J/K builders no longer stalls them. Before, `dusk_cli task=freq
  freq_method=analytic` on alanine def2-TZVP HF failed after 60 CPHF iterations (residual stuck at 1.3e-8) both with
  the default `memory_mb` and with 1000 (recomputed integrals); now 17 iterations. Water with `jk=direct` stalled at
  `integral_threshold` 1e-10 and 1e-8, now 12 iterations. The Hessian is also the same to the bit from run to run
  (static block -> thread map in `XC::hessian` and the derivative Fock build; was up to 3e-14 apart). Test "hessian:
  analytic CPHF converges with integral-direct J/K at a loose threshold; same bits every run". The grid-level-5
  differences to pyscf (5.3e-7) are the reference grid's: pyscf's mirror of DUSK's grid keeps the points of Becke
  weight < 1e-15 that DUSK drops (docs/hessian-analytic.md, stage 3). [f7-analytic-hessian]
- `dusk_cli freq_method=analytic` (S10, stage 4): `task=freq` and `opt+freq` take the Hessian from
  `dusk::hessian_analytic` instead of 6N displaced gradients (`freq_method=fd`, still the default). New key
  `freq_cphf_tolerance`; JSON `frequencies` gains `method`, `cphf_iterations` and `seconds` (wall time of the Hessian,
  also for `fd`). D3 is added by differences of its own gradient; without a `convergence` key the run uses
  `convergence=tight` (the finite-difference route keeps its tighter thresholds). Alanine (13 atoms, def2-SVP, 119
  functions, 16 threads, clang + MKL, Hessian only): HF 11.1 s against 64.0 s by differences (5.8x; frequencies agree
  to 0.002 cm^-1), PBE 22.7 s against 132.3 s (5.8x; grid level 3, frequencies differ by up to 2.6 cm^-1 = the fixed
  grid against grid response: use `grid=4` or 5), B3LYP 23.0 s, HF with RI-JK 18.8 s against 25.4 s (1.4x; 13.3 s of
  it in the dense density-fitted second derivatives, docs/hessian-analytic.md "Requests to BITE"). Test "cli:
  freq_method=analytic gives dusk::hessian_analytic's frequencies (HF; PBE with D3)". [f7-analytic-hessian]
- Analytic Hessian, stage 3 (S10): `dusk::hessian_analytic` for closed-shell Kohn-Sham with LDA and GGA functionals
  and their hybrids (range-separated ones with exact integrals), exact or density-fitted J/K. New internal
  `dft::XC::hessian` (second and third AO derivatives from bite's `ao_values`, libxc's fxc): E_xc second derivatives
  and the derivative of Vxc at fixed density; the kernel of the coupled-perturbed equations comes from
  `response_products`. **The grid is held fixed** (no grid response, as pyscf's Hessian): against the finite-difference
  Hessian with grid response water PBE0 differs by 2.9e-4 hartree/bohr^2 / 0.09 cm^-1 at grid level 3 and 5e-7 / 0.003
  cm^-1 at level 5. Against pyscf `hessian.rks` on DUSK's grid: water LDA 6e-10, PBE 9e-10, B3LYP 8e-10, wB97X 4e-9
  (level 3); water PBE 5.3e-7, NH3 PBE 2.3e-7, water PBE with RI-J 5.3e-7 (level 5, energies differ by 3e-10 there).
  Meta-GGAs, VV10 and RI-K of range-separated hybrids are refused. New reference rows (added, none changed):
  `water_g3_svp_pbe`, `water_svp_lda`, `water_svp_b3lyp`, `water_svp_wb97x`. Tests "hessian: analytic RKS PBE Hessian
  against pyscf", "slow-hessian: analytic RKS Hessians against pyscf (NH3 PBE, water PBE with RI-J, water wB97X)",
  "slow-hessian: analytic (fixed grid) and finite-difference (grid response) PBE0 Hessians, grid levels 3 and 5".
  [f7-analytic-hessian]
- Analytic Hessian, stage 2 (S10): `dusk::hessian_analytic` with density fitting (J and K, `SCF::set_aux_basis`):
  the exact second derivative of the fitted energy (auxiliary functions move, M^-1 differentiated), from bite's
  `coulomb_3c_hessian` / `coulomb_2c_hessian` (one call per occupied pair for exchange) and the dense first-derivative
  tensors `coulomb_3c_deriv_orb` / `_aux`, `coulomb_2c_deriv`; small and medium molecules (memory checked against
  `memory_mb`). Against pyscf `df.hessian` (auxbasis_response 2, def2-SVP / def2-universal-jkfit): water 1.1e-9, NH3
  5.8e-10, CO2 1.3e-8 hartree/bohr^2; water against the finite-difference Hessian of RI gradients 4.0e-7. Range-
  separated exchange with RI-K is refused. New reference rows `*_hf_ri`, `water_svp_pbe_ri` in
  tests/ref/hessian_pyscf.inc (tools/gen_hessian_refs.py, added rows only). Tests "hessian: analytic RHF Hessian
  against pyscf (water, NH3, CO2; exact and RI)", "hessian: analytic and finite-difference Hessians agree (with ECP:
  HI)". [f7-analytic-hessian]
- Analytic Hessian, stage 1 (S10): `dusk::hessian_analytic(scf, result)` / `(mol, basis, Options)` in
  `dusk/hessian.hpp` for closed-shell RHF with exact four-index integrals, with or without ECPs; the result is the
  `HessianResult` of `hessian_fd` (new field `cphf_iterations`), so `frequencies` and `thermo` work unchanged. Second
  derivatives from bite's Hessian drivers, derivative Fock matrices from `DerivEngine::coulomb` quartets, CPHF by
  preconditioned conjugate gradients over `response_products`. Against pyscf `hessian.rhf` (def2-SVP): water 1.1e-9,
  NH3 5.7e-10, CO2 1.4e-9 hartree/bohr^2 (finite differences: 4e-7); HI with def2-ECP 1.7e-7 from the finite-difference
  Hessian. Unrestricted, Kohn-Sham, density fitting, solvent and perturbations are refused. `SCF::gradient`'s checks
  moved into one function shared with it (messages unchanged). Tests "hessian: analytic RHF Hessian against pyscf
  (water, NH3, CO2; exact and RI)", "hessian: analytic and finite-difference Hessians agree (with ECP: HI)",
  "hessian: analytic Hessian, what is refused and the options". docs/hessian-analytic.md (design, BITE requests),
  user guide section 12. [f7-analytic-hessian]
- RI-K recomputing B more than twice per build (B not in `memory_mb`, not on disk: `spill = Never`, no room, an I/O
  failure, or reads dropped as slower) prints one line at verbosity 1: the passes per build and the `memory_mb` for one
  pass and for B in memory. Since x3-spill-never K stays RI-K there however many passes, and that costs time: sucrose
  def2-SVP RI HF, 8 threads, `spill = Never`, SCF 122 s at `memory_mb` 300 (7 passes; 82 s with the old exact K) and
  > 1200 s at 100 (46 passes; 92 s). No refusal and no exact K: the method stays what was asked. Stale mentions of the
  exact-K fallback removed from conventions.md (RI gradient row), user-guide.md, performance-rijk.md, TODO.md. Test "jk:
  direct RI-K: more than two passes and one pass both give the in-core RI-K" (`last_passes`: > 2 at 0.01 MB, 2 at six columns of Z). [x3b-ri-passes]
- Tests only (T1): the untested cells of the feature table (user-guide section 3) now have tests or refusal tests, in
  `tests/test_combo.cpp` (new cases under the prefixes pcm, opt, hessian, tddft, x2c, solver, mp2, cc, response, gradient, jk),
  `tests/test_tddft.cpp` (polarisability with ECP and VV10) and `tests/test_cli.cpp`. References: `tools/gen_combo_refs.py`
  (pyscf 2.15.1, geomeTRIC 1.1.1) -> `tests/ref/combo_{pcm,opt,hess,td,x2c}.inc`: PCM with RI-JK, ECP and X2C (energies and
  MP2/CCSD, <= 7e-11 Eh), optimisation and finite-difference Hessians with RI-JK, ECP and PCM, TDA/RPA with an ECP, MP2, CCSD and
  TDA/RPA on an X2C reference, second order with X2C, ECP, VV10, laplacian functionals and double hybrids. No library change.
- MP2 under a memory limit cheaper and smaller: the amplitudes are made per occupied j from the rows of j of one
  integral block (pq|jb) at a time and never stored (before: o^2 v^2 per spin pair, four copies for RHF with the
  relaxed density, all blocks held at once and read twice); without the relaxed density only (ia|jb) is transformed
  (o^2 v^2 instead of n^2 o v); blocks on disk that share their last two indices come from one BITE integral pass
  (`MOBlock::on_disk`: UHF MP2 2 passes instead of 4, UHF CC's streamed <ab||cd> / ovvv blocks one pass per group).
  Same energies (|dE| <= 1e-13 Eh; densities 2e-12). def2-SVP, 8 threads, n = 5, time new/old [95 %], peak RSS:
  benzene MP2 energy + unrelaxed density 0.784 [0.776, 0.792] (fits, 1910 -> 1911 MB), at `memory_mb` 100
  7.41 -> 0.82 s, 0.111 [0.107, 0.114], 320 -> 282 MB (scratch on node-local /tmp; on /work 41.2 -> 0.91 s); relaxed
  at 100 MB 7.25 -> 2.34 s, 0.323 [0.320, 0.326], 408 -> 340 MB; alanine relaxed at 150 MB 11.17 -> 3.66 s, 0.328
  [0.320, 0.335], 520 -> 423 MB; UHF allyl relaxed at 30 MB 0.547 [0.537, 0.558] (105 -> 134 MB: the read buffers now
  use the budget the amplitudes left), energy only 0.394 [0.379, 0.409]; UHF CH3 CCSD(T) at 20 MB 0.925 [0.908, 0.943].
  Tests "mp2: batched amplitudes equal stored ones at a small memory_mb" (tests/test_mp2.cpp), "mp2: integral blocks
  on disk equal the ones in memory ...", "cc: UHF CCSD(T) and density with <ab||cd> streamed from disk equal the
  in-memory run". [p4-post-ooc]
- RI-K no longer switches to the exact four-centre K when B does not fit `memory_mb` and there is no usable disk
  (`spill = Never`, no room, an I/O failure) and recomputing B would take more than two passes: it stays RI-K and
  recomputes B as often as the budget needs (slower, same result). `memory_mb` and `spill` no longer change the
  energy: alanine def2-SVP RI HF at `memory_mb` 20 with `spill = Never` gave -321.567012 Eh (RI-J + exact K) against
  -321.566638 in memory, now -321.566638 (since ecb532c, in START). The RI gradient follows (no four-index exchange
  gradient for RI runs). Test "jk: spill Never at a tiny memory_mb gives the in-memory result or refuses: RI energies
  of water and methyl"; also "jk: direct RI-K: more than two passes and one pass both give the in-core RI-K" and
  "gradient: RI-JK with the fitted tensor not in memory: B on disk or recomputed, the in-core gradient".
  [x3-spill-never]
- Config B (pthreads OpenBLAS): RI-K's half transform runs its dgemms sequentially inside its OpenMP region (a
  `blas::ThreadScope(1)` was missing there in P7). Since P7 each of those dgemms went through the OpenBLAS-on-OpenMP
  callback (serialised, own std::threads; with `OMP_PROC_BIND` all on one core: alanine RI-HF 36 s instead of 0.3 s).
  Sucrose def2-SVP RI-HF, 8 threads, n = 5: 39.1 s before -> 16.6 s, 0.77x [0.70, 0.86] of START (21.5 s); alanine
  RI-HF 0.84 -> 0.30 s; PBE RI unchanged; config A no difference. Test "jk: RI-J/K make no threaded OpenBLAS call from
  inside their OpenMP regions (config B)" (tests/test_jk.cpp, counts such calls; 476 before). docs/performance.md. [x2-cfgb-rihf]
- COSX at fine grids: the point pruning and K screening thresholds (100 x / 10 x `integral_threshold`) are divided by
  the grid's size relative to level 1 (levels 2-5: 2.5, 5, 10, 100), since their error sums over the points; at level 5
  they had moved water def2-SVP HF by 3.9e-9 Eh (now -9.9e-11 against exact K, as before the speed-up). Level 1 (the
  default) unchanged. Test "slow-cosx: error against exact K shrinks with the grid, water levels 1-5 HF and B3LYP,
  alanine levels 1-2 HF, def2-SVP". docs/cosx.md. [fix-cosx-slow]
- `Options::memory_mb` is one budget for the SCF stage (`FockModel::MemoryPlan`, one line at `verbosity` >= 2): the
  J/K builders within 3/4 of it, the SCF's matrices (estimate), and the XC object (Vxc buffers, incremental state, AO
  cache) everything that is left instead of a fixed quarter. A range-separated hybrid no longer plans both J/K builders
  with 3/4 each: both RI tensors stay in core when they fit the 3/4 together, else each builder gets half (integral-
  direct RI). RI-K's B C_occ of the second-order products only when it fits next to both; `hessian_df` builders get
  the rest of the 3/4. Peak RSS before -> after (8 threads, sucrose def2-SVP RI unless named): wB97X-V 3999 -> 2461 MB at
  `memory_mb` 2000, 4497 -> 4464 at 4000; PBE 2039 -> 2007, B3LYP 2333 -> 2294 at 2000; at the default 8000 the bigger
  AO cache uses more (PBE 3534 -> 4653, B3LYP 3827 -> 4936, wB97X-V 5508 -> 6637, def2-TZVP r2SCAN 7035 -> 8038 MB)
  and is as fast or faster (`ab.sh` n = 5, new/old: sucrose PBE 0.956 [0.915, 0.998], PBE tight 0.920 [0.903, 0.938];
  sucrose HF, def2-TZVP r2SCAN and alanine B3LYP no difference). Peak stays below `memory_mb` + 0.5 GB in all
  cases measured (user guide section 3, "Memory of the SCF"). Energies bit-identical except where a builder changes mode
  (wB97X-V at 2000: both tensors integral-direct, 2e-11 Eh, 99 s instead of 87 s). Test "jk: J/K builders and the XC
  cache share memory_mb (wB97X RI, small memory_mb): reported bytes within it" (tests/test_jk.cpp). [s5-memory-budget]
- Closed-shell (T) (`cc()` RHF, local (T) with central orbitals) about 1.3x (MKL) to 1.5x (OpenBLAS) faster: the W
  intermediates are built by dgemm in four index orders without strided add-backs, the energy loops are tiled; one v^3
  scratch per thread less. Same energies to 14 digits (benzene def2-SVP, acetaldehyde def2-TZVP). Tests "cc" (CCSD(T)
  references) and "local" (local (T)). docs/performance.md. [s9-cc-triples]
- Thermochemistry: the rotational symmetry number is detected from the geometry (`dusk::rotational_symmetry_number`,
  proper rotations within a tolerance of 1e-2 bohr, as pyscf) and is now the default of `dusk::thermo` (symmetry
  number 0), `dusk_cli` (`freq_symmetry=auto`) and the C API (`dusk_freq_options.symmetry_number` 0). **Output change**:
  callers that relied on the old default 1 now get sigma of the molecule (water: S lower by R ln 2, G higher by
  0.41 kcal/mol at 298 K); give the number to keep the old result. Quasi-RRHO as options, plain RRHO stays the default:
  Grimme 2012 entropy and Li/Head-Gordon 2015 energy (`dusk::ThermoOptions`, `thermo(m, f, E, ThermoOptions)`;
  `dusk_cli` `freq_qrrho`, `freq_qrrho_enthalpy`, `freq_qrrho_freq0`, `freq_qrrho_bav`, `freq_symmetry_tolerance`; C
  API appended `dusk_freq_options.qrrho_freq0`, `qrrho_bav`, `symmetry_tolerance`, `qrrho` (`reserved0` stays padding),
  `dusk_freq_result.symmetry_number`, `symmetry_detected`; the python ctypes mirror follows). JSON `thermo` gains
  `symmetry_detected`, `qrrho_entropy`, `qrrho_enthalpy`, `qrrho_freq0`, `qrrho_bav`. Against pyscf 2.15.1: sigma of 15
  molecules displaced by 1e-5 bohr (and with 1e-3 bohr more noise), quasi-RRHO S, H, G of six option sets
  (`tools/gen_thermo_refs.py`). Tests "hessian: rotational symmetry numbers against pyscf (15 molecules, perturbed)",
  "hessian: quasi-RRHO thermochemistry against pyscf.hessian.thermo (Grimme entropy, Head-Gordon energy)", "cli:
  task=freq and task=opt+freq give dusk::hessian_fd's frequencies and thermochemistry", "capi: dusk_optimize and
  dusk_frequencies equal the C++ results (water HF/STO-3G)". docs/hessian.md. [s7-thermo-qrrho]
- COSX faster: grid schedule `Options::cosx_grid_schedule` (default on; `dusk_cli` `cosx_schedule=`): from a cold start
  the guess, the first step length and the DIIS iterations until the commutator is below 1e-4 take K from a coarse grid
  (level 1 with 20 radial points per atom, or `cosx_grid_level - 1`), then the final grid to convergence, so the
  converged energy is the final grid's (water tight 3e-11 Eh, TDA roots 6e-9 Eh); grid points with negligible weighted
  AO values dropped and the K contraction screened at 10 x `integral_threshold` (energy changes below 1e-8 Eh, COSX
  error against exact K unchanged: alanine HF 8.567e-5 / B3LYP 1.697e-5, sucrose HF 1.1819e-4 / 1.1822e-4 Eh before /
  after). RI-J + COSX HF def2-SVP, 16 threads, ab.sh n = 5 (time new/old, 95 % interval): sucrose 0.601 [0.589, 0.614]
  (53.6 -> 32.2 s), alanine 0.691 [0.679, 0.704], water 0.877 [0.831, 0.927]; still slower than RI-K. The overlap fit now refuses a grid
  whose overlap has an eigenvalue below 1e-2 relative to S (before: only an exactly singular one; a coarse grid that
  fails it disables the schedule). Tests "cosx: grid schedule ends on the final grid (energy and TDA roots of level 1
  alone); coarse K only on request", "cosx: overlap fit refuses an ill-conditioned grid overlap, water def2-SVP";
  docs/cosx.md "Grid schedule". [f5b-cosx-speed]
- DF-CCSD(T) (`df_correlation`) and the per-cluster CCSD of `local_correlation` count the tape's buffer pool against
  `memory_mb` as `cc()` and `mpn()` do: half of what `memory_mb` leaves after the caller's integrals, amplitudes and
  densities (an estimate), the tape constants and the denominators. Same energies bit for bit. Peak RSS (8 threads):
  benzene def2-SVP DF-CCSD(T) at `memory_mb` 3382: 4576 -> 4229 MB (pool 772 MB, cap 794 MB); alanine def2-SVP local
  CCSD(T) with density, default LNO threshold, at `memory_mb` 3360: 6136 -> 5276 MB (largest cluster's pool 1800 ->
  896 MB, every cluster within its cap); at 16000 MB 4575 -> 4572 and 6326 -> 5382 MB. c6-local time 1.000
  [0.979, 1.023] (n = 5). `verbosity` >= 2 prints the pool line per call (per cluster). Test "local: the tape pool of
  local and DF CCSD stays within memory_mb" (tests/test_local.cpp). [s1-cc-pool-cap]
- C API catches up with this run's features (`dusk.h`, appended fields, older `struct_size` callers unchanged):
  `dusk_options` gains `relativity`, `light_speed`, `solvent_model`, `solvent_name`, `solvent_eps`,
  `solvent_lebedev_points`, `solvent_radii_scale`, `solvent_probe_radius`, `cosx_grid_level`, `cosx_overlap_fit`,
  `ri_mixed_precision` (each range-checked by `dusk_set_options`, an unknown solvent name too), `jk = DUSK_JK_COSX`
  (4; refused before), enums `DUSK_RELATIVITY_*`, `DUSK_SOLVENT_*`; `dusk_result.e_solvent`. New
  `dusk_optimize` (`dusk_opt_options`, `dusk_opt_result`: energy, steps, converged, final xyz) and `dusk_frequencies`
  (`dusk_freq_options`, `dusk_freq_result`: frequencies, Hessian, ZPE, U, H, S, G, rotational constants), each with a
  `*_options_default`; they build the handle's SCF at every geometry (names, shells, ECP, options) and refuse a
  handle with perturbations. Fix: `dusk_run` no longer overwrites the caller's `dusk_result.struct_size` with the
  library's (a reused older struct would have been overrun on the next call). The python ctypes example mirrors the
  new fields and functions and runs HF in C-PCM water (`tests/ref/python_water.txt` line `hf_pcm`). Tests "capi:
  relativity, solvent, COSX and ri_mixed_precision reach Options; e_solvent", "capi: a dusk_options of the previous
  size keeps the new defaults", "capi: dusk_optimize and dusk_frequencies equal the C++ results (water HF/STO-3G)",
  "capi: dusk_optimize and dusk_frequencies check their arguments and refuse what has no gradient", "pyref: ..."
  (C API and C++ to 1e-10). User guide section 10. [s4-capi-features]
- Faster DFT gradients with the grid response (same results; gradients within 4.4e-16 Eh/bohr of before): the Becke
  weight gradient skips the cells of atoms far from a grid point, nearest atoms first, as the grid build already did
  (cells below 1e-30 leave the derivative; the point's own cell is always formed in full). PBE RI gradient, def2-SVP,
  8 threads, wall of the whole run: sucrose 0.919 [0.914, 0.925], gly15 0.758 [0.752, 0.763], alanine no difference.
  `dft::becke_weight_gradient` takes an optional `screen` (default 1e-30, 0 = full products). Test "gradient: screened
  Becke weight gradient equals the full product (alanine PBE, grids 3 and 5) to 1e-12" and the `gradient` suite's
  pyscf and finite-difference cases. Numbers: docs/performance-xc.md, "S2 Becke weight gradient". [s2-becke-grad-screen]
- OpenBLAS (pthreads build, 0.3.27+): DUSK hands OpenBLAS's parallel jobs to OpenMP threads (a threads callback set once
  at start-up), so threaded BLAS calls between DUSK's OpenMP regions no longer fight libgomp's spinning threads for the
  cpus; config B on a normal node, 16 threads: alanine PBE RI 3.0 -> 0.93 s, acetaldehyde CCSD(T) 38 -> 1.9 s (the
  slow config B suites on the GPU nodes are libgomp's active waiting instead: `OMP_WAIT_POLICY=passive`, see
  docs/performance.md). The callback is process-wide and permanent, so only DUSK's own programs and tests install it
  (at start-up); a program linking DUSK keeps its OpenBLAS as it is unless it calls `dusk::blas::openblas_on_openmp()`
  or sets `DUSK_OPENBLAS_OPENMP=1`; `DUSK_OPENBLAS_POOL=1` vetoes it everywhere. DUSK's 14 BLAS-calling OpenMP regions run OpenBLAS sequentially. New RAII guard `blas::ThreadScope` (MKL, OpenBLAS, no-op for other
  BLAS); a cblas without OpenBLAS's thread functions now builds (configure check). MKL builds unchanged. Tests "unit:
  blas::ThreadScope restores the count; threaded gemm between OpenMP regions gives the same result", "unit: OpenBLAS
  jobs on OpenMP threads run concurrently, also from inside a parallel region" and the whole fast suite in config B.
  (`claude/p7-blas-threads`, docs/performance.md)
- Hessian by central differences of the analytic gradients, harmonic frequencies and RRHO thermochemistry, new header
  `dusk/hessian.hpp`: `hessian_fd(molecule, basis, Options)`, `hessian_fd(Input)`, `hessian_fd_scf(molecule, SCFFactory,
  HessianOptions, add)`, `hessian_fd(molecule, energy-and-gradient function)`; `frequencies(molecule, H, masses)`
  (mass-weighted, translations and rotations projected out, linear molecules, imaginary modes negative);
  `thermo(molecule, frequencies, E0, T, p, symmetry number)` (ZPE, U, H, S, G as pyscf.hessian.thermo, CODATA 2018);
  `atomic_mass(Z)`. Step 1e-3 bohr from a step study (docs/hessian.md); displaced SCFs start from the reference orbitals
  and run serially (threaded SCF); X2C, COSX, ROHF throw at the reference geometry. Against pyscf 2.15.1 analytic
  Hessians at geomeTRIC minima (def2-SVP; `tools/gen_hessian_refs.py`, `tests/ref/hessian_pyscf.inc`): water, NH3,
  CO2 HF and water, NH3 PBE (grid 5): Hessian within 5.4e-7 (CO2 4.8e-6) Eh/bohr^2, frequencies 0.0032 cm^-1, ZPE
  1.1e-8 Eh, G 1.6e-8 Eh. Tests "hessian: frequencies and thermochemistry of pyscf's Hessians against
  pyscf.hessian.thermo", "hessian: finite differences of a model energy, and the input checks", "hessian: water
  HF/def2-SVP finite-difference Hessian and frequencies against pyscf", "hessian: methods without gradients throw at
  the reference geometry", "slow-hessian: NH3 HF, CO2 HF (linear), water and NH3 PBE (grid 5) against pyscf",
  "slow-hessian: step study, water HF and PBE/def2-SVP, two SCF convergences" (new suite `hessian`, fast part 0.4 s).
  docs/hessian.md, user-guide section 12. [f6-fd-hessian]
- `dusk_cli task=freq` and `task=opt+freq`: Hessian, frequencies and thermochemistry at the (optimised) geometry, keys
  `freq_step`, `freq_temperature`, `freq_pressure`, `freq_symmetry`, `freq_hessian`, JSON `frequencies` (with
  `thermo`); without convergence keys the SCF is converged tightly (tight, commutator 1e-9); D3 included; D4, double
  hybrids, field and point charges refused (before: `task=freq` and every `freq_` key were errors); imaginary
  frequencies (left out of the thermochemistry) print a warning on stderr. Test "cli: task=freq and task=opt+freq give
  dusk::hessian_fd's frequencies and thermochemistry" (planar NH3 for the warning). [f6-fd-hessian]
- `OptOptions::hessian`: an initial Cartesian Hessian for `optimize` (e.g. from `hessian_fd`) instead of the Lindh
  model. Test "opt: an initial Hessian from dusk::hessian_fd (internal and Cartesian coordinates)". [f6-fd-hessian]

## 2026-12-18

- Faster XC grid work (same results; E_xc and Vxc bit-identical except for the reordered dot products of the density,
  converged energies within 1e-10 Eh): the AO cache of the KS grid (a quarter of `memory_mb`) now keeps every grid
  block that fits instead of nothing when the whole grid does not fit (sucrose def2-SVP at the default `memory_mb`:
  2 of 3 GB cached, before none; memory stays within the same quarter); the density contractions are vectorised;
  the Vxc accumulation chunks hold at least 8 grid blocks per thread when their buffers fit half of the AO cache's
  quarter of `memory_mb` (8 x threads x 16 nb^2 bytes, nb = the functions reaching a block; they are counted there
  before the AO cache, and a chunk still holds up to 64 MB below that). A/B and numbers: docs/performance-xc.md,
  section "P1 XC kernels". Tests "dft: AO cache and thread count do not change E_xc, Vxc or the response" (now also
  with a budget that caches part of the grid) and the `dft`, `response`, `tddft`, `gradient` suites. [p1-xc-kernels]
- Geometry optimisation (minima), new header `dusk/opt.hpp`: `optimize(molecule, basis, Options)`, `optimize(Input)`,
  `optimize_scf(molecule, SCFFactory, OptOptions, add)` (any SCF set-up, plus an added energy such as D3) and
  `optimize(molecule, energy-and-gradient function)` (any energy, e.g. a solvent model once it has a gradient). BFGS with
  RFO steps in a trust radius, redundant internal coordinates (bonds, angles, dihedrals, out-of-plane) with a Lindh model
  Hessian; Cartesian coordinates on request or when the internals fail or the energy is not rotation/translation
  invariant (field, point charges). geomeTRIC's convergence criteria (`OptConvergence::normal()/tight()/loose()`).
  Every geometry is a new SCF warm-started from the previous orbitals. Methods without gradients (ROHF, X2C, COSX, ...)
  throw. Against pyscf 2.15.1 + geomeTRIC 1.1.1 (`tools/gen_opt_refs.py`, `tests/ref/opt_pyscf.inc`, def2-SVP, same
  starts): water HF / PBE, ethanol HF, hydrogen peroxide HF end within 4.5e-8 Eh of the tightly converged
  reference minima (RMSD at most 1.2e-3 bohr) in 6 / 5 / 8 / 6 gradient evaluations (geomeTRIC 5 / 4 / 8 / 8); slow:
  ethanol PBE 9.1e-8 Eh in 7 (9), n-butane HF 9.9e-9 Eh in 9 (10). Tests "opt: water HF and PBE/def2-SVP reach pyscf's minimum", "opt: ethanol HF/def2-SVP ...",
  "opt: hydrogen peroxide HF/def2-SVP (soft torsion) ...", "slow-opt: ethanol PBE and n-butane HF/def2-SVP ...",
  "opt: Wilson B matrix against finite differences ...", "opt: a Lennard-Jones cluster ...", "opt: water in an
  electric field ...", "opt: Cartesian coordinates ...", "opt: optimize(Input) ...", "opt: methods without gradients
  throw ..." (new suite `opt`, fast part ~3 s). docs/geomopt.md, user-guide section 12. [f4-geomopt]
- `dusk_cli task=opt` optimises, then runs the rest of the job at the final geometry; keys `opt_convergence`,
  `opt_energy`, `opt_grms`, `opt_gmax`, `opt_drms`, `opt_dmax`, `opt_coordinates`, `opt_max_steps`, `opt_trust`,
  `opt_xyz`, `opt_trajectory`, JSON `optimization`; D3 enters the optimised energy, D4 and double hybrids are refused;
  exit code 1 when the optimisation did not converge (before: every `opt_` key was an unknown key). Checked by hand
  (water HF: the library's minimum to 1e-12 Eh; PBE-D3(BJ) and a field: converged, final |g| below the criteria); no
  ctest drives `dusk_cli`. The occ reader still refuses `driver = "opt"`, its message now names `dusk::optimize`.
  [f4-geomopt]
- RI-K in single precision in the early SCF iterations (`Options::ri_mixed_precision`, opt-in, default off; JKBuilder::set_low_precision):
  with B in core, DIIS iterations whose previous commutator is above max(1e-4, 100 x the commutator threshold) (and the
  first iteration of a cold start) gather B as float and run the half-transform as sgemm and K as ssyrk; a
  single-precision iteration never ends the run and the next double build is a full one, so the converged energy is the
  double path's (tight convergence, sucrose and gly15 def2-SVP HF/B3LYP and a damped incremental run: same iteration
  counts, |dE| <= 2.1e-10 Eh, below DUSK's energy resolution at |E| = 1300-3200 Eh). Whole SCF 0.88-0.97x on sucrose /
  gly15 def2-SVP HF and B3LYP, 23 threads (docs/performance-rijk.md). Off by default after review: the single-precision
  Fock matrices stay in the DIIS subspace (damped water, stretched N2: 1-2 more iterations, commutator held at ~5e-7) and
  the energies of those iterations are off by up to 3e-5 Eh (FeCl4-), which the iteration callback and the energy-rise
  checks of the DIIS ladder see; without the option nothing changes. Tests "jk: RI-K in single precision against double: ..." and
  "jk: Options::ri_mixed_precision ends at the double-precision energy: ..." (tests/test_jk.cpp). [p2-rik-dgemm]
- `Options::ri_mixed_precision` (still opt-in): the single-precision Fock matrices leave the DIIS subspace once a
  double-precision iteration lowers the commutator by less than a fifth (damped water and stretched water RHF: 18
  iterations as without the option, before 20); the energy-rise test of the DIIS ladder allows 5e-5 Eh for each
  single-precision energy it compares; new `IterationInfo::low_precision` flags those iterations (` sp` in the
  printout; the C API callback is unchanged). Hard cases (tight, def2-SVP, RI, iterations
  off/on): ferrocene HF 16/16, B3LYP 14/14, core guess 17/17; FeCl4- UHF HF 16/15, B3LYP 14/15; N2 1.9 A RHF 9/11,
  UHF triplet 18/14; stretched water UHF triplet 15/15, RHF damped 18/18; water damped 18/18; allyl 13/13; sucrose HF
  damped 15/15, B3LYP core guess 27/27 (scratch/p2b/final.out). Still off by
  default: stretched N2 RHF and FeCl4- UHF B3LYP need more iterations than without the option. Test "jk:
  Options::ri_mixed_precision ends at the double-precision energy: ..." (now also checks the flag). [p2b-rik-float-diis]

- Implicit solvent in linear response: `response_products` adds the reaction field's response to the total density
  change to its J products (equilibrium solvation, pyscf's `equilibrium_solvation=True`; none for triplets), so
  `tddft` and `z_vector` work with `Options::solvent`; before, they refused it as "a perturbation with a non-zero second
  derivative". Test "pcm: excitation energies with equilibrium solvation against pyscf" (HF water C-PCM TDA singlets
  and triplets, IEF-PCM RPA, UHF water cation TDA: within 1.5e-9 Eh; `tools/gen_pcm_td_refs.py`). [f2-pcm]
- `ci` refuses a reference with `Options::solvent`: its CI Hamiltonian has no reaction field, the energies would
  silently miss it. Test "pcm: CI refuses a solvated reference". [f2-pcm]
- Implicit solvent: polarisable continuum models C-PCM, IEF-PCM and COSMO with pyscf's switching/Gaussian surface
  (`Options::solvent`: `name` from a table of 30 solvents or `eps`, `model`, `lebedev_points`, `radii_scale`,
  `probe_radius`; `include/dusk/solvent.hpp`: `solvent_epsilon`, `solvent_names`, `pcm_surface`, and `pcm(scf, s)` as a
  `Perturbation`; docs/pcm.md). Energy and Fock matrix for RHF, UHF, RKS and UKS, the exact response (second-order
  solver, stability check), and the nuclear gradient. The reaction-field energy is `Result::components["solvent"]`.
  Off by default; without a solvent nothing changes (no term, the same arithmetic). Tests (ctest entry `pcm`): "pcm:
  C-PCM energies against pyscf" (water, formaldehyde in acetonitrile, acetate; C-PCM, IEF-PCM, COSMO, 194 and 302
  points, UHF water cation; pyscf 2.15.1, def2-SVP: HF total and solvent energies within 1.0e-10 Eh, PBE/UPBE
  solvation shifts and solvent energies within 3.6e-8 Eh, surface point counts equal), "pcm: response products are the
  derivative of the Fock matrix" (2e-16; second order reaches the DIIS energy), "pcm: gradient against pyscf and finite
  differences" (pyscf 1.7e-9 Eh/bohr, central differences 2.4e-9 incl. PBE with grid response), "pcm: options, solvent
  table, the perturbation route, no solvent by default". `dusk_cli` keys `solvent_name`, `solvent_eps`,
  `solvent_model`, `solvent_points`, `solvent_radii_scale`, `solvent_probe_radius`. occ input files still refuse
  `scf.solvent_name` (occ's SMD is another model), with a message that points to `Options::solvent`. [f2-pcm]
- Semi-numerical exchange (COSX / sgX): `Options::jk = JKMethod::COSX` (new last enum value), `cosx_grid_level` (DFT grid
  level of K, default 1), `cosx_overlap_fit` (default on); `dusk_cli` `jk=cosx`, `cosx_grid=`, `cosx_overlap_fit=`.
  K = sym(X^T (A . (W X P D))) with bite's `contract_point_potential` and a `PointPotentialPlan` (src/cosx, docs/cosx.md,
  user guide section 5); J by RI-J with an auxiliary basis, else four-index. HF, global and range-separated hybrids,
  RHF/UHF, second-order and response products. Energies only: `SCF::gradient` throws for COSX, MP2/MPn/CC/local
  correlation refuse a COSX reference; the C interface has no COSX value. On pyscf's own sgX grid (pyscf 2.15.1
  `get_jk_favorj`, overlap fit on and off) HF energies agree to 3e-12 Eh and B3LYP COSX-minus-exact to 1.1e-11 Eh
  (test "cosx: HF and B3LYP energies against pyscf sgx on its grid ..."). Against exact K at level 1: water HF 1.3e-6,
  alanine HF 8.6e-5, sucrose HF 1.2e-4 / B3LYP 2.7e-5 Eh (largest); level 2: alanine 2.0e-7 (test "slow-cosx: error
  against exact K shrinks with the grid ..."; also "cosx: builder is linear ..." and "cosx: range-separated exchange (wB97X)
  ..."). Not faster than RI-K at these sizes: sucrose def2-SVP HF, 16 threads, n = 3: RI-J + COSX 93.9 s [88.6, 99.2],
  RI-JK 10.3 s [9.3, 11.3], integral-direct 91.3 s [78.7, 103.8]; 94 % of the COSX time is bite's contraction. [f5-cosx]
- COSX response products (second-order SCF, stability, TDDFT, Z-vector) use K without the overlap fit
  (`JKBuilder::set_response_mode`): the fitted K is not self-adjoint and the TDDFT Davidson did not converge with it
  (water HF/B3LYP, TDA/RPA, 100 iterations); now as many iterations as exact K, excitation energies within 4.3e-6 Eh.
  `set_jk_builder` with `jk = COSX` is refused as with RI (test "cosx: response products are self-adjoint; TDDFT ...",
  "cosx: range-separated exchange ..."). [f5-cosx review]
- `examples/python_ctypes/`: `dusk_ctypes.py` (ctypes over the `DUSK_SHARED=ON` library, structs with `struct_size`,
  numpy optional) and `run_water.py` (water HF, PBE, gradient, callback). ctest `python` (label fast, ~10 s) runs it with the
  python CMake finds against `tests/ref/python_water.txt` (energies 1e-10, gradient 1e-8); it needs a shared library (a
  `DUSK_SHARED=ON -DDUSK_BUILD_TESTS=ON` build builds only this test, a static build takes `-DDUSK_PYTHON_LIB=`), otherwise it
  skips (exit 77). The new suite `pyref` ("pyref: tests/ref/python_water.txt holds the C++ energies and HF gradient of the
  python example") ties that file to the C++ API. [l2-python-ctypes]
- DFT and the SAD guess beyond Rn (Z <= 118; before, `make_grid` and SAD refused Z > 86). Bragg radii of Fr-Og are
  pyscf's; Fr-Og have their own radial counts, 110 / 130 / 150 / 170 / 250 on levels 1 to 5, from the radial error of
  Ra and No (docs/crosscheck.md, "Grid beyond Rn": the Cs-Rn counts would leave Ra 4.3e-5 Eh on level 1 and 1.3e-8 on
  level 5). SAD: Madelung order to 7p with the ground configurations of Ac, Th, Pa, U, Np, Cm, Lr; an atom kind with
  150 or more basis functions runs its atomic SCF with all threads (one thread made Ra in dyall-v2z take minutes; no
  shipped basis reaches 150, so other guesses are unchanged). No basis or ECP beyond Rn is shipped (give a file).
  Tests "dft: grid and SAD for Z = 87-103, against pyscf" (Ra and ThH4, CRENBL ECP, against pyscf on DUSK's grid
  rebuilt in pyscf: 4.9e-13 and 4.6e-12 Eh), "slow-dft: all-electron Ra against pyscf on DUSK's grid, levels 3 and 5"
  (dyall-v2z, non-relativistic: 1.8e-11 and 7.6e-11 Eh, 88 s), "slow-dft: SAD guess for Fr, Th, Cm, Lr, ..." (all of Fr-Lr passed once, 20 min), "ecp: DFT grid exists for every
  element up to Og, none beyond" (was: up to Rn). [f8a-dft-heavy-z]
- Nuclear gradients of VV10 functionals (`vv10`, `lc-vv10`, `wb97x-v`, `wb97m-v`, `b97m-v`, any libxc name with a VV10
  term; RKS and UKS): `SCF::gradient` no longer throws for them. `XC::gradient` adds the Pulay term of the VV10
  potential on the VV10 grid and, with `grid_response` (the default), the response of that grid: points moving with
  their atoms (through the density and the distances in the kernel) and its Becke weights. Cost: one more pass over
  the pairs of VV10 points. Test "gradient: VV10 functionals against pyscf and finite differences": against pyscf
  2.15.1 run on DUSK's own grids (new `tools/gen_pyscf_gradient_refs.py --dusk-grid 3,1`, rows `*_dusk3x1_*` in
  `tests/ref/pyscf_gradients.inc`) within 1.3e-9 Eh/bohr with and 1.7e-10 without grid response (water vv10, wB97X-V,
  B97M-V, wB97M-V; Ar2 vv10; CH3 UKS wB97X-V); five-point finite differences of the SCF energy (grid 1) within 2.1e-10;
  dE_xc/dR at a fixed density within 1.3e-11; force sums 1e-14. Laplacian functionals still throw. [f3-vv10-gradient]
- `dusk::chemical_core(molecule)` / `(molecule, ecp centres)` / `(Z, ecp electrons)`: the frozen-core count as pyscf's
  `chemcore` for Z 0-118, ECP cores subtracted (an ECP larger than the chemical core leaves 0). `double_hybrid`'s automatic
  frozen core uses it: works beyond Ar and with ECPs (before: threw beyond Ar), and Li/Be now freeze 0, Na/Mg 1 orbital
  (before 1 and 5; pyscf and ORCA 6.1.1 freeze 0 and 1), which changes double-hybrid energies of molecules with those
  atoms when `frozen_core` is not given. The defaults of `mp2`, `cc`, `mpn`, `df_correlation`, `local_correlation` stay
  0 (NoSpherA2 sets its own counts; its results are unchanged). Tests "mp2: chemical_core counts against pyscf"
  (tests/test_mp2.cpp, every Z 1-86, all-electron and def2 ECP: all equal) and "dh: automatic frozen core beyond Ar and
  with ECPs against pyscf" (tests/test_dh.cpp, B2PLYP/def2-SVP HBr frozen 9, HI with ECP frozen 4). [n1-chemical-core]
- `cc()` and `mpn()` count the tape's buffer pool against `memory_mb`: the pooled (freed, kept for reuse) buffers are
  capped at half of what `memory_mb` leaves after the blocks, amplitudes and denominators the call holds, and freed
  before (T). Benzene def2-SVP CCSD(T) at `memory_mb` 2092: process peak 3287 -> 2906 MB (pool 772 MB, cap 793 MB),
  2.2 % [1.5, 2.8] slower (n = 5, 8 threads); at the default 8000 MB unchanged (3448 MB, pool 1587 MB, time 0.997
  [0.987, 1.008]). MP4 water dimer: 1564 -> 1495 MB, time unchanged. Energies identical to the printed digits.
  `verbosity` >= 2 prints the pool's peak and cap. Calls on several threads at once share the pool under the smallest
  of their caps. Test "cc: the tape pool stays within memory_mb" (tests/test_tape.cpp). [c6a-tape-pool-memory]
- An exception in an OpenMP loop of the post-HF code (CI sigma and diagonal, MO integral transpose, tensor scale/axpy/permute)
  reaches the caller instead of terminating the process (`OmpExceptions`, fault sites 4-10). Test "unit: an exception in
  a post-HF OpenMP region reaches the caller (CI sigma, MO transform, tape), 1 and 2 threads" (tests/test_ci.cpp).
- The same for the OpenMP loops of the coupled-cluster integral blocks and the closed-shell (ac|bd) packing (fault sites 11-15).
  Test "unit: an exception in a coupled-cluster OpenMP region reaches the caller, 1 and 2 threads" (tests/test_cc.cpp).

- Meta-GGA XC kernel analytic: `XC::response` takes libxc's second derivatives (v2rhotau, v2sigmatau, v2tau2 with the
  rho/sigma terms) for meta-GGAs without the laplacian, one kernel pass instead of two XC evaluations per product
  (`XC::analytic_kernel()` says which; laplacian meta-GGAs and a libxc without fxc keep the central difference). Used
  by the response products (TDDFT, CPKS, Z-vector) and the second-order solver's Hessian products; the solver's first
  step keeps the secant difference of issue #37. The relaxed density's third derivative is a difference of the
  analytic kernel at step 1e-5: water r2SCAN RPA relaxed dipole minus the finite field 6.4e-7 -> 5.5e-8 au, the test
  case 17 s -> 3 s. The same step change applies to LDA and GGA relaxed densities (their kernel was already analytic;
  VV10 functionals keep 1e-4): water PBE relaxed dipole minus the finite field 1.13e-8 -> 9.7e-9 au (test "tddft:
  relaxed difference dipole is dw/dF, water PBE, water cation UHF and UKS PBE"); their response products are unchanged. Tests "response: analytic meta-GGA kernel against pyscf (TPSS, SCAN, r2SCAN, M06-L; RKS and
  UKS)" (pyscf 2.15.1 `nr_rks_fxc` / `nr_uks_fxc` on DUSK's grid: at most 7e-12 relative, tolerance 1e-8), "response:
  meta-GGA kernel, step error of the central difference; the analytic kernel against it" (Richardson difference of
  DUSK's potential: 9e-12, tolerance 1e-8) and "tddft: relaxed difference dipole is dw/dF, water TPSS and r2SCAN"
  (tolerance 1e-5 -> 1e-7 au, field steps 5e-4 / 2.5e-4). [c5a-mgga-fxc]

- The XCW energy jitter (+-2e-8 Eh between iterations of a NoSpherA2 P1 run, HANDOVER "Open" item 5) is not DUSK's:
  200 Fock builds at one density are bit-identical (E and F; full and incremental J/K and Vxc; water and alanine
  def2-SVP, PBE RI and HF stored/direct/RI; 1 and all threads (16 on the head node), each bit-identical with itself, the two agreeing to 3e-12 Eh). It is NoSpherA2's XCW grid in
  single precision (`-cpu_itensor_fp32`, default on; NoSpherA2 `Src/core/options.h` l.295, used in
  `Src/core/xcw/xcw_grid.cpp` `grid_rho` and the perturbation's block products): the criterion is then a noisy function
  of D (1e-7 relative). P1 sto-3g, lambda 0.03, tight criteria: in single precision E scatters with std 1.2e-8 Eh
  (range 4.8e-8) over iterations 6-40, the commutator stays at 2e-8 and the run fails (NoSpherA2 then halves lambda
  five times, 149 s); with `-no_cpu_itensor_fp32` it converges in 8 iterations (dE 1e-11, commutator 2e-11, 5 s).
  No DUSK change; a NoSpherA2 patch that makes double the CPU default is proposed for the NoSpherA2 patch series.
  Test "slow-perturbation: 200 Fock builds at one density are bit-identical (RI, PBE, incremental on and off)" (about 20 s, so in the slow set; bit-identity holds per thread count, 1 vs all threads agree to 1e-12 only). [c1-xcw-jitter]
- `la::lstsq` refuses a NaN or Inf matrix with "lstsq: the matrix has a NaN or infinite element" before calling dgelss
  (same message for every BLAS). The "Intel oneMKL ERROR: Parameter 4 ... DGELSS" line in the fast set's output came from
  the unit test that passes a NaN on purpose; it is gone. Test "unit: lstsq refuses a non-finite matrix before calling
  dgelss (no MKL error line) and a finite system solves".
- Scalar-relativistic all-electron SCF: `Options::relativity = Relativity::X2C` (new enum in `dusk/options.hpp`) replaces
  T + V by the spin-free X2C-1e Hamiltonian (decontracted basis, modified Dirac equation with bite's `pnucp`, projected
  back; `src/x2c/x2c.cpp`, docs/x2c.md), for HF and every functional, RHF and UHF; `Options::light_speed` (pyscf's
  137.03599967994). Against pyscf 2.15.1 `sfx2c1e()` on HBr, AgH, HI (DZP-DKH, `tests/ref/dzp-dkh.gbs`; HF, PBE on
  matched grids) and HI+ UHF at most 3.4e-10 Eh (relativistic shifts -40 to -266 Eh). Refused: X2C with ECPs (either
  order), `SCF::gradient` (BITE has no `pnucp` derivative), `light_speed` not finite and > 0. Changing `relativity` or
  `light_speed` on an SCF object rebuilds H. `dusk_cli` keys `relativity=none|x2c`, `light_speed`. Not in the C API
  struct. Default `None`: nothing changes for existing callers. Tests "x2c: HF and PBE energies against pyscf sfx2c1e
  (HBr, AgH, HI; HI+ UHF)", "x2c: large c gives the non-relativistic energy ...", "x2c: general and segmented
  contractions give the same Hamiltonian ...", "x2c: refusals (ECP atoms, gradient, light_speed)"; new ctest entry
  `x2c`. [f1-x2c]
- C API (`dusk.h`, ABI-compatible: fields appended, older `struct_size` keeps working): `dusk_options` gains
  `nl_grid_level`, `grid_radial_points` and `hessian_df`; new `dusk_set_hessian_aux_basis(scf, "auto"|name)` (the auxiliary
  basis `hessian_df` needs). Double-hybrid methods (`b2plyp`, ...) are no longer refused by `dusk_set_options`: `dusk_run`
  adds the MP2 part (`dusk::double_hybrid`, exact integrals) and `dusk_result` gains `double_hybrid`, `frozen_core`, `e_scf`,
  `e_mp2_os`, `e_mp2_ss`, `e_pt2`, `e_dispersion`; `energy` is then the double-hybrid total (an old `dusk_result` struct
  gets the energy and nothing beyond its size). The refusal check in "capi: dusk_set_ecp, dusk_set_options and dusk_get_dims
  argument checks" now checks acceptance instead (the refusal is what this change removes). Tests "capi: nl_grid_level,
  grid_radial_points and hessian_df reach Options", "capi: double-hybrid result fields equal dusk::double_hybrid; an older
  dusk_result keeps working". [l1-capi-install]
- ctest `install` (label slow, `tests/install_check/run.cmake`): installs to a temporary prefix, configures and builds
  `tests/install_check` with `find_package(dusk)` and runs it, for the static library (this build) and for `DUSK_SHARED=ON`
  (a second build; the consumer is C, `capi_main.c`). [l1-capi-install]

## 2026-12-15

- `tddft` Davidson: corrections go to every guess root (at least `nroots` + 3), only the lowest `nroots` must converge.
  It converged five roots of ethylene PBE TDA without the bright pi pi* (root 3, 0.33115 Eh, f 0.555), whose Ritz value
  started above them. Test "tddft: Davidson finds a root whose Ritz value starts above the requested ones, ethylene PBE
  TDA" (fails with corrections for `nroots` roots: 0.343314 for 0.33115). It costs more products (that case 54 instead
  of 28). `TDResult::skipped` is the most imaginary roots the subspace held: a collapse keeps only real
  roots, and ethylene HF's triplet count fell to 0. [nosphera2-ci-operator]
- `tddft`: meta-GGA (finite-difference) kernel products at step 1e-5 instead of 1e-4, as the relaxed density already
  used. The step error made the products asymmetric by about 2e-8 of a residual; water r2SCAN RPA stalled at 1.8e-8
  and threw after 100 iterations at `residual` 1e-8 (NoSpherA2 TddftOccTests.WaterR2scanMatchesPyscf); at 1e-5 it
  reaches 3e-10 in 7 iterations, roots moving by at most 1.3e-8 Eh. [nosphera2-ci-operator]
- CI as an operator, for NoSpherA2's CI-XCW (fit of the CI weights to structure factors) and its `-occ` CASCI route:
  `dusk::CIOperator` (`include/dusk/ci.hpp`) keeps the setup of `ci()` (checks, integrals, strings, sigma blocks) and
  offers `sigma(c, &dh)` = (H + sum_tu dh_tu E_tu) c, `one_electron(dh, c)`, `energy(c)`, `transition_dm1(bra, ket)`
  (spin-summed <bra|E_tu|ket>), `s_squared(c)`, `state(c)` (the full `CIRoot`), `solve(nroots, guess)` (the Davidson,
  warm-started from guess vectors) and `set_Fc`. `ci()` is now one `CIOperator::solve`, the same sigma code (Knowles-Handy).
  New `CIRoot::c` (the CI vector), `CIResult::alpha_strings` / `beta_strings` (bit strings in the vector's order) and
  `CIOptions::multiplicity` (keep the roots of one S by `<S^2>`; the Davidson asks for twice as many until enough).
  Tests "ci: CIOperator gives the roots, RDMs and strings of ci(), ..." (operator vs ci() 1e-11 Eh, RDMs 1e-10, the
  one-electron term linear to 1e-14, dE/deps of a one-electron shift vs tr(dh dm1) by central differences, warm start)
  and "ci: multiplicity keeps the roots of one S, ..." (water CAS(6,6): singlets and the Ms = 0 triplets equal the
  filtered roots and the Ms = 1 roots). Existing CI tests unchanged. [nosphera2-ci-operator]
- `write_molden` takes optional occupations per spin (`Occup= %.12f`), for natural orbitals with fractional occupations;
  test "perturbation: Molden with given occupations (CASCI natural orbitals) reads back" (occupations 1e-12, the density
  sum_k n_k C_k C_k^T equals the CI's to 1e-10). Without them the file is unchanged. [nosphera2-ci-operator]
- `tddft`: RPA roots with w^2 <= 1e-6 (imaginary or zero: an instability of the reference) are skipped with a warning,
  as pyscf and occ do, instead of throwing; new `TDResult::skipped`, the states are the next real roots. Test "tddft:
  imaginary RPA roots are skipped, ethylene HF triplets" (dense and Davidson agree). [nosphera2-ci-operator]

## 2026-12-07

- SCF: second order stops at the noise floor of a model term. NoSpherA2's XCW criterion (SuperSugar, def2-SVP,
  lambda 0.67) made E scatter by +-3e-7 Eh between iterations on steps predicted to gain 1e-11 Eh, and the commutator,
  gradient and largest density change stayed at 1.2-1.8 times their thresholds for 100 iterations; the run failed and
  NoSpherA2 halved its lambda step. Now a second-order run whose steps are predicted to gain less than the noise
  (1e-10 |E|, at least 1e-8 Eh), with the energy met and the worst other criterion within 10 times its threshold,
  neither halved nor doubled for 4 iterations, and E rising by more than 10 times the predicted change at least twice in
  them, is converged; new `Result::noise_floor_limited`, the criteria where it stopped in `Result::criteria`. The
  confirmation iteration accepts the same factor. SuperSugar lambda 0.67: 8 iterations instead of three failed runs of
  100. Tests "convergence: second order stops at the noise floor of a model term" (seeded noise on E and F of water) and
  "convergence: a slow second-order descent without noise is no noise floor" (a term without response(), 69 iterations,
  not flagged). Other results unchanged: the fast suite passes, and the rule fired in no other test. [scf-noise-floor]
- tests/CMakeLists.txt takes doctest and the sources from `PROJECT_SOURCE_DIR`, so `DUSK_BUILD_TESTS` also builds inside
  a parent project (NoSpherA2). [scf-noise-floor]

## 2026-12-04

- Excited states (issue #41): `dusk::tddft` (`include/dusk/tddft.hpp`) gives TDA and RPA (CIS, TDHF, TDDFT) roots of
  RHF, RKS (singlet and triplet), UHF and UKS references with a dense or a Davidson solver (RPA: Stratmann-Scuseria-
  Frisch), chosen by the number of occupied-virtual pairs; per root the energy, length-gauge oscillator strength,
  transition density and dipole, unrelaxed and (optionally) relaxed difference density. New public Z-vector (CPHF/CPKS)
  solver `dusk::z_vector` on the response products. `dusk_cli` keys `td`, `td_roots`, `td_spin`, `td_solver`,
  `td_residual`, `td_density` and the JSON field `excited_states`. docs/user-guide.md sections 15 and 13. Tests
  "tddft: ..." (pyscf `tdscf` energies within 1.9e-8 Eh, oscillator strengths 3.4e-8; Davidson vs dense 2e-13 Eh;
  relaxed difference dipole vs finite field 1e-8 au; `tests/ref/tddft_pyscf.json` from `tools/gen_tddft_refs.py`) and
  section K of `tools/check_dusk_cli.py`. Existing results unchanged (new files only). Relaxed difference dipole against
  NoSpherA2's `ref_water_relaxed.txt` (pyscf finite field; HF, PBE, PBE0, TDA and RPA): within 2.4e-7 au, w within
  1.8e-8 Eh (`tests/ref/tddft_relaxed_pyscf.inc` from `tools/gen_tddft_relaxed_refs.py`). After review: the meta-GGA
  relaxed density takes its kernel products at step 1e-5 (new trailing argument `xc_step` of `response_products`,
  default 1e-4 = unchanged), r2SCAN relaxed dipole 3.1e-5 -> 4e-7 au off the finite field (TPSS 3e-7 -> 6e-9);
  `tddft` keeps its vectors within half of `Options::memory_mb` (batch size, dense only when it fits, capped Davidson
  space; explicit Dense over the limit throws); TPSS energies against pyscf, relaxed checks for TPSS, r2SCAN, wB97X and
  UKS B3LYP RPA (the B3LYP / wB97X ones as "slow-tddft"); BSD notice of NoSpherA2 in the copied generator.
- DFT-D3 dispersion (`include/dusk/d3.hpp`, `src/d3/`): D3(BJ) and D3(0), optional ATM term (`s9`, off by default),
  energy and analytic nuclear gradient, published parameters of 170 functionals with simple-dftd3's aliases
  (`d3_parameters(name, D3Damping::bj | zero)`). Tables from the Apache-2.0 tad-dftd3 / tad-mctc (`data/d3/README.md`,
  generator `tools/gen_d3_params.py`). `dusk_cli`: `dispersion=d3bj|d3zero`, `d3_functional`, `d3_atm`; with
  `gradient=true` also `gradient_with_dispersion`. Tests `d3: ...` against simple-dftd3 1.7.0 (`tests/ref/d3_ref.inc`,
  `tools/gen_d3_refs.py`): 28 molecules (H..U, incl. an underflowing-weight case and pairs between the cut-offs) x 4
  runs, energy 1e-10 Eh and gradient 1e-10 Eh/bohr; 249 parameter-table entries by name or alias (all but `dsdblyp` and
  `slaterdirac` D3(0), unknown to simple-dftd3); gradients against finite differences 1e-8 Eh/bohr. The vendored
  parameters.toml had OPBE-D3(0) s8 = 2.033 (BPBE's value; published 2.055) and lacked the D3(0) sets of bop, hcth120 and
  revpbe0: corrected in the generator, each checked against simple-dftd3 (`data/d3/README.md`).
- Small-molecule fixed costs (issue #30): the SAD guess solves the atoms of different kinds in parallel (one thread
  each) with stored atomic integrals (together 1/16 of `memory_mb` on top of the J/K builder; over it,
  integral-direct, silently), about 4x faster at 1 thread, at 8 to 16 threads about 15x for def2-SVP and 3 to 8x
  for def2-TZVP (alanine def2-TZVP at 16 threads: 0.23 -> 0.05 s); the XC object keeps its block buffers (one chunk, about 64 MB)
  between calls; RI-K zeroes its work arrays inside the threads. Alanine HF/PBE/B3LYP def2-SVP/TZVP at 1 to 16
  threads: 0.87 [0.84, 0.91] of the time, sucrose: no difference. Energies move by less than 1e-10 Eh (round-off of the
  atomic densities). Threaded or dsyevr diagonalisation and a parallel grid bisection were measured and not taken.
  docs/performance.md, "Small-molecule fixed costs and thread scaling"; docs/user-guide.md section 3. Covered by the
  existing guess tests ("physics: SAD and core guesses, ...", "input: atoms of one element with different shells get
  their own SAD density", "ecp: UHF doublets of the I and Ag atoms converge ...").
- RI-K in the Hessian products of the second-order solver and the stability analysis (issue #29, second part): with B in
  memory, K of dD = C_occ Y^T + Y C_occ^T is built from the factors (`JKBuilder::build_response`, B C_occ kept per
  set of reference orbitals) instead of the eigen-decomposition of dD. Sucrose def2-SVP RI HF, second order on, 8 threads:
  K per product 0.60x [0.45, 0.79] the time, the whole run 0.75x [0.72, 0.79] the CPU seconds (wall not resolved on a
  shared machine); costs nbf nocc naux doubles more memory (0.67 GB there; peak working set +0.64 GB measured), used
  only when they fit `memory_mb`, freed at the end of each `SCF::run` (`JKBuilder::release_response`). Energy
  -1.2e-11 Eh; DIIS runs unchanged. Main RI-K build examined, not changed (docs/performance-rijk.md). Test "jk: RI-K of
  response densities from factors = density path ..."; user guide section 5 [branch worktree-wf_f162c70f-cd4-4].

- BITE is a git submodule, `extern/bite-src`, pinned to f3438fc (the commit CI used), and DUSK's configure builds it as
  a CMake subproject (library only; IOMP + MKL from `DUSK_ENV_PREFIX`, macOS SYSTEM OpenMP + Accelerate; DUSK's
  compiler, build type, runtime library and ccache). Clone with `--recursive`; there is no separate BITE build or
  install step (`tools/build.sh bite` is gone, `toolchain` takes BITE's environment files from the submodule) and a BITE
  update is a submodule bump. `DUSK_BITE_PREFIX` (default now empty, was `extern/bite`) still selects an installed
  BITE, and a parent's `bite::bite` (NoSpherA2) still wins. `cmake --install` of a submodule build installs BITE into
  the same prefix. CI checks out the submodule and caches BITE's objects in ccache instead of a BITE install; on
  Windows DUSK respells BITE's `/clang:` flags (which ccache refuses) to `-Xclang -ffp-contract=off` and `-march=`,
  with byte-identical object code. A wrong `DUSK_BITE_PREFIX` now says so instead of pointing at the submodule, and a
  changed `DUSK_ENV_PREFIX` in an existing build directory stops the configure (the subproject cached the old env).
  Configure prints which BITE it uses (parent target, install directory, or submodule), warns when an old build
  directory still has the old default `extern/bite`, and on Windows without `DUSK_ENV_PREFIX` stops with a message
  naming that variable. docs/building.md. Results unchanged: the fast set passes against the submodule BITE on Windows and Linux (issue #36).
  Also checked on Windows: `tests/install_check` against an install of the submodule build with only the DUSK prefix
  given, and a `DUSK_SHARED=ON` build (`dusk.dll`, 21 `dusk_` exports, `c_api_demo` prints the static build's numbers).
- MP2, MP3/MP4 and coupled cluster faster, results unchanged (issue #12; energies within 1e-12 Eh of before): relaxed
  MP2 of benzene def2-SVP 2.4 times (1 thread) to 4.2 times (8 threads) faster, MP4 2.3 to 6.4 (its triples are
  threaded), closed-shell CCSD(T) with density 1.5 to 2.2, UHF CCSD(T) 1.3 to 2.1, under a small `memory_mb` 1.05 to
  1.5. Buffer pool for the tape, tiled permutations, packed (ac|bd) ladder (half its memory), threaded spin-orbital
  (T) energy and gradient, dgemm in the MP2 and MPn densities. Some peaks grew (benzene CCSD(T) 3.0 -> 3.4 GB). Numbers
  in `docs/performance.md`; tests "mp2*", "mpn*", "cc*", "slow-cc*", "slow-mp*" unchanged. (b9f8a1f)
  After review (2bc2a3c): the threads of the (T) gradient (CCSD(T) density with its (T) part) are capped by what
  `memory_mb` leaves, one thread holding no extra copy (before, a small `memory_mb` still gave every thread its copies);
  the canonical (T) density is threaded too; the relaxed-MP2 Lagrangian holds one reordered amplitude copy, counted
  in `memory_mb`. CH3CHO CCSD(T) (T) density 3.4 times faster than main at 8 threads.
- Double hybrids: `b2plyp`, `b2gp-plyp`, `mpw2plyp`, `dsd-pbep86` (the dispersion-free set), `revdsd-pbep86-d4` (with its
  D4), `pwpb95`, `pbe0-dh`, `pbe-qidh`, RKS and UKS. `SCF::run()` converges the SCF part (it was refused before);
  the new `double_hybrid(scf, r, {.aux_basis, .frozen_core})` in `dusk/mp2.hpp` adds the scaled opposite- and
  same-spin MP2 on the KS orbitals (exact or RI, chemical frozen core by default) and returns the total; `dusk_cli
  method=b2plyp` reports it as `energy` (new key, also for other methods: the SCF energy) and in `double_hybrid`,
  `dh_aux=` selects an RI basis. `mp2` (unrelaxed) and `df_correlation` (MP2 only) accept a double-hybrid reference;
  `SCF::gradient` and `response_products` refuse one. Functionals now carry per-component weights and libxc external
  parameters (weight 1.0 for every earlier functional: their energies are bit-for-bit those of before). DSD and revDSD
  use P86 on PZ81 as the papers, Gaussian and psi4; ORCA's P86 is on VWN5 (1.9e-3 Eh on water), and ORCA rounds PBE-QIDH.
  Against pyscf on matched grids the SCF parts agree to 1.3e-8 Eh and the MP2 parts to 2.4e-9 Eh; against ORCA (all
  but DSD/revDSD) the totals to 1.2e-8 Eh. Tests "dh: ..." and "slow-dh: double hybrids against pyscf (matched grids)
  and ORCA 6.1.1" (`tests/ref/dh_refs.inc` from `tools/gen_dh_refs.py`); docs/double-hybrids.md.
- Double hybrids, review fixes: the C API (`dusk_set_options`) and the occ input reader refuse a double-hybrid method
  (their energy would be the SCF part only); `dusk_cli` refuses `post`, `density` and `gradient` with one, and D4 on
  `dsd-pbep86` without `d4_functional=` (revDSD's D4 refusal now comes before the SCF). `d4_parameters` ignores `-` and
  `_` (`b2gp-plyp`, `pbe0-dh` find their sets). `MP2Options::density = false` gives energies only (no amplitudes or
  density kept); `double_hybrid` uses it, same energies. New `tests/ref/dh_p86vwn.inc` (`gen_dh_refs.py --p86vwn`) and
  the fast test "dh: the DSD parameters of dh_table give ORCA's DSD energies ...": pyscf with ORCA's P86 (on VWN5) and
  dh_table's DSD weights reproduces ORCA's SCF parts to 1.7e-9 Eh and MP2 parts to 4.8e-9 Eh, which ties the DSD and
  revDSD parameters to ORCA's independently entered ones.
- Nuclear gradients with an electric field and with point charges (`SCF::gradient` refused both). `electric_field` and
  `point_charges` now differentiate themselves (new virtuals `Perturbation::nuclear_gradient` and `source_gradient`,
  defaults "no gradient"); the new `SCF::source_gradient(r, term)` and C `dusk_source_gradient` give dE/dC of the
  point-charge positions (QM/MM forces); `dusk_cli` writes `point_charge_gradient`. HF and DFT, RHF/UHF, exact and RI
  J/K, ECPs (effective charges). Against pyscf 2.15.1 (qmmm.mm_charge, field via hcore and gradient hooks) 3.8e-10
  Eh/bohr, against finite differences 3.9e-10. Tests "gradient: electric field and point charges, ...", "gradient:
  field and point charges ..." (four cases), "gradient: perturbation strengths scale both gradients ...",
  "slow-gradient: field and point charges with DFT (B3LYP, PBE with ECP) ...", "capi: gradients with a field and
  point charges, ..."; references
  `tests/ref/pyscf_external_gradients.inc` from `tools/gen_pyscf_external_gradient_refs.py`. A one-electron or callback
  perturbation at non-zero strength is still refused. `SCF::set_ecp` now invalidates the last run's Result (run stamp
  0), so `source_gradient` refuses after it as `gradient` does; the terms' BITE calls follow `Options::threads`; new
  `const Options& SCF::options() const`. user-guide section 12.
- SCF robustness (HANDOVER open work 6). (1) Near-linear dependence: when the smallest overlap eigenvalue kept by
  `linear_dependence` is below 1e-6 (`Result::near_linear_dependence`), the density-change criteria are judged on the
  orthonormal-basis density X^T S D S X; the AO density amplified rounding noise by 1/eigenvalue and the two-centre
  test basis (two H 0.05 A apart, eigenvalue 1.5e-7) never converged. Now 8 iterations to tight criteria (DIIS), energy
  8.52141888 Eh with a rounding scatter of about 5e-8 Eh; `second_order = On` reaches the default criteria only (the
  noise of its full Fock builds, 3e-7 in the commutator, is above the tight 1e-7). Runs above 1e-6 are unchanged.
  New basis files `data/basis/aug-cc-pvtz.gbs`, `def2-qzvppd.gbs` (H-Ar, from pyscf); ethylene/def2-QZVPPD and
  benzene/aug-cc-pVTZ and def2-QZVPPD agree with pyscf at the same canonical threshold to 1e-8 Eh (tests "lindep: ..."
  and "slow-lindep: ...", `tests/ref/lindep_pyscf.inc` from `tools/gen_lindep_refs.py`; test "hard: near-linear dependence
  from two identical centres 0.05 A apart converges, nmo < nbf"). (2) `stability_check` accepts its lowest Hessian
  eigenpair at residual 1e-5 instead of 1e-3: at the broken-symmetry saddle of singlet UHF O2 the old acceptance took the
  zero mode of the rotation about the bond for the lowest and missed -0.073, so DIIS ended 2.1e-3 Eh above pyscf's
  minimum -149.4637690877; DIIS, Auto and On now reach it (test "solver: stability analysis takes singlet UHF O2 to
  pyscf's broken-symmetry minimum ..."). A few more response builds per analysis. docs/crosscheck.md, "Update 2026-12-04".
  Amended after review (2026-12-05): the orthonormal density measure now applies below a kept eigenvalue of 1e-4, no
  longer tied to the 1e-6 warning flag (threshold 1e-6 on the two-centre basis, kept 1.4e-6, still stalled at 8e-6 rms;
  now 8 iterations); the hard test runs 1e-7, 1e-6, 1e-11 and checks the 1e-5 energy against pyscf
  (`tests/ref/lindep_dup_pyscf.inc`, `tools/gen_lindep_refs.py dup`: -3.9e-12 Eh). The 5e-8 Eh quoted above is DUSK's own
  scatter: pyscf differs by 1.1e-6 Eh at s = 1.5e-7 and 4.6e-7 Eh at 1.4e-6. Of the fast tests only "input: per-atom shells" (kept 1.2e-5) falls between 1e-6 and 1e-4: energy and iteration count
  identical with either measure (slow tests not probed). More response builds at minima
  as well (water 8 to 12, alanine 25 to 30, CH3 9 to 19, counted in the review). "lindep: ..." cases run with
  `JKMethod::Direct` (Auto stored 4.4 GB for ethylene); the stability line at verbosity 1 labels with the new residual;
  the two basis files carry their literature references and pyscf's Apache-2.0 attribution.
- MP2 on an ROHF reference (the correctness sweep found `mp2` refusing it): `mp2` and `df_correlation` (with
  `open_shell`) accept a converged `Reference::RestrictedOpen` HF result and compute the semicanonical ROHF-MP2 (RMP2 of
  Knowles et al. 1991 = ROHF-MBPT(2) at second order), the definition of pyscf 2.15.1 (`mp.MP2` on ROHF = `romp2.ROMP2`)
  and ORCA 6.1.1 (`! ROHF MP2`): spin Fock matrices diagonalised within the occupied and virtual orbitals of each spin,
  UMP2 doubles in those orbitals plus the singles sum_ia (F^s_ia)^2 / (e_i - e_a); frozen core = lowest semicanonical
  orbitals per spin. Energies only: `relaxed = true` and fitted CCSD throw, `D_unrelaxed` stays empty. New
  `MP2Result::e_singles`, `DFCorrelationResult::e_mp2_singles` (0 for RHF/UHF); driver keys `e_singles` /
  `e_mp2_singles`, `reference=rohf post=mp2,df-mp2`. The ROHF solver is not touched (only its orbitals and Fock
  matrices are read), but ROHF-MP2 is only as trustworthy as that experimental ROHF reference (`src/scf/rohf.hpp`);
  Lukas agreed on 2026-12-05 to build on it. Against pyscf and ORCA (CH3, NH2, OH, O2 triplet, def2-SVP, frozen core 0 / chemical core,
  conventional and fitted): within 2.8e-12 Eh of pyscf, 1.4e-10 Eh of ORCA (tolerance 1e-9). Tests "mp2: ROHF reference
  ..." and "mp2: ROHF-MP2 of a closed shell is RHF-MP2" (`tests/ref/rohf_mp2.txt`, `tools/gen_rohf_mp2_refs.py`),
  section N of `tools/check_dusk_cli.py`; docs/user-guide.md "MP2 on an ROHF reference", docs/crosscheck.md.
- AutoAux (`auto_aux`) now gives the auxiliary basis of ORCA 6.1 and pyscf. It had l_max,aux = max(2 l_occ, l_occ + l_max +
  l_inc) instead of the paper's max(2 l_val, l_max + l_inc), so every element from Li on got up to l_val extra angular
  momenta (water cc-pVDZ: a g shell on O, 9 functions; DF-MP2 7.4e-6 Eh and DF-CCSD 8.5e-5 Eh off pyscf and ORCA). l_val is
  now the highest occupied l (K and Ca: 1, they had 2; Cs and Ba: 2, they had 3) and, as in the paper and ORCA, that of the
  valence outside an ECP when `Molecule::ncore` is set (pass `scf.molecule()` after `set_ecp`): def2 Rb, Sr, Cs, Ba 1,
  Ag, I, Au 2. The undocumented cap "a_eff > 1e7: largest product exponent" for l > 2 l_val is gone (not in the paper or
  pyscf). Water def2-SVP: 151 functions (was 160), RI-JK error 1.10e-5 Eh (was 2.69e-6; def2-universal-jkfit 5.60e-5).
  Test "jk: AutoAux against pyscf, shell by shell, ..." (61 element/basis pairs, 3381 shells, `tests/ref/autoaux_pyscf.txt`
  from `tools/gen_autoaux_refs.py`; ORCA agrees on 17 of them, see `tests/ref/README.md`).
- New program `dusk_cli` (`examples/dusk_cli.cpp`): every calculation of the public headers (SCF, DFT, RI, ECP, field,
  point charges, D4, EEQ, gradient, MP2 / MP3 / MP4(SDQ) / MP4 / CCSD / CCSD(T), DF and local correlation, unrelaxed
  and relaxed densities with their dipoles and Mulliken charges, density dump, Molden) from `key=value` arguments or an
  input file, one JSON object out; unknown keys are errors. docs/user-guide.md section 13. Checked by
  `tools/check_dusk_cli.py` (783 comparisons against pyscf, ORCA, dftd4 and finite differences, none outside its
  tolerance); not part of ctest [branch worktree-wf_e1fcca6e-9da-1].
- `Result::ignored_options`: the stabiliser and DIIS options set away from their defaults that a run did not use because
  the second-order solver (or SOSCF) took every step; the warning of 70e14a8 is printed from the same list. A run that
  took no step at all (stopped on its first iteration) no longer claims it used only the second-order solver. Energies
  unchanged. Test "solver: options the second-order solver ignored are reported in Result::ignored_options".
- DFT grid for heavy elements (HANDOVER open work 12): `make_grid` has six rows for the radial count; Rb-Xe get
  70 / 90 / 110 / 130 / 200 radial points on levels 1 to 5, Cs-Rn 90 / 110 / 130 / 150 / 200 (were 50 / 70 / 90 / 130 /
  200, as K-Kr still are). Radial error of a spherical atom on level 1 / 3: Hg 1.1e-3 -> 3.7e-6 / 3.7e-6 -> 2.0e-7 Eh,
  now no larger per atom than a light atom's on the same level. The weight cutoff 1e-15 / Z^3 now starts after Ne (was
  after Ar): Cl and Ar lost up to 6e-8 Eh on level 5, 2.4e-7 with 400 radial points. H-Ne grids are bit-identical; H-Kr
  radial counts unchanged. Angular orders not changed (the 1e-5 Eh angular error of CCl4 and [PdCl4]2- on levels 3 and 4
  is not specific to heavy atoms). Measurements and the list of moved test energies: `docs/crosscheck.md`, "Grid for
  heavy elements, rows 5 and 6"; DUSK matches pyscf for all-electron Hg, Pd, AgH, HI, HgH2, CH3I to 3e-10 Eh on
  converged grids.
- SCAN (open work 10): converged value for water/def2-SVP is -76.3273499 (+-1e-7); DUSK with 400 radial points is 5e-8
  from pyscf (600, 5810); level 5 is 2.3e-5 Eh short, libxc 6.2.2 vs 7.1.2 is not a cause. Test "slow-reference: SCAN
  water/def2-SVP with 400 radial points against pyscf's converged grid". `examples/run_scf` reads `DUSK_ECP` and
  `DUSK_TIGHT`.
- New `dusk::response_products` (`include/dusk/response.hpp`, issue #40): the first-order Fock / Kohn-Sham matrix change
  (J, exact exchange with the functional's coefficients incl. range separation, XC kernel) for trial densities, restricted
  singlet and triplet and unrestricted, non-symmetric trials included (K through bite's `nonsymmetric_k`; RI-K from the
  whole fitted tensor, refused above the memory limit), with the SCF's own builders and grid. Meta-GGA and VV10 kernels
  by central difference (step error about 1e-9 relative). `tests/test_response.cpp`: TDA/RPA excitation energies against
  pyscf to 1e-8 Eh closed-shell and 2e-8 Eh open-shell (HF, LDA, GGA, hybrids, RI), 2.5e-7 (wB97X), 6e-7 (TPSS), 4e-6 (r2SCAN); docs/crosscheck.md.
- Internal: `JKBuilder::build_nonsymmetric` (Direct, Stored, spilled, RI); the host callback of `set_jk_builder` refuses it.
- Internal: the RI builder computes K for at most the number of densities its per-thread buffers were sized for (1
  restricted, 2 otherwise) per pass; a longer list (MP2 relaxed density: 2 on a restricted reference; response trials)
  is split, so `memory_mb` holds. Results change by rounding only.
- CASCI and full CI (`dusk::ci`, `include/dusk/ci.hpp`, issue #42 items 1-4): active space from a frozen core count,
  active orbitals, electrons and spin on any restricted reference (RHF, ROHF, RKS); determinant CI over alpha/beta
  strings with a direct (Knowles-Handy) sigma and a thick-restart Davidson for several roots at fixed Ms; per root the
  energy, `<S^2>`, alpha/beta/spin-summed RDM1 and RDM2 (pyscf's and NoSpherA2's `CiRdm2` convention), the AO spin
  densities with the core, natural orbitals and occupations; `rotate_rdms` for the natural-orbital basis NoSpherA2's
  `.ci_rdm2` needs (user guide, "CASCI and full CI"). CI vectors and string tables must fit `Options::memory_mb`
  (refused otherwise); 2 frozen_core + active_electrons must be the reference's electron count. New
  `SCF::perturbation_count()`.
  Against pyscf 2.15.1 (7 cases, `tools/gen_ci_refs.py`): energies within 6.2e-11 Eh, RDM elements within 1.9e-9.
  Tests "ci: ..." and "slow-ci: ...". Not done: item 5 (CI-XCW: perturbed CI energy and its density derivative), the
  NoSpherA2 `tests/ci_occ/` cases.
- Incremental XC potential (issue #28): on the SCF's incremental iterations Vxc is the previous Vxc plus its change,
  with a function's part of a grid block's change left out below a rigorous bound of 1e-12 per element; a full pass
  follows once the tracked bound (`dft::XC::incremental_bound`) exceeds 1e-9. Density and E_xc stay full, so E_xc of
  a density is unchanged; converged energies moved by < 1e-9 Eh (5e-10 on gly15 at default convergence, < 1e-10 at
  tight; 3.6e-12 on water/alanine tests). The state is kept only with `incremental_fock` and counted against the AO
  cache's share of `memory_mb`. Sucrose def2-SVP: XC 1.18x (PBE) and 1.14x (r2SCAN) faster; alanine def2-TZVP B3LYP: no
  difference (`docs/performance-xc.md` (C)). Off with `incremental_fock = false`. Tests "dft: incremental Vxc has the
  same E_xc and stays within its bound", "dft: incremental Vxc falls back to a full pass once its bound passes 1e-9",
  "dft: SCF energies with and without the incremental Fock build (J/K and Vxc) agree" [branch of issue #28].
- MP4 unrelaxed density (`mpn`, issue #46 follow-up): checked, not changed. Its occupied-occupied and virtual-virtual
  blocks were already the fixed-orbital derivative of the orbital-invariant MPn energy (full t3 t3 blocks of the
  triples, not the diagonal-only form): finite differences within 6e-13 a.u. for MP3, MP4(SDQ) and MP4; the
  diagonal-only variant would miss them by 4.7e-5 and ORCA by 4.6e-5 in the occupations. Test "mpn: oo and vv density
  blocks are the derivative of the orbital-invariant MPn energy".
- CCSD(T) density (`triples_density`): the occupied-occupied (T) block reads t and z of every triple kept from the
  energy loop instead of computing each triple three more times, when they fit what `Options::memory_mb` leaves after
  the tensors the path holds (`CCResult::triples_kept`)
  (2 v^3 doubles per occupied triple i<j<k, spin orbitals; otherwise the old recomputation, one line at verbosity >= 1).
  Same density to 1.5e-21 (test "cc: triples density with the triples kept equals the recomputed one"). Water dimer
  cc-pVDZ, 2 frozen: the (T) step 0.57 [0.34, 0.79] of its old time, the whole call 0.68 (n = 5, loaded machine),
  peak memory 1.6 -> 4.9 GB (`docs/performance.md`).

## 2026-12-03

- Unrelaxed CCSD(T) density (`CCOptions::triples_density`, issue #46): now the fixed-orbital derivative of the
  orbital-invariant (semicanonical) (T), with occupied-occupied and virtual-virtual off-diagonal (T) blocks: the density
  of pyscf `ccsd_t_rdm_slow` / `uccsd_t_rdm` with `for_grad=True` and of ORCA AUTOCI-CCSD(T). Water cc-pVDZ (NoSpherA2's
  geometry, all electrons): natural occupations within 9.6e-13 of pyscf and 5.8e-7 of ORCA 6.1 (the old density: 1.05e-4
  off ORCA; smallest occupation 4.77e-5, was 1.26e-4). Why: the canonical (T) formula with the Fock diagonal is not
  invariant to occupied-occupied / virtual-virtual rotations; the invariant (T) is, and finite differences
  (`tools/check_cc_t_invariance.py`, pyscf only; test "cc: triples density water RHF is the derivative of the
  semicanonical (T) for an oo/vv coupling") show each density is the derivative of its own (T) definition (3e-12, 6e-12),
  the two differing by 2.6e-5 to 2.0e-4 in Tr(D V). New `CCOptions::triples_semicanonical` (default true; false = the old
  density). `frozen_orbital_perturbation` now evaluates (T) in the semicanonical basis of f + V. `D_relaxed` unchanged
  (invariant vs canonical route 1.9e-12; the invariant one no longer needs the degenerate-orbital check). Cost: the
  density's (T) step does a second pass over the triples (~3x the (T) energy). NoSpherA2's pinned gap test
  (`CcsdDensity.DuskTriplesDensityIsTheFixedOrbitalOne`) and `ccsd_t_occ_water.good` must change. Tests "cc: triples
  density ..." and "cc: relaxed-density triples is the same for the invariant and the canonical (T) density"
  [branch issue-46-triples-density].

## 2026-12-02

- Local CCSD density (issue #10): the 1e-3 au dipole error of the truncated local CCSD density (water dimer, lno 1e-6)
  is an inherent truncation error of its singles (t1 / Lambda1) terms, not a bug (analysis in `docs/HANDOVER.md`,
  stage 5a). New opt-in `LocalCorrelationOptions::density_singles_correction` (default off) fills
  `LocalCorrelationResult::D_ccsd_corrected` with a model-singles correction of the occupied-virtual block: water dimer
  dipole error 1.13e-3 -> 2.8e-4 au (lno 1e-6) and 1.55e-4 -> 4.2e-5 au (1e-7), but worse at some loose settings
  (water lno 1e-5 2.0e-4 -> 1.2e-3 au): experimental. `D_ccsd` and all energies unchanged. Tests "local: unrelaxed ..."
  and "slow-local: unrelaxed local densities, water dimer" (now also lno 1e-7 and pinned truncation errors).

- `dusk::localize_occupied` (issue #10): Foster-Boys on the UHF OH alpha orbitals no longer throws "the Jacobi sweeps
  did not converge". The sweeps had stalled at a saddle point whose unstable direction mixes several orbital pairs;
  near a stationary point a second-order step on the whole orbital Hessian now leaves it, and convergence requires
  that neither a pair rotation nor that step raises the functional by more than `conv` (`LocalizeOptions::conv`
  documentation updated). OH alpha / beta Boys and Pipek-Mezey agree with pyscf 2.15.1 within 1.9e-9
  (`tools/gen_local_uhf_refs.py`); closed-shell results unchanged. Test "local: per-spin Foster-Boys and Pipek-Mezey of
  OH match pyscf".

- SCF: a `Convergence::energy` below the resolution of the total energy (1000 x machine epsilon x |E|, 7.1e-11 Eh for
  alanine) is met at that resolution once the other four criteria hold; new `Result::energy_resolution_limited`
  records it, verbosity >= 1 prints a note. Before, such a run converged only when dE happened to be 0.0: `bench_post`
  RHF alanine/def2-SVP (energy 1e-13) failed "SCF not converged" on the cluster and needed 83 iterations here
  (2 threads), now 24; energy -321.5668844174412, 1.2e-11 Eh from pyscf 2.15.1 (conv_tol 1e-12). Runs with a
  reachable energy threshold are unchanged; bench_post water/alanine RHF and UHF e_hf within 6.5e-12 Eh of before,
  MP2 within 5.4e-13 Eh. Tests "convergence: an energy threshold below the energy's resolution ..." and
  "slow-convergence: alanine RHF/def2-SVP with bench_post's ..." [issue #38, branch issue-38-scf-convergence].

- New `Result::run_stamp` (`std::uint64_t`): a number every `run()` sets, different for every `run()` of every `SCF`
  object in the process (0 = not returned by `run()`). `SCF::gradient` and `dusk_nuclear_gradient` now refuse a
  `Result` that is not the one of the same object's last `run()` (`std::invalid_argument` naming the run stamp; before,
  only the basis size, electron counts and reference were compared, so the `Result` of another geometry in the same
  basis, or of an earlier run with another method, was differentiated silently), and a run after which a perturbation
  was added or its strength changed (`std::logic_error`; before, the strengths at the time of the `gradient` call were
  checked, not those of the run). The ROHF refusal now says why. Tests "gradient: the run stamp accepts the last run's
  Result only", "gradient: unsupported combinations throw", "capi: dusk_nuclear_gradient ..." [issue #34, branch
  issue-34-rohf-stamp]. ROHF / ROKS gradients are still not implemented (see `docs/HANDOVER.md`).

- No code change: the ~1e-8 Eh noise of HSE06 energies along a geometry scan (found with the #34 gradients) is libxc's
  `gga_x_wpbeh`, whose reduced-gradient scaling jumps at s = 1; pyscf shows it too (water def2-SVP, quartic-fit RMS
  residual DUSK 4.5e-9 Eh, pyscf 2.3e-8 Eh; PBE0 and wB97X 1e-13). Analysis and a reproducer for a libxc issue in
  `docs/HANDOVER.md` [branch issue-hse06-noise].

- Meta-GGA SCF (r2SCAN, TPSS, ...): the optimal-damping first step takes the XC kernel as the secant over D +- 0.1 of the
  Roothaan step instead of the local finite difference, whose curvature can have the wrong sign along such a long step
  (issue #37: r2SCAN alanine def2-TZVP took the whole step, E rose 7.1 Eh and the run went to TRAH; 37.4 s on the cluster
  against 1.4 s PBE). Now 14 DIIS iterations, WSL 2 threads 152.8-155.1 s -> 11.76-11.91 s (n = 3), energy changed by
  4.3e-11 Eh. `XC::response` / `FockModel::response` take an optional secant length; LDA, GGA and VV10 ignore it, so
  HF, LDA and GGA runs are unchanged. Tests "dft: XC response with a secant length ..." and "slow-convergence: alanine
  r2SCAN/def2-TZVP ..." [issue-37-r2scan-speed].

## 2026-12-01

- `dusk::cc` on an unrestricted reference evaluates the coupled-cluster equations per spin block (new file
  `src/post/cc_uhf.cpp`; `CCOptions::spin_adapted`, default true, now selects it; false gives the spin-orbital path as
  before). Same CCSD and (T) energies and density (within 9e-14 Eh, 2e-15 Eh and 6e-13 against the spin-orbital path),
  CH3 def2-TZVP CCSD(T) + density 9.75 s -> 1.55 s and 1.5 GB -> 0.3 GB. Tests "cc: spin-blocked equations ..."
  (also "slow-cc: ..."); the test "cc: spin_adapted has no effect on an unrestricted reference" is gone
  [issue #12, branch issue-12-uhf-blocks]. A UHF job with `triples_density` or `frozen_orbital_perturbation` still
  runs the spin-orbital path (test "cc: a UHF job with triples_density or frozen_orbital_perturbation is not run on
  the spin-blocked path").
- New: orbital-relaxed CCSD and CCSD(T) one-particle density, `CCOptions::relaxed_density` -> `CCResult::D_relaxed`
  (issue #3). Its dipole is the finite-field derivative of the CCSD / CCSD(T) energy (2e-9 a.u., water RHF and OH UHF,
  with and without frozen core). Nothing changes without the option. Tests "cc: relaxed-density ..." and
  "slow-cc: relaxed-density ..." [issue-3-relaxed-density].
- Local correlation, stage 5 (issue #10): (a) `LocalCorrelationOptions::density` (default off): unrelaxed local MP2
  and CCSD one-particle densities for closed shell (`r.D_mp2`, `r.D_ccsd`); without truncation equal to the densities
  of `dusk::mp2` / `dusk::cc` (largest element 4e-16 water, 7e-16 water dimer; dipole 1.4e-14 au), electron count
  exact. (b) `LocalCorrelationOptions::open_shell` (default off) with `LocalizeOptions::spin` (default -1 = closed
  shell only): UHF references, spin-orbital clusters, MP2 / CCSD / (T); without truncation equal to canonical UHF
  within 1.4e-16 Eh (OH, CH3). (c) `aux_basis` for the open-shell path and `DFCorrelationOptions::open_shell`
  (fitted UHF MP2 / CCSD / (T), within 5.2e-11 Eh of pyscf, `tools/gen_df_uhf_refs.py`, `tests/ref/df_uhf_pyscf.txt`).
  Unsupported combinations (density with aux_basis or open shell, open shell with domains) throw. `dusk::cc` gives
  the same numbers as before (its spin-orbital and closed-shell solvers were split into callable pieces). Tests
  "local: unrelaxed ...", "local: open-shell ...", "local: density-fitted open-shell ..." and four "slow-local: ...".
- Local correlation, stage 4 (issue #10): density fitting. New `dusk::df_correlation` (`include/dusk/df_corr.hpp`):
  closed-shell RI-MP2, DF-CCSD and DF-(T) energies on an exact-integral RHF, against pyscf 2.15.1 with the same
  auxiliary basis file within 2.4e-11 Eh (`tools/gen_df_refs.py`, `tests/ref/df_corr_pyscf.txt`).
  `LocalCorrelationOptions::aux_basis` fits the local calculation (local fitting domains with `domain_threshold`);
  zero thresholds reproduce `df_correlation` within 2e-14 Eh. The full-molecule MP2 of `local_correlation` is now the
  canonical MP2 turned to the localised orbitals (exact, non-iterative; its numbers change at the 1e-13 level).
- Local correlation, stage 3 (issue #10): per-cluster (T) for `dusk::local_correlation`
  (`LocalCorrelationOptions::triples`, result `e_triples`), partitioned to the central localised orbital; without
  truncation equal to the canonical (T) within 8e-16 Eh. `dusk::cc`'s closed-shell (T) now builds W through a shared
  function (same operations, same numbers; cc tests pass by name).
- Local correlation, stage 2 (issue #10): cluster construction for `dusk::local_correlation` with strong-pair
  selection (`LocalCorrelationOptions::pair_threshold`) and atomic domains for the cluster integrals
  (`domain_threshold`), both off by default; cluster sizes in the result (`n_occ`, `n_bf`, `n_atoms`,
  `pair_energies`). Zero thresholds reproduce canonical MP2 / CCSD within 6e-14 Eh. Size series on n-alkanes (C2-C6,
  def2-SVP) in `docs/HANDOVER.md`: no speed-up over `dusk::cc` at these sizes. Bench program `dusk_local`
  (`bench/bench_local.cpp`), alkane geometries `bench/geom/alkane_c*.xyz`.
- Local correlation, first stage (issue #10, branch `issue-10-local-cc`): `dusk::localize_occupied` (Foster-Boys,
  Pipek-Mezey) and `dusk::local_correlation` (closed-shell cluster-in-molecule MP2 / CCSD with local natural orbitals,
  `include/dusk/local.hpp`). New functions only; `dusk::mp2` and `dusk::cc` give the same numbers as before (the
  closed-shell CCSD solver was split into callable pieces). Without truncation the local energies equal canonical MP2
  and CCSD within 7.4e-13 Eh. No occupied domains yet: slower than canonical, small molecules only. Tests "local: ..."
  (suite `local`) and "slow-local: ...".
- MP3, MP4(SDQ) and MP4 (issue #4, branch `issue-4-mpn`): `dusk::mpn` (`include/dusk/mpn.hpp`) gives the energies and
  the unrelaxed one-particle density as ORCA's AutoCI defines it (what NoSpherA2 reads for `mp3`, `mp4(sdq)`, `mp4`),
  RHF and UHF, with frozen core. Test "mpn: ..." against `tests/ref/orca_mpn.json` (ORCA 6.1.1, water RHF with and without
  frozen core, OH UHF, def2-SVP): energies within 3e-8 Eh, dipole within 8e-7 a.u., natural occupations within 1e-8.
  Internal: the spin-orbital integral setup and `triples_energy` of `cc.cpp` are shared through `cc_internal.hpp`.

- Warning for a nearly singular overlap matrix (issue #18, no numerical change): when the smallest overlap eigenvalue kept by
  `Options::linear_dependence` is below 1e-6, `Result::near_linear_dependence` is set (value in
  `Result::smallest_overlap_eigenvalue`), one line is printed at `verbosity` >= 1 and, if the SCF then does not converge, a
  second one; both advise `linear_dependence = 1e-5`. Test "hard: near_linear_dependence is set for the two-centre s-g basis,
  not for water/def2-SVP".

- Fixes from the review of #34, #35, #12 when merging them: `SCF::gradient` throws after `set_jk_builder` (it would
  differentiate DUSK's exact integrals, not the host's J/K) and for VV10 and laplacian functionals (their terms are not
  in `XC::gradient`); `dusk::cc` on an RHF reference with `triples_density` or `frozen_orbital_perturbation` runs the
  spin-orbital equations (the closed-shell path ignored both: it returned the CCSD density and the unperturbed
  energies). Tests "gradient: unsupported combinations throw", "cc: an RHF job with triples_density or
  frozen_orbital_perturbation is not run on the closed-shell path" (replaces a case that compared a path with itself).
  Needs BITE e74ca0e or newer (`ao_shell_radii` with a derivative order, #35).
- No behaviour change, measurements only (issue #20): TiO triplet from a core guess without ADIIS converges on a saddle
  point, `stability_check` goes on to pyscf's ground state; N2 at 2.2 A UHF has several stationary points, where
  `stability_check` ends depends on the path (list in `docs/conventions.md`). Tests "slow-solver: TiO triplet, core guess
  without ADIIS ...", "solver: N2 at 2.2 A, UHF with second order and stability_check ...", and the second `run()` in
  "solver: stability analysis follows a saddle point at most twice ...".
- VV10 non-local correlation and laplacian-dependent meta-GGAs (issue #35, branch `issue-35-vv10`). Functionals that
  threw "not supported" now run: new aliases `vv10`, `lc-vv10`, `wb97x-v`, `wb97m-v`, `b97m-v`, `scan-l`, `r2scan-l`, and
  every libxc name with a VV10 term or the density laplacian (`mgga_x_br89`, ...). VV10: energy and Fock contribution in
  every iteration, b and C from libxc, on a second grid `Options::nl_grid_level` (new; 0 = two levels below `grid_level`).
  Laplacian: AO second derivatives from `bite::ao_values` order 2. Still refused, now with the reason: Yukawa range
  separation, functionals without energy or potential in libxc (`gga_x_lb`; such names were accepted before), two
  VV10 components. Against pyscf 2.15.1: water totals of the five VV10 aliases within 2.3e-8 Eh (B97M-V 4e-9 against
  pyscf's finest grid), Ar2 interaction energies within 1.1e-7 Eh; E_xc of BR89 2e-8 Eh from libxc on pyscf's grid.
  Tests "dft: VV10 ...", "dft: laplacian ...", "dft: UKS equals RKS for VV10 and laplacian functionals", "slow-dft: VV10
  ...", "slow-dft: laplacian ..."; references from `tools/gen_vv10_refs.py`. Not in the C API: `nl_grid_level` (default
  used). Not verified against another program: SCF energies of SCAN-L and r2SCAN-L (pyscf refuses them).
- `dusk::cc` on a restricted reference runs closed-shell spin-adapted equations (new option `CCOptions::spin_adapted`,
  default true; false gives the spin-orbital equations as before). Same energies and density (within 3e-13 Eh and
  9e-13 against the spin-orbital path), water def2-TZVP CCSD(T) + density 40 s -> 0.24 s and 3.4 GB -> 0.1 GB. The
  unrestricted path is 8 times faster (CH3 def2-TZVP 78 s -> 9.5 s, 6.0 -> 1.5 GB) from leaner tensor kernels; MP2 on
  a restricted reference needs about half the memory. Numbers and what is still slow: `docs/HANDOVER.md`,
  "Correlated methods". Tests "cc: closed-shell equations reproduce the spin-orbital ones ..." (also "slow-cc: ..."),
  "cc: einsum and the tape reproduce their first versions ...", "cc: the tensor kernels reproduce their first
  versions ..." [issue #12, branch issue-12-cc-speed].

## 2026-11-29

- DEFAULT CHANGE: `Options::soscf` is false again (also `dusk_options_default`). The SOSCF rung cost 17 to 31 % SCF time
  for PBE and B3LYP on alanine and sucrose (more iterations; `docs/performance-cluster.md`), so it is an opt-in keyword:
  `soscf = true` gives NoSpherA2's ladder Roothaan < DIIS < SOSCF < TRAH. `damping_eases` stays on. Test "convergence:
  alanine ..." pins both paths.

## 2026-11-27

- `set_basis_directory` and `load_basis` share the directory under a mutex (review-round2 item 16: a data race when both ran
  at once). Test "unit: set_basis_directory while another thread loads bases". `examples\run_scf` also reads DUSK_METHOD,
  at once). Test "unit: set_basis_directory while another thread loads bases". `examples
un_scf` also reads DUSK_METHOD,
  DUSK_GRID, DUSK_AUX (RI-JK) and DUSK_SOSCF.
- REVERTED: the scaled L-BFGS seed of SOSCF (gamma = s.y / y.D^-1.y, entry below). On CH3 UKS/LDA, grid level 5, RI-J it
  sent SOSCF to a point the quadrature puts 6e-8 Eh below the SCF solution, with a commutator of 9e-2, where neither TRAH nor
  DIIS converged (slow test "slow-dft: reference energies against occ_dft.json"); capping gamma at 1 did not help, the
  unscaled seed (NoSpherA2's) converges there in 9 iterations. Alanine back to PBE 23 / B3LYP 19 iterations.
- C API: `dusk_create_shells` / `dusk_shells` take the orbital basis (and optionally the auxiliary basis) as shells per atom,
  for C, Fortran or Python hosts with their own basis library, built through `dusk::Input` like a C++ host's. Test "capi: a
  basis given as shells equals the bundled file, with and without density fitting" (bit-identical energies, malformed
  shells refused with a message).
- The level shift raises the virtual space of the orbitals of the last diagonalisation (S - S C_o C_o^T S, NoSpherA2's
  S C_v C_v^T S), not S - S D S of the density: under damping D is a mix and not idempotent, and the shift reached into the
  occupied space. Damping 0.8 with a 1 Eh shift (NoSpherA2's `slow_conv`): water 37 -> 26 iterations, stretched water
  66 -> 44 (test "solver: a fixed damping eased as NoSpherA2 does"); P1 XCW lambda 0 with `slow_conv` 35 -> 27 (occ 25).
  The ROHF shift has the same form and was left as it is (its code carries the do-not-touch warning).
- Hand-overs to SOSCF/TRAH take their first step in the same iteration also after a difference Fock build (exact to ~1e-11
  Eh, the steps are judged at 1e-8), unless model terms were evaluated incrementally in that iteration. Alanine HF/def2-SVP
  14 -> 13 iterations.
- The eigensolvers of the SCF step (`la::eigh`, also inside `solve_fock`, and `la::lstsq`) run with one MKL thread up to
  dimension 1000 (`la::kSerialDim`; `DUSK_SERIAL_DENSE=<dim>` overrides it for measurements). Threaded dsyevd waits at every
  barrier: sucrose HF/def2-SVP at 8 threads, diagonalisations of one run 2.15 s threaded, 0.12 s serial (measured on a host
  loaded by another job); the gemms stay threaded (they gain: 0.21 s against 0.30 s serial). NoSpherA2's SCF runs these serial
  too. `examples\run_scf` reads `DUSK_VERBOSITY` and `DUSK_THREADS`.
- DFT grid: the Becke cell products visit the other atoms nearest-first and stop below 1e-30, instead of the full O(natom^2)
  product per point. Sucrose level 3: point count, weight sum and a smooth integral equal to 16 digits (test "dft: Becke
  weights of sucrose ..."); gly15 (108 atoms) grid build 5.44 -> 1.74 s at level 3, 2.69 -> 0.86 s at level 2 (test
  "slow-dft: grid build time of gly15", report only; measured beside another 12-thread job).
- An exception inside the XC quadrature or the RI-K half transform (bad_alloc of a per-thread buffer, a throwing XC
  body) reaches the caller of `SCF::run` instead of terminating the process (`src\core\omp_exceptions.hpp`; review-round2
  item 9). The XC loop also clears its per-block flag before each block, so a failed block cannot be scattered from a
  stale buffer. Test "unit: an exception inside an OpenMP loop reaches the caller".
- SOSCF: the L-BFGS seed diag(h)^-1 is scaled every step by gamma = s.y / y.diag(h)^-1.y of the newest curvature pair
  (Nocedal & Wright 7.20); NoSpherA2's SOSCF does not scale it. Alanine zwitterion def2-SVP RI: PBE 23 -> 18 iterations,
  B3LYP 19 -> 16; hard HF cases: methyl/TZVP 15 -> 14, TiO 29 -> 27, stretched water 18 -> 19, O2 and F- unchanged.
- DEFAULT CHANGE: NoSpherA2's ladder Roothaan < DIIS < SOSCF < TRAH is the standard (`Options::soscf` now true). A cold
  start hands over to SOSCF once the commutator is below 3.3e-3, to TRAH when SOSCF gives up or DIIS is stuck or lost; warm
  starts go to TRAH. Hand-overs whose natural orbitals reproduce the density of a full Fock build take their first step in
  the same iteration (saves one Fock build per hand-over). Cost against DIIS alone, alanine zwitterion def2-SVP RI: PBE 23
  vs 16 iterations, B3LYP 19 vs 14 (test "convergence: alanine ..." pins both). `soscf = false` gives the old behaviour.
- DEFAULT CHANGE: a set `damping` follows NoSpherA2's dynamic damping (`Options::damping_eases`, default true): times
  0.75 per tenfold fall of |dE|, off below 10 x the energy threshold or at `damping_off`. Damping 0.8 (NoSpherA2's
  `slow_conv`): 45 -> 25 iterations on water, 45 -> 24 on stretched water (test "solver: a fixed damping eased as NoSpherA2
  does"); P1 XCW lambda 0 with `slow_conv` 45 -> 35 (NoSpherA2's own SCF 25). Also in the C API (`damping_eases`).
- C API: `dusk_set_strength` with an index out of range returns `DUSK_ERR_INVALID_ARGUMENT`, as `dusk.h` says (was
  `DUSK_ERR_FAILED`; review-round2 item 15). Test "capi: errors do not crash and leave a message".
- SAD guess: the atomic densities are cached per element, shell set and ECP instead of per element. Two atoms of one
  element with different shells (a per-atom basis through `BasisInput::atoms`) shared one block: the second got the
  first's density, and read past its end when its block was larger (review-round2 item 11). Test "input: atoms of one
  element with different shells get their own SAD density" (fails on the old code in both orders).
- Host-independent input interface `include\dusk\input.hpp` (`Input`, `BasisInput`, `ElementEcp`, `InputTerm`, `make_scf`):
  an SCF job as plain data for any host program, model terms included. Test suite `input`. [a994846]
- Replaced the first NoSpherA2-specific interface (`dusk::nosphera2`), which mirrored NoSpherA2's settings struct inside
  DUSK. [a994846]
- ROHF O2 triplet test passes on agreement with ORCA's saddle point; the stability analysis going on to the lower ROHF
  minimum is checked for doing so. [4e21fb3]
- ORCA 6.1.0 references for ROHF and the stability analysis (`tools\orca_solver_refs.py`, `tests\ref\orca_solver.json`):
  ROHF methyl, UHF O2, stability following of stretched H2 and water agree to < 1e-9 Eh. [e777b7d]
- Solver features of NoSpherA2's SCF_solver: stability analysis with instability following, confirmation iteration,
  SOSCF, rescue, level-shift/damping switch-off thresholds, TRAH stall give-up, natural-orbital hand-over starts, trust
  radius across runs, finite-difference Hessian check, broken-symmetry guess, <S^2>, NoSpherA2's convergence measures,
  commutator-drop full rebuild, `Perturbation::exact_evaluation`. Experimental ROHF/ROKS (`Reference::RestrictedOpen`, with
  NoSpherA2's warning). Test suite `solver`. `tools\build.ps1` finds Visual Studio's CMake. [65e1d48]
- Branch `nosphera2-solver` pushed to origin.
