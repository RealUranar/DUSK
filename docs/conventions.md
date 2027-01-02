# dusk conventions

Checked against the code of 2026-11-27 (`include\dusk\*.hpp`, `src\`). Where a statement comes from a number measured here it
says so.

## Units
Atomic units everywhere: lengths in bohr, energies in hartree, electric field in E_h/(e a0). `read_xyz` reads angstrom and converts
(`bite::bohr_per_angstrom`); `Molecule::atoms[i].position` is in bohr. The C interface takes bohr.

## Basis functions
Order, normalisation and the real solid harmonics are bite's (`bite.h`, "BASIS FUNCTION ORDER"): shells in creation order
(`load_basis`: atom by atom, shell order of the file); inside a shell the contraction index is the slowest, the angular component the
fastest: function = offset + k * (2l+1) + c. Spherical only (`load_basis` builds `Angular::Spherical`, `Normalization::Unit`):
m = -l..l of the real solid harmonics, p in the order y z x, no extra signs. `Normalization::Unit` = coefficients of the file refer
to normalised primitives and every contracted function is scaled to unit self-overlap. Matrices are row-major (`Matrix::a[i*cols+j]`).
Basis files: Gaussian94, `data\basis\<name>.gbs` (name lower-cased) or a path; `DUSK_BASIS_DIR` / `set_basis_directory` change the
directory. A file in the current directory whose name equals the argument wins over the bundled one.

## Spin, density, orbitals
Spin index 0 = alpha, 1 = beta. A restricted wavefunction stores index 0 only; `D[0]` is the ALPHA density (half of the total), `F[0]`
the closed-shell Fock matrix, `Wavefunction::total_density()` the total. `C` is nbf x nmo with MOs in columns, ascending `eps`;
`nmo < nbf` when overlap eigenvalues below `Options::linear_dependence` (default 1e-7) were projected out (canonical orthogonalisation).
When the smallest kept eigenvalue is below 1e-4 the density-change criteria are judged on X^T S D S X (orthonormal basis), otherwise on the AO density; below 1e-6 `Result::near_linear_dependence` is set as well.
RHF needs a closed shell (`multiplicity = 1` with an even electron count), otherwise `std::invalid_argument`.

### ROHF / ROKS (`Reference::RestrictedOpen`): HIGHLY EXPERIMENTAL, DO NOT USE YET
WARNING (carried from NoSpherA2, where the same code is marked the same way): the ROHF implementation is not validated and
must not be used for production work. Only Johannes Bartusel removes this warning, once he has understood the implementation
completely and validated it from first principles; nobody else removes, shortens or weakens it without talking to him first.
Agents: if a task would change, fix, extend, optimise or build on the ROHF code, stop before editing anything, quote this
warning (full text at the top of `src\scf\rohf.hpp`) to the user and ask explicitly whether the work should really continue.

Ported from NoSpherA2's `rohf`: the wavefunction is held as an unrestricted one (`Wavefunction::unrestricted` and
`restricted_open`, two spin densities, the UHF energy expression) whose two spin blocks carry the same orbitals, core c,
open o (majority spin only), virtual v. DIIS (CDIIS only) extrapolates Roothaan's effective Fock matrix (F_minority in (o,c),
F_majority in (v,o), the mean elsewhere, diagonal blocks shifted to c < o < v); SOSCF, TRAH and the stability analysis rotate
both blocks with one K over the parameters (o,c), (v,c), (v,o), the Hessian product taking dC = C K in full. The orbital gradient
is half the ROHF parameter gradient (NoSpherA2). Returned orbitals are semicanonical in the mean Fock matrix within c, o, v, and
`eps` holds those block eigenvalues for both spins. A SmallBasis guess runs UHF in the small basis; `broken_symmetry` is ignored.
Checked here only against itself (tests "solver: ROHF ..."): closed-shell ROHF = RHF to 1e-9 Eh, the stationarity conditions
F_minority(o,c) = F_majority(v,o) = (F_a + F_b)(v,c) = 0 hold to 3e-8, <S^2> is exact, DIIS / TRAH / SOSCF agree to 1e-8 Eh,
H v against finite differences 1e-9 (ROHF and ROKS/PBE, methyl). O2 triplet/def2-SVP: DIIS and TRAH stop on an ROHF saddle
point (lowest Hessian eigenvalue -0.026); `stability_check` follows it 2.6e-4 Eh down. Not compared with another program.

## Options and what each value does
- `method`: "hf" (any case) or a density functional, see below. `reference`: Restricted | Unrestricted.
- `jk` (J and K builders; all give the same operators, with their own approximation and cost):
  - `Direct`: integral-direct four-centre J/K, `bite::build_jk`; no memory, slowest per build.
  - `Stored`: `bite::StoredJK`, the unique four-centre integrals in memory (about nbf^4/8 doubles, less with screening).
    When they do not fit `memory_mb`: on disk (`SpilledJK`, bite's streaming StoredJK, `spill` below), with `spill = Never`
    integral-direct (one line at verbosity 1). Never an error.
  - `RI`: density fitting in the Coulomb metric with the auxiliary basis from `SCF::set_aux_basis` (throws without one). B is held in
    core when 8 * rows * naux bytes fit 3/4 of `memory_mb`, else integral-direct RI: B in batches, written to a scratch file by the
    first build and read back by later ones while that is measured cheaper (`spill`, below), otherwise recomputed every build, as
    many passes over the integrals as the budget needs. K is RI-K whatever `memory_mb` and `spill` are, so neither changes the
    energy (until 2026-12-19 K switched to the exact four-centre K beyond two passes without a usable disk: alanine def2-SVP HF
    -3.7e-4 Eh at `memory_mb` 20, `spill = Never`). The time grows with the passes (sucrose def2-SVP HF, 8 threads, `spill =
    Never`: 7 passes 1.5x, 46 passes > 13x the SCF time of that exact K): beyond two passes without B on disk, one line at
    verbosity 1 names the passes and the `memory_mb` for one pass and for B in memory. Never an error.
  - `Auto` (default): RI if an auxiliary basis was set, else Stored in memory if `bite::StoredJK::bytes_needed` fits
    `memory_mb`, else on disk as for `Stored` (Direct with `spill = Never`). Note: setting an auxiliary basis therefore
    switches an "exact" run to RI.
  - Range-separated exact exchange (wB97X) uses the same choice with its own operator (its own tensor / fitter).
  Measured RI error with def2-universal-jkfit: water RHF/def2-SVP -2.9e-5 Eh, O2 triplet UHF/def2-SVP +2.0e-4 Eh, methyl UHF +4.6e-6 Eh
  (the sign is RI minus exact for the last two).
- `guess`: SAD (default; spherically averaged neutral atoms, Z <= 118 (Ac-Lr with their NIST ground configurations), valence occupations with an ECP), Core, SmallBasis
  (`guess_basis`, projected), Read (needs `SCF::set_guess`). After a first `run()` every later `run()` starts from the previous
  orbitals whatever `guess` says. `set_guess` refuses orbitals of another dimension at once. `SCF::set_guess_basis` gives
  the SmallBasis guess a basis object instead of the name.
- Scans on one SCF object: `run()` keeps the J/K builder, the DFT grid and S/H; they are rebuilt only after `set_aux_basis`,
  `set_ecp` or a change of method, reference, jk, integral_threshold, memory_mb, eri_file, ri_single_precision, grid_level, nl_grid_level, threads, scratch_dir, spill or spill_write_seconds.
  `Perturbation::strength_changed` tells a term its strength; `response()` always gets the density of the last `evaluate()`.
  `SCF::set_jk_builder(JKCallback)` replaces all J/K builds by a host function (contract at `JKCallback`, `include/dusk/scf.hpp`:
  symmetric spin densities, difference densities with `incremental_fock`, K == nullptr when not needed); refused for `jk = RI` and
  range-separated functionals.
  `SCF::set_iteration_callback` sees every iteration (energy, change, commutator, second order, per-term E_p).
  `Result::fock_builds` / `response_builds` count the J/K builds of one run. `warm_start_second_order` (default on, `options.hpp`) sends a
  warm-started run under `second_order = Auto` straight to TRAH; measured, it costs more J/K builds than DIIS (see
  test_interface.cpp and the XCW A/B), because TRAH's diagonal preconditioner needs ~10 response builds per step.
- `eri_file` (JKMethod::Stored, also when Auto picks it): load if bite accepts the file for this basis, geometry and threshold,
  else compute and write it. Only the 1/r tensor; files of other programs (occ) are not readable. Over `memory_mb` the same
  file is streamed instead of loaded (same format).
- `ri_single_precision` (JKMethod::RI, default false): the tensor B in float, J and K accumulate in double; water PBE energy +1.4e-6 Eh.
  The environment variable `DUSK_RI_SINGLE` (any value) switches it on too and overrides a false option.
- Convergence: all five criteria of `Convergence` must hold (`sloppy()`, `tight()`, `nosphera2()` presets). `max_iterations` >= 1.
  `gradient_norm` / `commutator_ao` switch to NoSpherA2's measures (norm of the occupied-virtual Fock block, 2 |F_vo| restricted,
  sqrt of the summed squares of both spins unrestricted; max |FDS - SDF| in the AO basis); the commutator measure then also drives
  every commutator gate. `Result::criteria` holds the five values of the last iteration.
- Solver: `adiis` (ADIIS while the commutator is above `adiis_threshold`, then CDIIS), `diis_size`, `damping` in [0,1): NoSpherA2's dynamic
  damping (`damping_eases`, default): the set value, times 0.75 each time |dE| has fallen tenfold, off once |dE| is below
  10 x the energy threshold or the commutator below `damping_off`; `damping_eases = false` holds it. 0 = no set damping,
  then DUSK's own damping on energy rises and sloshing densities (not in NoSpherA2), `level_shift` >= 0 (DIIS path only), `second_order`: Off | Auto (trust-region augmented Hessian
  when DIIS stalls) | On. Under `On`, `level_shift`, `damping`, `diis_size` and `adiis` are not used; a run that took
  only second-order or SOSCF steps lists the ones set away from their defaults in `Result::ignored_options`. `incremental_fock`,
  `full_rebuild_every` >= 1.
- `integral_threshold` (> 0): screening for all builders and the RI tensor. `grid_level` 1..5 (only DFT), `nl_grid_level` 0 (two levels below `grid_level`) or 1..5 (only VV10 functionals). `verbosity` 0 (default) | 1 | 2.
- Invalid values (`full_rebuild_every = 0`, `damping >= 1`, `memory_mb <= 0`, ...) throw `std::invalid_argument` from `run()`; through
  the C interface a rejected enum leaves the live options unchanged.
- NoSpherA2 solver features. On by default: `second_order = Auto`, `warm_start_second_order` and NoSpherA2's dynamic damping
  (`damping_eases`); the others are off by default, also `soscf` (on from 2026-11-27 to 2026-11-29; with it the ladder is
  NoSpherA2's Roothaan < DIIS < SOSCF < TRAH):
  - `hessian_df` (NoSpherA2's `hessian_df_basis <aux name>`; `SCF::set_hessian_aux_basis` or `Input::hessian_aux_basis`, which also switches it on): exact
    Fock builds and energies; RI-J/RI-K (and RI short-range K of a range-separated hybrid) only for the J/K part of the response
    products: second-order micro-iterations, the preconditioner, the stability analysis and the `check_hessian` comparison (which then
    shows the fitting error). The first-step line search stays exact. The solution is defined by the exact gradient, so the converged energy
    does not move beyond the convergence threshold; only the path changes. `Result::response_builds_df` counts the fitted products
    (exact J/K builds = `fock_builds + response_builds - response_builds_df`). Pure DFT: RI-J only. Redundant and ignored when the Fock builds
    are RI already; no effect with `second_order = Off` unless `stability_check` is on; `hessian_df` without the basis throws at `run()`.
    The stability eigenvalue is that of the fitted Hessian. The option is part of the model key (the C API has no setter yet).
    Dropped, with exact products, when the fitting tensor does not fit in core beside what the Fock builders hold and a quarter of an
    integral-direct builder's buffer window; that window shrinks to what the tensor leaves of the J/K share.
  - `hessian_threshold` (0 = `integral_threshold`): screening of the same products where they are exact and integral-direct. The
    gradient keeps `integral_threshold`, so the solution does not move; from about 1e-5 the solver may need three times the products. Part of the model key; no C API setter.
  - `stability_check`: after convergence, Davidson for the lowest orbital Hessian eigenvalue (3 seeded starts, at most 40 response
    builds, residual 1e-5 (1e-3 until 2026-12-04: accepted a zero mode above a negative one, singlet O2), stops early once a Ritz value below -1e-4 proves a saddle). A saddle is followed: rotations by
    0.1, 0.2, 0.4, 0.8 along the eigenvector (the other sign if the first rises), the run goes on from the lowest point as from a
    warm start; at most two follows per run (`Result::stability_follows`). Within the run's parametrisation: RHF stays RHF,
    a spin-symmetric UHF (alpha = beta, e.g. a singlet from SAD) breaks its symmetry this way. The eigenvalue is reported even when
    Davidson stopped at 40 products (then an upper bound).
    Each follow is a line search along one eigenvector, so the analysis ends in a stationary point near the start, not
    necessarily in the lowest solution, and after two follows it may end on a saddle that is reported
    (`lowest_hessian_eigenvalue` < 0) and not followed. A further `run()` of the same object goes on from there with two
    follows of its own. Measured 2026-12-01 (issue #20, Linux, MKL, UHF/def2-SVP, pyscf 2.15.1 with its internal
    stability analysis followed from 8 starts as the reference, `tools/pyscf_stability_refs.py`):
    N2 at 2.2 A has the stationary points -108.1167004867 (spin-symmetric, eigenvalue -0.84), -108.4645005764 (<S^2> 1.990,
    saddle, -0.493), -108.5407345819 (2.876, eigenvalue -7e-7), the minima -108.5453106422 (2.859, +0.0128) and
    -108.5536859839 (2.795, pyscf only), and the lowest solution -108.6643743014 (2.894, +0.587). With
    `second_order = Off` DUSK ends on the -108.4645 saddle after its two follows and in the -108.5453 minimum after a
    second `run()`; with a core guess or `broken_symmetry = 30` at -108.5407; with `second_order = Auto` (the default) in
    the lowest solution after one follow. Where DUSK and pyscf reach the same point the energies agree to 1e-10 Eh.
    TiO triplet (1.620 A) from a core guess with `adiis = false` and `second_order = Off` converges on a saddle,
    -923.0223076397 (eigenvalue -0.083); `stability_check` follows it once to -923.0939506922, pyscf's ground state
    (difference below 1e-10 Eh). The other paths tried (SAD; core guess with ADIIS or with second order) end there directly.
  - `confirm_convergence`: one more iteration after the criteria hold: full Fock build at the converged density, F C = S C eps
    without shift or damping, all criteria judged again (density change = that Roothaan step). It counts as an iteration and the
    iteration callback sees it (`IterationInfo::confirmation`). The returned C and eps are canonical, D is the density of C, and
    E and F belong to the density before that step (they differ by the convergence threshold). Not confirmed: on as a warm start.
  - `soscf` (default off, `soscf_start` 3.3e-3): L-BFGS steps on the orbital rotations, the ladder DIIS < SOSCF < second order. A
    hand-over whose natural orbitals reproduce the density of a full Fock build takes its first step in that iteration
    (NoSpherA2's fresh start). Measured cost against DIIS alone on small-gap DFT (alanine zwitterion, def2-SVP, RI):
    PBE 23 against 16 iterations, B3LYP 19 against 14, 17 to 31 % SCF time on alanine and sucrose (`docs/performance-cluster.md`),
    which is why it is opt-in; P1 XCW (HF, sto-3g) is on a par with NoSpherA2's own SCF. `second_order_start`
    hands over to second order at a commutator threshold (NoSpherA2 without SOSCF). Hand-overs to SOSCF or second order (from
    DIIS, or from SOSCF giving up) start from the natural orbitals of the lowest-energy density of the run, semicanonical in the current Fock matrix (this replaces the
    earlier start from the orbitals of the lowest-energy iteration, also with the defaults).
  - `rescues`: a cold start more than 1 Eh above its lowest point goes back there with DIIS cleared, level shift
    max(level_shift, 0.25) 2^k and damping 1 - (1 - damping) / 2^k (rescue k), held until the commutator is below
    level_shift_off / 10^k and damping_off / 10^k (1e-2 and 1e-3 when those are 0). `level_shift_off`, `damping_off`: the commutator
    below which the level shift and a fixed damping are switched off for the rest of the run.
  - `broken_symmetry` (degrees): alpha HOMO and LUMO of a UHF guess with nalpha = nbeta rotated (ORCA's GuessMix).
  - `check_hessian`: finite-difference check of H v at the first second-order step (`Result::hessian_check`, three Fock builds);
    under Auto the hand-over then happens at a commutator of 1e-2.
  - `full_rebuild_drop`: a full J/K rebuild also once the commutator has fallen by this factor since the last one.
  - Always on (no option): a second-order run that hands the orbitals back to DIIS twice more without a lower energy or a
    halved gradient since the hand-off before ends as not converged (a scan then halves its step instead of grinding to
    `max_iterations`); the TRAH trust radius a run reached starts the next run of the same SCF object, clamped to [1e-4, 0.5].
  - `Perturbation::exact_evaluation(bool)` is called before every `evaluate()`: false in DIIS/SOSCF iterations (a term may update
    from its last evaluation, as NoSpherA2's structure factors do), true wherever the SCF needs E_p exactly.
  - `Result::s_squared`: <S^2> = sz^2 + (N_alpha + N_beta)/2 - sum |<i_alpha|j_beta>|^2 (sz(sz+1) for a restricted run).
- `Result::lowest_hessian_eigenvalue`: NaN unless the second-order solver ran and converged, or `stability_check` is on; negative =
  saddle point. `Result::components` (nuclear, one_electron, coulomb, exchange, xc, perturbation) add up to `energy`; nothing
  else is stored there.
- Checked against ORCA 6.1.0 (def2-SVP, exact integrals, `tools\orca_solver_refs.py` -> `tests\ref\orca_solver.json`, test
  "solver: ROHF and the stability analysis against ORCA 6.1.0"), differences below 1e-9 Eh: ROHF methyl -39.528878262; UHF O2
  triplet -149.490299174 (<S^2> 2.0339); `stability_check` from the spin-symmetric UHF singlet lands where ORCA's
  STABRestartUHFifUnstable does: H2 at 2.5 A -0.999362218 (<S^2> 0.9777), water with O-H 2 A -75.720833234 (1.8347).
  ROHF O2 triplet: ORCA's solution, -149.470329982, is a saddle point of the ROHF energy (DUSK's ROHF Hessian has the
  eigenvalue -0.026 there); DUSK without the stability analysis stops at the same point, which is the reference check.
  `stability_check` goes on to the ROHF minimum, -149.470593945, which ORCA does not find (it has no ROHF stability analysis).

### NoSpherA2 XCW settings -> DUSK options
What reproduces NoSpherA2's `SCF_solver` (`Src\core\xcw\SCF_solver.*`, settings in `options::SCF_settings`). Not ported:
`hessian_df_basis` (density-fitted Hessian products only), GPU integrals, the `NOSPHERA2_TRAH_FIRST_*` tuning variables.
`rohf` is ported as the experimental `Reference::RestrictedOpen` (see above, with its warning).

| NoSpherA2 | DUSK |
|---|---|
| `quant_diff`, `max_diis_error`, `gradient`, `RMSP_diff`, `MaxP_diff` (preset `normal`) | `Convergence::nosphera2()` (measures included) |
| always: confirmation iteration | `confirm_convergence = true` |
| `stability_check` | `stability_check = true` |
| `broken_symmetry [angle]` | `broken_symmetry = angle` |
| `nodiis` | `diis_size = 1` (with the optimal-damping line search every step) |
| default ladder DIIS < SOSCF < TRAH | `soscf = true` (with the default `second_order = Auto`) |
| `nososcf` | `second_order_start = 3.3e-3` (with the default `soscf = false`) |
| `notrah` | `second_order = Off` |
| `rohf` (EXPERIMENTAL) | `reference = RestrictedOpen` (EXPERIMENTAL) |
| `NOSPHERA2_SOSCF_START` | `soscf_start` |
| rescue (3 per cold start) | `rescues = 3` |
| `alpha_damp`, `diis_stop_damping`, `level_shift`, `diis_stop_shift` | `damping`, `damping_off`, `level_shift`, `level_shift_off` |
| `DIIS_size` | `diis_size` |
| `guess_basis` | `guess = SmallBasis`, `guess_basis` |
| `check_hessian` | `check_hessian = true` |
| full rebuild every 8 iterations or on a tenfold DIIS-error drop | `full_rebuild_every = 8`, `full_rebuild_drop = 10` |
| warm start straight to TRAH | `warm_start_second_order = true` (default) |
| model term (XCW: lambda * criterion) | a `Perturbation` with strength lambda; `response()` = perturbation_matrix_response, `save`/`restore` = save/restore_F_calc, `exact_evaluation` = the `incremental` flag negated |

Differences that remain: NoSpherA2's dynamic damping eases only after a tenfold drop of |dE| (DUSK's halves per falling
iteration, measured faster, see the comment in scf.cpp); DUSK adds the optimal first step, ADIIS on the DIIS vectors of all
spins and the TRAH preconditioner memory; after a TRAH hand-back to DIIS NoSpherA2 keeps its trust radius, DUSK restarts at 0.5.

### Input from a host program (`include\dusk\input.hpp`)
A program that keeps its own input files, basis library and geometry handling hands DUSK an SCF job as plain data,
`dusk::Input`, and `make_scf` builds the SCF; nothing in it refers to a particular host. Fields: atomic numbers (true Z,
also under an ECP) and positions (bohr), charge, multiplicity; the orbital basis and optional auxiliary (density fitting) and
guess bases as `BasisInput`: shells (l, exponents, `ncontr` x nprim coefficients) per element, or per atom where atoms of one
element differ (a non-empty per-atom list replaces the element's), with the coefficient convention `BasisNormalization::Unit`
(default: coefficients of normalised primitives, contracted functions scaled to unit norm, Gaussian94's convention; Molden
output needs it), `Primitive` or `Raw`; ECPs per element as plain terms (`ElementEcp`: ncore, local U_L, semi-local U_l - U_L);
`Options`; start orbitals; model terms with their start strengths (`InputTerm`, term i = perturbation index i). Functions are
spherical, in the order atom by atom, shells as given, m = -l..l, p as y z x. `molecule(in)` and `basis(in, b)` give the parts;
invalid input throws `std::invalid_argument` naming the atom or shell. A host maps its own settings onto `Options`; the table
above is that mapping for NoSpherA2's XCW settings file (host code, not part of DUSK), plus what such a host would add:
verbosity 0 with the log written from `SCF::set_iteration_callback`, its own file name for `eri_file` (DUSK's format is
bite's), and no fixed damping/shift for `fast_conv` (DUSK's dynamic damping then acts on energy rises).

Model terms such as the XCW criterion cost exactly what the host's `Perturbation` costs, nothing on top (test "input: an
XCW-like model term ..."): one `evaluate()` per Fock build of a density (the guess's Fock build has no terms), preceded by
`exact_evaluation(false)` in DIIS and SOSCF iterations so the term may update from its last evaluation, `true` elsewhere;
`response()` only for terms of nonzero strength, always at the density of the last `evaluate()`, and only from second-order
steps, the stability analysis and the line search of a DIIS step without history (first iteration of a cold or DIIS warm
start, every iteration with `diis_size = 1`); `save()`/`restore()` around trial steps. All matrices handed to a term (D, F,
dD, F1) are symmetric, so a column-major host maps `Matrix::data()` directly, without a transpose or a copy. A scan keeps one
SCF object: `set_strength(i, lambda)` then `run()`, warm-started, with the J/K builder, grid and TRAH memory kept.

## Threads, memory and scratch
`threads` = 0 uses the OpenMP default, else that many threads in dusk's own regions and in bite calls. MKL calls inside the RI and
XC regions are sequential per thread; the dense linear algebra of the SCF step (`la::`) uses MKL's own thread count. Results are
bit-identical for a fixed thread count (RI-K since round 2: fixed work assignment and fold order) and agree to ~1e-12 Eh between
1 and 8 threads (measured on ethane / methyl, RHF and UHF, HF and PBE0 with RI).

`memory_mb` (default 8000) is the one memory limit, per process (DUSK is one process; all threads share it). It is the
old "RI budget" too: the benchmarks' `memory_mb = 100000` is the same option. What each part does when its data does not fit:

| part | share of `memory_mb` | when it does not fit |
|---|---|---|
| RI tensor B and the per-thread RI-K buffers | 3/4 (buffers first) | B on disk or recomputed per build (`spill`), however many passes; always RI-K |
| stored four-centre integrals (`Stored`, `Auto`) | all; when on disk 3/4 as read buffer | on disk, read back every build (`spill`); `Never` or a failure: Direct |
| XC AO values on the grid | 1/4 | recomputed per build |
| RI gradient (Y: nocc nbf naux, d(P\|Q)) | not checked (always held) | B not in core: streamed from its batches (disk or recomputed) for (ij\|P) |
| MP2 integrals: (pq\|jb) blocks, n^2 o v per spin pair | all, less the amplitudes | on disk in `scratch_dir` (`MOBlock`: `mo_eri_half`, one integral pass, then the first index in batches), read in row batches; `spill = Never` or no room: in memory over the limit, but without room refused (`std::runtime_error`, before the integrals) above 2 x `memory_mb` and 256 MB. MP2's CPHF uses AO J/K builds (no MO integrals; memory as for the SCF's J/K) |
| closed-shell CCSD (default for RHF) | all, less an estimate of the rest (`ccsd_vvvv_budget`, `ccsd_ovvv_on_disk`) | main's route (all nmo^4 once) while it fits with everything else; else blocks with occupied/virtual columns (`MOSource`): (ac\|bd) with every value once (v^4/8 doubles, `post/cc_ladder.hpp`; its symmetric and antisymmetric parts unpacked block by block for the ladder, or, where both fit, made once and kept instead, v^4/4) and (ia\|bc) packed in b <= c (o v^3/2), both from one half transform in memory; then (ac\|bd) on disk (v^4/2 doubles, and v^4/4 for the two parts, read once per iteration), then (ia\|bc) on disk too. Packed or on disk, (ia\|bc) is streamed by its occupied index in the residual and the Lambda pass (`Tape::ein_streamed`: one read for all six products) and (T) (occupied blocks); with (ia\|bc) on disk also the DIIS history |
| UHF CCSD (spin blocks) | all, less an estimate (`ccsd_uhf_vvvv_budget`, `ccsd_uhf_ovvv_on_disk`) | main's route (three nmo^4 spin-pair blocks) while it fits, else each block from occupied/virtual columns (`MOSource`); (ac\|bd) with every value once on both routes (`ccsd_uhf_vvvv_bytes`; not for the relaxed density, whose reverse pass needs <ab\|\|cd>), and <ab\|\|cd> streamed from disk (`Tape::stream_leaf`, six spin blocks from (ac\|bd) rows) when it does not fit; below that ovvv, vovv and vvvo streamed too, from (ia\|bc) packed in memory while that fits, else from disk (each spin block from (pr\|qs) and (ps\|qr) rows), (T) reads its vovv from them after CCSD, and the DIIS history is on disk |
| spin-orbital CC and MPn | not checked | the three nmo^4 spin-pair blocks of `mo_integrals` (no AO tensor when it does not fit) and the blocks cut from them; the (2 nmo)^4 tensor is gone |
| RI-MP2 (`MP2Options::aux_basis`): metric, (mu nu\|P) and one half-transformed copy, B_ia and Gamma | estimate against all | over the limit with a verbosity-1 note; refused above 2 x `memory_mb` (`std::runtime_error`) |
| local and DF correlation | not checked | runs over the limit |

| integral-direct J/K (`bite::build_jk` buffers) | 3/4 | fewer buffers alive at once (same results) |
| SAD guess atomic integrals (one atom per kind, in parallel) | 1/16 split among the parallel atoms, on top of the J/K builder | that atom integral-direct (same density) |

Since 2026-12-19 (V5) the SCF's matrices, the XC work scratch, the response kernel and integral-direct chunk buffers are counted (user guide, "Memory of the SCF", for the rule and the inventory). NOT counted, the documented overhead on top of `memory_mb`: the program and libraries (~0.1 GB), BITE and BLAS workspaces (~20 MB a thread; MKL's fast memory manager is the largest: `MKL_DISABLE_FAST_MM=1` saves 70-240 MB at 16 threads), the grids, a host J/K builder, COSX, and the part of the XC buffers beyond their share. Post-HF: the relaxed CC density is refused only above 2 x `memory_mb` (Y1), see the user guide, section 8.

`spill` decides what happens to data that does not fit but could be kept on disk, in `scratch_dir` (empty = the current working
directory; on a cluster point it at node-local disk, e.g. `$TMP_JOBDIR`). Files are `dusk-<pid>-<n>.tmp`, deleted when the builder
goes. `Auto` (default) writes the data once while computing it, times the computation, times each read pass, and keeps the file
while a read pass costs at most 0.8 of the computation (`keep_on_disk`, `SpillMeter` in `src/core/scratch.hpp`, re-checked after
every read); the first time it does not, the data is recomputed for the rest of the builder's life. The choice never changes
the result: RI-K stays RI-K however many passes, with or without a usable disk. `Never` always recomputes, `Always` keeps the file however slow the disk (tests,
benchmarks). Less than size + 10 % free, a directory that does not exist, or a failed write or read: recomputed, one line at
verbosity 1, never an error. `spill_write_seconds` (`Auto` only; default 0 = no limit) limits the time spent writing the stored
four-centre integrals: bite measures the write rate, gives up once the file would take longer, and J/K are integral-direct. A read served from the OS page cache counts as fast, which is what it costs.
Users: RI-K's B (written by the first build, timed against its own computation) and the stored four-centre integrals
(`SpilledJK`: bite's `create_streaming` writes them; the second build is done both from disk and integral-direct on the same
densities and the two times decide (the first, of a guess density, is not representative); with `eri_file` set, that file is opened or written and kept, otherwise a scratch file is
used and removed). Post-HF is next (bite's `mo_eri_half`, docs/TODO.md).
Two `SCF` objects may live at once and run in two threads: timers and error messages are thread-local, nothing else is global except
the basis directory (`set_basis_directory` is not synchronised).
On Linux the default directory is refused when it is held in RAM (tmpfs or ramfs, e.g. `/tmp` on a diskless node): the file
would count against the job's memory. The data is then recomputed, or, where only the disk route fits, the run stops with an
error. A `scratch_dir` you set yourself is used as it is.

## DFT
Functionals: `parse_functional` takes the aliases lda/svwn (VWN3 as in occ/Gaussian), svwn5, pbe, blyp, b3lyp (libxc's VWN-RPA form),
b3lyp5, pbe0/pbeh, tpss, scan, r2scan, wb97x, vv10, lc-vv10, wb97x-v, wb97m-v, b97m-v, scan-l, r2scan-l, or comma-separated libxc
names ("gga_x_pbe,gga_c_pbe", "hyb_gga_xc_b3lyp"). Rejected with `std::invalid_argument`: Yukawa-type range separation, unknown names,
functionals without an energy or a potential in libxc, two VV10 components. Exact exchange: alpha K(1/r) +
beta K(erfc(omega r)/r) in libxc's convention. libxc 6.2.2 has no double hybrids. Meta-GGA response by finite differences.
VV10 (b, C from libxc's `xc_nlc_coef`): energy and potential of the double integral on a second grid of level `nl_grid_level`
(0 = two levels below `grid_level`, at least 1), total density, points with rho < 1e-8 left out (pyscf's threshold), the i = j term
included; its response is a central difference of its potential. Laplacian-dependent meta-GGAs: AO second derivatives from
`bite::ao_values` order 2, reduced to the laplacian per block (a fifth cached component).
Grid: Becke partition with Treutler-Ahlrichs size adjustment, Mura-Knowles radial points, Lebedev angular rules, NWChem-style pruning
below level 5; Z <= 118 (Bragg radii: occ/PySCF to Rn, PySCF beyond), `grid_level` outside 1..5 throws. `grid_radial_points` > 0 replaces the radial
count of every atom (angular rules and pruning stay those of the level; it is part of the key that rebuilds the grid). Points whose weight
is below 1e-15 are dropped, below 1e-15 / Z^3 for Z > 10 (a flat cut lost 3e-7 Eh of Kr and 9e-6 Eh of Hg at level 5).
Pruning regions (Bragg radii; H-He / Li-Ne / Na on): 0.25 / 0.1667 / 0.1, 0.5 / 0.5 / 0.4, 1.0 / 0.9 / 0.8, 4.5 / 3.5 / 2.5,
beyond; rules (index into 50, 110, 194, 302, 434 for level k): 0, min(1, k - 1), k - 1, k, k - 1. `Options::grid_pruning`
(part of the grid's key): `On` (default) these rules, `Off` every region rule k, `Core` the first two regions rule k - 1,
`Light` its own rules and radial counts (docs/performance-xc.md, "Light grids"; water 3994 / 9610 / 14762 points on levels 1 to 3).
Water points On / Core / Off: level 1 6526 / 6526 / 10862, 2 16704 / 19404 / 28396,
3 32054 / 42458 / 57682, 4 67372 / 95672 / 122616 (test "dft: grid_pruning: ...").

| level | radial points H-He / Li-Ne / Na-Kr / Rb-Xe / Cs-Rn / Fr-Og | largest Lebedev rule | water points (measured) |
|---|---|---|---|
| 1 | 30 / 40 / 50 / 70 / 90 / 110 | 110 (pruned towards the nucleus) | 6526 |
| 2 | 45 / 60 / 70 / 90 / 110 / 130 | 194 (pruned towards the nucleus) | 16704 |
| 3 | 60 / 75 / 90 / 110 / 130 / 150 | 302 (pruned towards the nucleus, default) | 32054 |
| 4 | 90 / 110 / 130 / 130 / 150 / 170 | 434 (pruned towards the nucleus) | 67372 |
| 5 | 150 / 150 / 200 / 200 / 200 / 250 | 1454 (no pruning) | 636894 |

## ECP
```cpp
SCF scf(mol, load_basis(mol, "def2-svp"));
scf.set_ecp(load_ecp(mol, "def2-svp"));      // before run() and before electric_field / point_charges are created
```
`def2-svp`, `def2-tzvp` hold the orbital basis and the def2 ECP of Rb-Rn (converted from occ's JSON by `tools\convert_occ_basis.py`);
an all-electron name gives an empty list and changes nothing. The ECP matrix is added to the core Hamiltonian; the electron count,
nuclear attraction and repulsion use Z - ncore (`Molecule::ncore`, `z_eff`); `Atom::Z` stays the atomic number. Molden gets a [Pseudo]
section. SAD, grids and Molden use Z. Energies against ORCA (exact RHF/def2-SVP, ten molecules): |diff| <= 7.9e-9 Eh except
iodobenzene 1.4e-9 (see `tests\ref\ecp_threeway.json`).

## Perturbations
E_total = E_scf[D] + sum_p strength_p * E_p[D]; a perturbation sees the TOTAL AO density and returns E_p and dE_p/dD (added to the
Fock matrix of both spins). `electric_field(scf, F, origin)`: E_p = -F . mu with mu = nuclear (z_eff) + electronic dipole about
`origin`, so a field along +z lowers the energy of a dipole pointing along +z. `point_charges`: charges attract the electrons and
repel the nuclei (E_p = sum q Z_eff / r + Tr(D V)). `scan` runs a continuation in one strength with extrapolated warm starts and step
halving; only converged points are returned.

## Output
`write_molden`: spherical, Unit normalisation, shells ordered by atom, l <= 4; MO coefficients are written unchanged (Molden's order
of components differs from bite's for l >= 1 and is permuted). Checked by an independent reader
(`tools\molden_eval.py`, test "hard: Molden orbitals ...": max difference 4e-16 for water/def2-SVP and Ne/cc-pVQZ with g functions).
`write_json`: energy, converged, iterations, lowest_hessian_eigenvalue (null when NaN), hessian_eigenvalue_converged, components, electron counts, orbital energies,
optionally C, D, F; non-finite numbers are null.

## NOT supported
More than one held coordinate in an optimisation (one: `OptOptions::hold`; scans and reaction paths: docs/reaction-path.md), a changed geometry on the same SCF object (build a new object; `set_guess` from another
dimension throws), cartesian basis functions, ROHF/ROKS beyond the experimental `RestrictedOpen` above, generalised/complex orbitals, relativistic Hamiltonians beyond ECPs and the spin-free X2C-1e energy and gradient (`Options::relativity`; no analytic Hessian), solvent models other than the PCM of `Options::solvent` (docs/pcm.md: no SMD or other non-electrostatic terms),
point-group symmetry beyond an SCF with a symmetrised Fock matrix (C++ only; no integrals or grid points are skipped, no irreps; docs/symmetry.md), DFT for Z > 118, Molden above g, ghost atoms. A shared library (`DUSK_SHARED`, C interface only) is optional; tests and C++ programs need the static one
(the C interface needs the shared one for ctypes). Double hybrids, VV10 and laplacian meta-GGAs are supported for energies (see `src/dft/xc.hpp`); which feature combines with which gradient, optimisation, frequency, TDDFT, post-HF and C interface path (and what is refused or untested) is the table "What combines with what" in docs/user-guide.md, section 3. Not available: gradients and optimisation with COSX and its overlap fit (the default; without the fit they work), double hybrids, laplacian meta-GGAs, ROHF or a host J/K builder (X2C has a gradient, optimisation and finite-difference Hessian, no analytic Hessian); Hessians with COSX, and analytic Hessians (`freq_method = analytic`) of meta-GGA, VV10, X2C, PCM, fields and point charges (finite differences work except for COSX, ROHF, double hybrids, laplacian meta-GGAs and a host builder); the compact table is "What is supported" in docs/user-guide.md, section 3; TDDFT with double hybrids or ROHF; MP2, CC, local and DF correlation on a KS, RI or COSX reference; TDDFT, post-HF and the external J/K builder in the C interface.
