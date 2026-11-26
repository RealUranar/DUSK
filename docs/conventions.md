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
RHF needs a closed shell (`multiplicity = 1` with an even electron count), otherwise `std::invalid_argument`.

## Options and what each value does
- `method`: "hf" (any case) or a density functional, see below. `reference`: Restricted | Unrestricted.
- `jk` (J and K builders; all give the same operators, with their own approximation and cost):
  - `Direct`: integral-direct four-centre J/K, `bite::build_jk`; no memory, slowest per build.
  - `Stored`: `bite::StoredJK`, the unique four-centre integrals in memory (about nbf^4/8 doubles, less with screening);
    throws `std::runtime_error` naming the megabytes when it does not fit `memory_mb`.
  - `RI`: density fitting in the Coulomb metric with the auxiliary basis from `SCF::set_aux_basis` (throws without one). B is held in
    core when 8 * rows * naux bytes fit 3/4 of `memory_mb`, else it is recomputed every build (integral-direct RI), and K falls back to
    exact four-centre K if that would need more than two passes over the integrals.
  - `Auto` (default): RI if an auxiliary basis was set, else Stored if `bite::StoredJK::bytes_needed` fits `memory_mb`, else
    Direct. Note: setting an auxiliary basis therefore switches an "exact" run to RI.
  - Range-separated exact exchange (wB97X) uses the same choice with its own operator (its own tensor / fitter).
  Measured RI error with def2-universal-jkfit: water RHF/def2-SVP -2.9e-5 Eh, O2 triplet UHF/def2-SVP +2.0e-4 Eh, methyl UHF +4.6e-6 Eh
  (the sign is RI minus exact for the last two).
- `guess`: SAD (default; spherically averaged neutral atoms, Z <= 86, valence occupations with an ECP), Core, SmallBasis
  (`guess_basis`, projected), Read (needs `SCF::set_guess`). After a first `run()` every later `run()` starts from the previous
  orbitals whatever `guess` says. `set_guess` refuses orbitals of another dimension at once. `SCF::set_guess_basis` gives
  the SmallBasis guess a basis object instead of the name.
- Scans on one SCF object: `run()` keeps the J/K builder, the DFT grid and S/H; they are rebuilt only after `set_aux_basis`,
  `set_ecp` or a change of method, reference, jk, integral_threshold, memory_mb, eri_file, grid_level or threads.
  `Perturbation::strength_changed` tells a term its strength; `response()` always gets the density of the last `evaluate()`.
  `SCF::set_iteration_callback` sees every iteration (energy, change, commutator, second order, per-term E_p).
  `Result::fock_builds` / `response_builds` count the J/K builds of one run. `warm_start_second_order` (default off) sends a
  warm-started run under `second_order = Auto` straight to TRAH; measured, it costs more J/K builds than DIIS (see
  test_interface.cpp and the XCW A/B), because TRAH's diagonal preconditioner needs ~10 response builds per step.
- `eri_file` (JKMethod::Stored, also when Auto picks it): load if bite accepts the file for this basis, geometry and threshold,
  else compute and write it. Only the 1/r tensor; files of other programs (occ) are not readable.
- Convergence: all five criteria of `Convergence` must hold (`sloppy()`, `tight()` presets). `max_iterations` >= 1.
- Solver: `adiis` (ADIIS while the commutator is above `adiis_threshold`, then CDIIS), `diis_size`, `damping` in [0,1) (0 = dynamic
  damping when the energy rises), `level_shift` >= 0 (DIIS path only), `second_order`: Off | Auto (trust-region augmented Hessian
  when DIIS stalls) | On. Under `On`, `level_shift`, `damping`, `diis_size` and `adiis` are not used. `incremental_fock`,
  `full_rebuild_every` >= 1.
- `integral_threshold` (> 0): screening for all builders and the RI tensor. `grid_level` 1..5 (only DFT). `verbosity` 0 | 1 | 2.
- Invalid values (`full_rebuild_every = 0`, `damping >= 1`, `memory_mb <= 0`, ...) throw `std::invalid_argument` from `run()`; through
  the C interface a rejected enum leaves the live options unchanged.
- `Result::lowest_hessian_eigenvalue`: NaN unless the second-order solver ran and converged; negative = saddle point.
  `Result::components` (nuclear, one_electron, coulomb, exchange, xc, perturbation) add up to `energy`; nothing else is stored there.

## Threads and memory
`threads` = 0 uses the OpenMP default, else that many threads in dusk's own regions and in bite calls. MKL calls inside the RI and
XC regions are sequential per thread; the dense linear algebra of the SCF step (`la::`) uses MKL's own thread count. Results are
bit-identical for a fixed thread count (RI-K since round 2: fixed work assignment and fold order) and agree to ~1e-12 Eh between
1 and 8 threads (measured on ethane / methyl, RHF and UHF, HF and PBE0 with RI). `memory_mb` (default 8000) is the budget of the stored
four-centre integrals and the RI tensor (3/4); the XC AO cache gets a quarter. NOT counted: the per-thread RI-K buffers
(threads x spins x nbf^2 doubles), Fock/density matrices, the DIIS history (diis_size x 3 x spins x nbf^2 doubles).
Two `SCF` objects may live at once and run in two threads: timers and error messages are thread-local, nothing else is global except
the basis directory (`set_basis_directory` is not synchronised).

## DFT
Functionals: `parse_functional` takes the aliases lda/svwn (VWN3 as in occ/Gaussian), svwn5, pbe, blyp, b3lyp (libxc's VWN-RPA form),
b3lyp5, pbe0/pbeh, tpss, scan, r2scan, wb97x, or comma-separated libxc names ("gga_x_pbe,gga_c_pbe", "hyb_gga_xc_b3lyp"). Rejected with
`std::invalid_argument`: laplacian-dependent, VV10, Yukawa-type range separation, unknown names. Exact exchange: alpha K(1/r) +
beta K(erfc(omega r)/r) in libxc's convention. libxc 6.2.2 has no double hybrids. Meta-GGA response by finite differences.
Grid: Becke partition with Treutler-Ahlrichs size adjustment, Mura-Knowles radial points, Lebedev angular rules, NWChem-style pruning
below level 5; Z <= 86 only (Bragg radii table), `grid_level` outside 1..5 throws.

| level | radial points H-He / Li-Ne / Na+ | largest Lebedev rule | water points (measured) |
|---|---|---|---|
| 1 | 30 / 40 / 50 | 110 (pruned towards the nucleus) | 6526 |
| 2 | 45 / 60 / 70 | 194 (pruned towards the nucleus) | 16704 |
| 3 | 60 / 75 / 90 | 302 (pruned towards the nucleus, default) | 32054 |
| 4 | 90 / 110 / 130 | 434 (pruned towards the nucleus) | 67372 |
| 5 | 150 / 150 / 200 | 1454 (no pruning) | 636894 |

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
`write_json`: energy, converged, iterations, lowest_hessian_eigenvalue (null when NaN), components, electron counts, orbital energies,
optionally C, D, F; non-finite numbers are null.

## NOT supported
Gradients, geometry optimisation, a changed geometry on the same SCF object (build a new object; `set_guess` from another
dimension throws), cartesian basis functions, ROHF/ROKS, generalised/complex orbitals, relativistic Hamiltonians beyond ECPs, solvent,
point-group symmetry, DFT for Z > 86, double hybrids, VV10, laplacian meta-GGAs, Molden above g, ghost atoms, a shared-library build
(static only; the C interface needs one for ctypes), a Hessian eigenvalue after a DIIS-only run.
