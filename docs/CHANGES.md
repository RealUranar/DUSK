# DUSK change log

Newest first. One entry per change that a user of the library or of the NoSpherA2 coupling would notice, with the test that
covers it. Commits and branches in brackets.

## 2026-12-01

- `dusk::cc` on an unrestricted reference evaluates the coupled-cluster equations per spin block (new file
  `src/post/cc_uhf.cpp`; `CCOptions::spin_adapted`, default true, now selects it; false gives the spin-orbital path as
  before). Same CCSD and (T) energies and density (within 9e-14 Eh, 2e-15 Eh and 6e-13 against the spin-orbital path),
  CH3 def2-TZVP CCSD(T) + density 9.75 s -> 1.55 s and 1.5 GB -> 0.3 GB. Tests "cc: spin-blocked equations ..."
  (also "slow-cc: ..."); the test "cc: spin_adapted has no effect on an unrestricted reference" is gone
  [issue #12, branch issue-12-uhf-blocks].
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
  at once). Test "unit: set_basis_directory while another thread loads bases". `examplesun_scf` also reads DUSK_METHOD,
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
  too. `examples
un_scf` reads `DUSK_VERBOSITY` and `DUSK_THREADS`.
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
