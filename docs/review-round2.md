# dusk review, round 2 (Part 1)

Read: all of `src\`, the public headers, tests, CMake. Status column: "fixed" = edited in the tree; edits made after the
coordinator's CPU freeze are NOT yet compiled or run (see the last section).

| # | Where | What happens / how to trigger | Severity | Status |
|---|---|---|---|---|
| 1 | `src\integrals\ri_jk.cpp:248` (`contract`, `schedule(dynamic,1)` over dsyrk slices into per-thread K) | Which thread gets which slice depends on timing, so K, and the SCF energy, change in the last bits from run to run. Measured before the fix with the new test `jk: RI-K is bit-reproducible...`: methyl UHF/def2-SVP 8 threads, runs differ by 2.1e-14 Eh; `build()` of one fixed density gives different K in 5 of 5 repeated builds. 1 thread was already bit-identical. | medium (reproducibility) | fixed: `schedule(static,1)`, slice x -> thread x % nt, fold order already fixed. Verification of the fix pending (tree frozen). |
| 2 | `src\scf\scf.cpp:~156` `(it - 1) % opt.full_rebuild_every` | `Options::full_rebuild_every = 0` (or 0 from the C struct) is an integer modulo by zero: undefined behaviour, crash. Negative values silently mean "never". | high (reachable from C and C++) | fixed: `validate(Options)` at the start of `run()` rejects it. |
| 3 | `scf.cpp` options handling, all of `Options` | Unchecked: `damping >= 1` (D never changes), `damping < 0`, `diis_size <= 0`, `max_iterations <= 0`, `memory_mb <= 0` (RI builder then uses one B row per batch: runs "forever"), `threads < 0`, `integral_threshold <= 0`, `level_shift < 0`, empty `method`. | medium | fixed: same `validate()`. Enum values are all honoured (Reference, JKMethod, Guess, SecondOrder; the C layer rejects out-of-range ints). |
| 4 | `SCF::set_guess` | A wavefunction with other dimensions was accepted and only refused inside `run()`; a hand-built `Matrix` with `a.size() != rows*cols` was never checked (reads past the vector). | medium | fixed: `set_guess` checks rows == nbf, `a.size() == rows*cols`, cols >= number of occupied orbitals, with a message giving both sizes. Test pending (hard case 8). |
| 5 | `src\capi\capi.cpp` `dusk_set_options` | `m = Options{}` was done first, then enum validation threw: an invalid `second_order` left the live options half overwritten. | low | fixed: a local `Options` is filled and moved in only at the end. |
| 6 | `src\scf\fock.cpp:16` `opt.method != "hf"` | `"HF"` / `"Hf"` fell through to libxc: error "unknown functional 'hf'" (a clear rejection, but wrong). | low | fixed: case-insensitive. |
| 7 | `ri_jk.cpp:228` `kpriv_.assign(nt * nd * n * n)` | Per-thread K buffers are not counted in `memory_mb`: nbf 3000, 24 threads, UHF = 3.5 GB on top of B. | medium for large systems | fixed 2026-12-01 (1d03efc, #19): the buffers are taken off the budget first (`RIBuilder::thread_buffer_bytes`); test "jk: RI memory_mb counts the per-thread buffers ...". |
| 8 | `ri_jk.cpp:256` `std::clamp(lo=1, hi=na-q0)` | If every auxiliary function were dropped (`na == ndropped`) lo > hi is undefined. Unreachable with real fit bases. | low | left. |
| 9 | `stored_jk.cpp:82-147`, `xc.cpp` `over_blocks` body (`ao_values`, `resize`) | Exceptions (bad_alloc, bite errors) inside OpenMP regions terminate the process instead of propagating. Only bad_alloc is realistic. | low | fixed 2026-11-27 for the XC blocks and the RI-K half transform (`OmpExceptions`); the other regions allocate only O(natom) or O(naux) per thread. |
| 10 | `ri_jk.cpp:125` float `coulomb_rows` (`omp critical` sum of per-thread gamma) | Order-dependent sum, not reproducible; only with `DUSK_RI_SINGLE=1` (environment switch, measurement only). | low | left. |
| 11 | `src\guess\sad.cpp` cache keyed by Z | Two atoms of one element with different shells (custom per-atom basis) share one atomic density. `load_basis` always gives one basis per element; `dusk::Input` with per-atom shells reaches it. | low | fixed 2026-11-27 (cache keyed by element, shells and ECP). |
| 12 | `Molecule::nuclear_repulsion`, `dft::make_grid`, `auto_aux` (shells assigned to atoms by `d2 < 1e-12`) | Coincident nuclei: inf / NaN energy (a result that ends in NaN, no error). NaN coordinates are not rejected either. | low-medium | fixed in `Impl::init()`: non-finite coordinates and pairs closer than 1e-6 bohr throw (see last section; pending compile). |
| 13 | `perturbation.cpp:286,298` | `electric_field` / `point_charges` created BEFORE `set_ecp` use Z instead of z_eff in their constant term (energy offset, not a density effect). Documented in the `set_ecp` header comment. | low | fixed 2026-12-01 (8442de9, #19): z_eff taken at evaluation; test "ecp: electric field and point charge give the same energy created before or after set_ecp (HI)". |
| 14 | `fock.cpp` / `scf.cpp` | Under `SecondOrder::On`, `level_shift`, `damping`, `diis_size`, `adiis` are ignored without a message (the solver does not use them); `grid_level` is ignored for HF; `guess_basis` unless `Guess::SmallBasis`; `Guess::Read` after a first `run()` is moot (every later run restarts from the previous orbitals). Documented in `docs\conventions.md`. | info | second-order part fixed: warning at verbosity >= 1 (70e14a8, #19), `Result::ignored_options` and no false report for a run without any step (2026-12-04); the rest left. |
| 15 | `capi.cpp` `dusk_set_strength` | An out-of-range index reported `DUSK_ERR_FAILED`, the header promises `INVALID_ARGUMENT` (fixed 2026-11-27). `dusk_run` reads `result->struct_size`, which is undefined if the caller never set it (documented). | low | left. |
| 16 | `molecule.cpp:70` `basis_dir()` static path | `set_basis_directory` while another thread calls `load_basis` was a data race (no lock). | low | fixed 2026-11-27 (mutex). |
| 17 | `xc.cpp` `thread_local` buffers in the lambdas | Large per-thread vectors live as long as the OpenMP worker threads, shared by all XC objects on that thread. Not a correctness problem (used only inside one call), but memory is not returned. | low | left. |
| 18 | `io.cpp` `write_molden` | Assumes contraction-major storage of general contractions (`offset + k*nf + m`): confirmed by `bite.h` ("BASIS FUNCTION ORDER"). Sign/order checked against an independent Python reader: max difference 4e-16 (water/def2-SVP, Ne/cc-pVQZ with g). | none | verified. |
| 19 | `scan.cpp` | `step` of the wrong sign or a `keep_going` that never returns false loops forever (user's responsibility); a failed first point returns an empty vector without error. | info | left. |

Checked and found fine: timers (thread_local current table, a no-op in OpenMP workers; two SCF objects or two threads do not
share state; `scf_last_timers` is per thread), `g_error` is thread_local, StoredJK construction (no write conflicts, J sums
bit-identical for any thread count), XC accumulation order, TRAH with zero rotations (H atom beta), MKL is LP64 (32-bit
`MKL_INT`): all products handed to MKL stay below 2^31 for the default budgets (Z block <= 256 MB in core; direct blocks
<= memory_mb/2); with `memory_mb` above about 1e5 and small nbf the `(MKL_INT)(rw*nq)` leading dimension could overflow (not changed).
libxc 6.2.2 has no double-hybrid functionals, so the "double hybrids run without MP2" shortcut note in `xc.cpp` is not reachable today.

## Found while testing (after the table above)

| # | Where | What happens | Severity | Status |
|---|---|---|---|---|
| 20 | `src\integrals
i_jk.cpp` `MklThreads` | The destructor restored the caller's MKL thread count only if the old value was > 0; `mkl_set_num_threads_local` returns 0 when no local value was set, so the first RI build left the CALLING thread at `Options::threads` for good. Every later dgemm (SCF step, other SCF objects on that thread) then used another thread count than before, and the first run of a process differed from the later ones in the last bits (ethane HF/RI, 8 threads: 2.4e-13 Eh). Found by the determinism test. | medium | fixed (restore unconditionally; 0 = no local setting). |
| 21 | `src\core\molecule.cpp:61` | `throw` inside a `catch` handler (read_xyz, unknown element): crashes VCRUNTIME under AddressSanitizer (access violation in exception dispatch); legal C++, runs fine without ASan. | low (tooling) | fixed: throw after the handler. |
| 22 | stored-integral builder | dusk's own `StoredJK` (about 250 lines) replaced by a wrapper over `bite::StoredJK`; range-separated exchange can now be stored as well (omega is fixed at creation). | n/a | done. |
| 23 | `src\integrals\jk.cpp` | (Slip while doing 22, caught by `jk: range-separated RI-K...`: the Direct fallback dropped omega.) | n/a | fixed before it left the working tree. |

## State of the tree

Everything above is compiled; fast and slow suites were run (see the report). Debug (`win-clang-debug`, -O0 with the release CRT) and
`win-clang-asan` builds pass the fast suites.
