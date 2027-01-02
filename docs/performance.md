# DUSK performance report

The first section is the newest measurement. Below it the older reports, kept as they were written, each with its date and commit.

## Large molecules: why the lead over ORCA shrinks (2027-01-01, branch `exchange-gap`)

Xeon 2.30 GHz (AVX-512), 4 cores, 16 GB, a shared virtual machine; 4 threads, `mixed=1 occ_k=1000 xc_coarse=1 xc_final=1e-5`,
def2-SVP, RI-J + COSX or RI-J, whole process in s, mean of 3 alternating rounds (+- 95 %). Base: 8cd53fb. ORCA was not available.
`memory_mb`: 10000 (45, 100 atoms HF and PBE, 45 B3LYP), 8000 (100 B3LYP, gly5, gly10), 9000 (198 HF and B3LYP), 6000 (the rest).

| case (atoms) | method | base | now | now / base [95 %] | iterations | E - base / Eh | peak / GB |
|---|---|---|---|---|---|---|---|
| sucrose (45) | HF | 13.9 +- 0.6 | 12.2 +- 0.8 | 0.87 [0.86, 0.89] | 9 / 9 | -4.3e-09 | 9.7 / 9.7 |
| sucrose (45) | B3LYP | 18.8 +- 3.0 | 15.0 +- 0.3 | 0.80 [0.69, 0.93] | 10 / 10 | +9.9e-10 | 8.1 / 8.5 |
| sucrose (45) | PBE | 4.6 +- 0.2 | 4.1 +- 0.1 | 0.91 [0.84, 0.98] | 10 / 10 | -7.1e-10 | 5.5 / 4.9 |
| C40H56O4 (100) | HF | 59.2 +- 1.4 | 47.1 +- 4.3 | 0.80 [0.74, 0.85] | 9 / 9 | -2.5e-08 | 9.4 / 8.8 |
| C40H56O4 (100) | B3LYP | 77.5 +- 14.0 | 56.8 +- 3.2 | 0.73 [0.65, 0.83] | 10 / 10 | +1.4e-09 | 9.1 / 7.7 |
| C40H56O4 (100) | PBE | 20.0 +- 0.9 | 17.3 +- 0.4 | 0.87 [0.81, 0.93] | 11 / 11 | -4.1e-11 | 9.7 / 9.8 |
| C76H98N16O8 (198) | HF | 233.7 +- 17.3 | 164.7 +- 7.3 | 0.70 [0.67, 0.74] | 12 / 12 | +7.9e-08 | 5.7 / 5.7 |
| C76H98N16O8 (198) | B3LYP | 220.4 +- 9.4 | 158.6 +- 16.8 | 0.72 [0.67, 0.77] | 10 / 11 | -6.2e-09 | 12.2 / 8.5 |
| C76H98N16O8 (198) | PBE | 103.1 +- 5.9 | 58.3 +- 6.7 | 0.56 [0.51, 0.62] | 13 / 13 | +3.2e-09 | 4.4 / 5.5 |
| gly5 (38) | HF | 7.8 +- 1.6 | 6.6 +- 1.0 | 0.85 [0.79, 0.90] | 10 / 10 | +5.9e-09 | 5.1 / 4.8 |
| gly5 (38) | B3LYP | 10.4 +- 1.0 | 8.7 +- 0.9 | 0.83 [0.72, 0.97] | 10 / 10 | -2.7e-09 | 6.3 / 6.5 |
| gly5 (38) | PBE | 2.9 +- 0.3 | 2.7 +- 0.2 | 0.93 [0.90, 0.96] | 13 / 13 | -5.3e-11 | 3.2 / 2.9 |
| gly10 (73) | HF | 26.8 +- 2.1 | 20.5 +- 0.8 | 0.77 [0.69, 0.85] | 10 / 10 | +1.1e-09 | 8.0 / 7.9 |
| gly10 (73) | B3LYP | 27.3 +- 2.2 | 20.5 +- 0.8 | 0.75 [0.72, 0.78] | 10 / 10 | +1.2e-09 | 8.9 / 7.7 |
| gly10 (73) | PBE | 9.5 +- 2.8 | 9.0 +- 1.8 | 0.95 [0.79, 1.14] | 13 / 13 | +1.7e-09 | 7.7 / 7.3 |
| gly15 (108) | HF | 52.3 +- 4.2 | 38.5 +- 7.1 | 0.73 [0.64, 0.84] | 10 / 11 | -6.1e-08 | 3.1 / 5.8 |
| gly15 (108) | B3LYP | 57.0 +- 7.7 | 39.0 +- 6.6 | 0.68 [0.65, 0.71] | 10 / 10 | +1.4e-09 | 7.7 / 5.7 |
| gly15 (108) | PBE | 25.2 +- 1.3 | 15.5 +- 0.5 | 0.61 [0.60, 0.63] | 13 / 13 | +1.5e-11 | 2.8 / 5.8 |
| gly20 (143) | HF | 81.8 +- 7.5 | 59.1 +- 19.6 | 0.72 [0.57, 0.91] | 11 / 11 | +9.1e-08 | 3.5 / 3.5 |
| gly20 (143) | B3LYP | 85.2 +- 14.2 | 57.9 +- 4.6 | 0.68 [0.61, 0.75] | 10 / 10 | -3.0e-08 | 8.2 / 5.6 |
| gly20 (143) | PBE | 44.1 +- 3.7 | 25.4 +- 3.1 | 0.57 [0.55, 0.60] | 13 / 13 | +1.0e-09 | 3.2 / 5.8 |
| gly28 (199) | HF | 156.0 +- 3.6 | 96.5 +- 4.0 | 0.62 [0.58, 0.66] | 11 / 11 | +7.6e-08 | 5.7 / 5.7 |
| gly28 (199) | B3LYP | 162.1 +- 9.1 | 108.2 +- 3.3 | 0.67 [0.63, 0.71] | 11 / 11 | -3.8e-08 | 9.6 / 6.6 |
| gly28 (199) | PBE | 97.9 +- 0.3 | 50.7 +- 2.4 | 0.52 [0.50, 0.54] | 13 / 13 | +1.4e-09 | 4.3 / 5.7 |

Growth t ~ atoms^x, base / now (`memory_mb` differs between some of the sizes, and with it what is kept in memory):

| | 45 -> 100 | 100 -> 198 | gly5 -> gly15 (38 -> 108) | gly15 -> gly28 (108 -> 199) |
|---|---|---|---|---|
| HF | 1.81 / 1.70 | 2.01 / 1.83 | 1.82 / 1.69 | 1.79 / 1.50 |
| B3LYP | 1.78 / 1.66 | 1.53 / 1.50 | 1.63 / 1.44 | 1.71 / 1.67 |
| PBE | 1.85 / 1.79 | 2.40 / 1.77 | 2.06 / 1.66 | 2.22 / 1.94 |

Against strict ORCA values the errors are what they were: 198 atoms HF -2.180, B3LYP -1.769, PBE -0.592 mEh; 100 atoms -0.579, -0.754, -0.333.

What grew, and what it is now (198 atoms, s, base -> now):
- Direct RI-J, once the tensor does not fit: every shell pair with every auxiliary shell. Far ones through multipoles:
  `ri_fit_coulomb` PBE 51.8 -> 17.5, B3LYP 39.2 -> 14.5.
- The model Hessian's exchange: a fitted tensor and nbf^4. Zero differential overlap: no tensor, nbf^3. Chains above all: `soscf`
  gly28 HF 19.7 -> 8.2.
- `memory_mb` counted COSX as 0 MB and RI-J with the buffers of a K that is not built: 100 atoms B3LYP was killed at 10000 MB on 16 GB.
- Second-order steps through matrices of all orbitals, and transposes that miss the TLB at each element above 1000 functions.
- The pivoted Cholesky of D for the XC densities, nbf^2 rank although it gives up on large molecules; F and G of COSX (1 GB) cleared
  by one thread; AO values of all functions on every COSX window.
- `cosx_potential` 101 -> 81 (B3LYP), 123 -> 102 (HF): half of the run now. 55 % of the pairs are kept per block at 100 atoms
  (gly15: 26 to 38 %), so the compact molecules are still far from linear growth there.

Accuracy. HF and B3LYP with COSX end up to 9.1e-8 Eh from the base from 100 atoms on. That is the scatter of these energies: at
`conv=tight` on the final grid the base's own energy goes up and down by 1e-7 Eh from one iteration to the next while the commutator
stays at 5e-8, because the incremental builds collect what the screening drops. After the full builds of the second-order steps base and
now agree: gly15 HF within 3e-9, gly20 HF 1e-10, gly28 HF 4e-10 Eh. `conv=tight` of the base did not converge within
100 iterations for gly20 HF. With 1, 2 and 4 threads 45 atoms agree within 1e-9 Eh (HF), 3e-10 (B3LYP), 0 (PBE).

Cache: cachegrind with the caches of an i7-4790K (32 KB, 8 MB), one thread, 3 iterations B3LYP. Last-level read misses in millions,
base / now: gly5 290 / 213, gly10 1119 / 789. By place (gly5; gly10): `cosx_potential` 110 / 57; 476 / 271, RI-J tensor 81 / 81; 336 / 336,
sgemm and dgemm 37 / 31; 125 / 92, XC densities 18 / 18; 36 / 1, `add_xt_g` 10 / 10; 37 / 36, prescreening of the points and of the pairs
15 / 0; 54 / 0. The RI-J tensor is streamed twice a build; the other half of its misses would need single precision, which is off by 1e-6 Eh.

Leaks: none in DUSK or BITE (valgrind: 0 bytes definitely or indirectly lost; 12 runs in one process: +50 MB, MKL's buffers per thread).

Tried without gain:
- COSX potentials kept in memory: no faster here than computing them (45 atoms HF 13.7 s at 9.7 GB, 14.0 s at 0.6 GB); nor is the AO
  cache of XC (9.44 against 9.40 s). Other processors have another ratio of memory to arithmetic: measure there before removing either.
- The RI-J tensor before the other users of memory: from about 10 GB (gly20) the direct J with its far field is as fast.
  Its pairs are screened already (gly20: 187k of 1.04M rows).
- Coarse COSX grid at 10000 x `integral_threshold`: one or two iterations more. Screening by the elements of K on the final grid:
  5 to 10 % of its time, the energy of gly15 1e-7 Eh off.
- The energy corrected by the asymmetry of the coarse K: that is ten times as large as the error.
- AO cut-off 1e-8: a quarter of the XC loop, but 1e-9 Eh. Only the nonzero columns of D per block: no difference.
- `add_xt_g` in blocks of 128 columns: 10 % of `cosx_dgemm` at 198 atoms, too few tasks for many threads.
- Another exponent in the model Hessian's exchange: gly10 HF 13 instead of 10 iterations.

Smaller grids, opt-in: another 13 to 29 % (PBE of 200 atoms 9 to 11 %), docs/performance-xc.md "Light grids".

Left: `cosx_potential`, `grid_build` (4 s of 58 at 198 atoms PBE: all atoms for each point), `guess` and `jk_setup` (8 s each, B3LYP).
Not measured: ORCA, more than 4 cores, AVX2 or ARM processors, the 476 atoms.

## Range-separated hybrids with COSX (2027-01-02, branch `rsh`)

Machine and settings of the section above, def2-SVP, RI-J + COSX, whole process in s, mean +- standard deviation (runs).
Base: that section's "now".

| case (atoms) | functional | base | now | iterations | E - base / Eh |
|---|---|---|---|---|---|
| gly5 (38) | wB97X | 77.6 +- 7.0 (3) | 9.8 +- 0.5 (3) | 11 / 11 | +1.3e-08 |
| gly5 (38) | HSE06 | 69.8 +- 0.6 (3) | 10.1 +- 0.1 (3) | 10 / 11 | -8.5e-09 |
| sucrose (45) | wB97X | 141.5 +- 3.4 (3) | 18.3 +- 0.3 (3) | 10 / 10 | -9.1e-08 |
| sucrose (45) | wB97M-V | 157.6 +- 3.1 (3) | 23.8 +- 1.6 (3) | 11 / 11 | -5.8e-08 |
| C40H56O4 (100) | wB97X | 2543 (1) | 69.5 +- 1.2 (3) | 10 / 10 | -3.1e-08 |
| C76H98N16O8 (198) | wB97X | not run | 186.9 (1) | - / 11 | - |

The short-range K had a builder of its own: double precision, final grid, nothing stored, every iteration. Now one pass over the
grid has both ranges (docs/cosx.md), and a range-separated hybrid costs about what B3LYP costs (sucrose 15.0, 198 atoms 158.6).
At `conv=tight` old and new agree within 1e-9 to 4e-9 Eh (gly5, NO2, ferrocene; wB97X, CAM-B3LYP, HSE06, LC-wPBE, wB97M-V), at 1, 2 and 4
threads alike. HF, B3LYP and PBE are bit-identical. Peak memory as before, HSE06 of gly5 3.3 -> 6.4 GB: it now stores potentials too, within `memory_mb`.

Not done: HSE06 screens K as if it reached as far as 1/r. erfc would leave out more in large molecules.

## HF and hybrids with RI-JK: quasi-Newton steps from a model Hessian (2026-12-29, branch `area-hf`)

i7-13700, 8 threads on the P cores, `mixed=1 occ_k=1000 xc_coarse=1 xc_final=1e-5`, whole process in s, mean of 3 alternating rounds (+- 95 %).
Base: 6d9b6be. ORCA 6.1.1, RIJCOSX def2/J SloppySCF EasyConv, same machine, same day (n = 3; (1): single run).

| case | base | now | now / base [95 %] | ORCA | iterations base / now / ORCA |
|---|---|---|---|---|---|
| gly3 (24 atoms) HF def2-TZVP | 3.18 | 2.71 | 0.85 [0.81, 0.90] | 16.8 | 11 / 9 / 8 |
| gly3 B3LYP def2-TZVP | 6.30 | 4.80 | 0.76 [0.74, 0.79] | 18.9 | 12 / 10 / 11 |
| gly3+ HF def2-TZVP | 9.00 | 5.02 | 0.56 [0.53, 0.59] | 64.4 (1) | 21 / 13 / 37 |
| gly3+ B3LYP def2-TZVP | 108.6 | 24.5 | 0.23 [0.21, 0.24] | 29.5 | 16 / 38 / 16 |
| ferrocene B3LYP def2-TZVP | 9.33 | 6.50 | 0.70 [0.68, 0.72] | 18.5 | 16 / 16 / 8 |
| ferrocene+ B3LYP def2-TZVP | 18.4 | 18.5, 0.020 Eh lower | 1.00 [0.94, 1.07] | 78.9 | 20 / 27 / 32 |
| Cr(CO)6 B3LYP def2-TZVP | 6.06 | 4.85 | 0.80 [0.69, 0.93] | 14.6 | 16 / 14 / 10 |
| Co(NH3)6 3+ B3LYP def2-TZVP | 4.76 | 3.82 | 0.80 [0.79, 0.82] | 13.7 | 12 / 13 / 11 |
| Fe(H2O)6 2+ distorted, B3LYP def2-TZVP | 31.5 | 6.33 | 0.20 [0.19, 0.21] | 8.0 | 33 / 25 / 7 |
| sucrose+ B3LYP def2-SVP | 173 (1) | 25.1 | - | 39.0 | 13 / 23 / 18 |
| sucrose+ B3LYP def2-TZVP | 207 (1, second order off) | 85.7 | - | 123.0 | 34 / 22 / 18 |
| sucrose HF def2-SVP | 6.18 | 5.41 | 0.88 [0.83, 0.93] | 20.8 | 10 / 8 / 8 |
| sucrose B3LYP def2-SVP | 11.4 | 8.93 | 0.78 [0.69, 0.89] | 17.8 | 11 / 9 / 8 |
| sucrose HF def2-TZVP | 23.2 | 19.4 | 0.84 [0.80, 0.87] | 66.9 | 10 / 8 / 8 |
| sucrose B3LYP def2-TZVP | 33.4 | 25.4 | 0.76 [0.73, 0.79] | 63.5 | 11 / 8 / 10 |
| C40H56O4 HF def2-SVP | 67.0 | 55.3 | 0.83 [0.80, 0.85] | 83.2 | 12 / 9 / 8 |
| C40H56O4 B3LYP def2-SVP | 87.0 | 69.2 | 0.80 [0.73, 0.87] | 75.3 | 13 / 10 / 11 |
| C40H56O4 HF def2-TZVP, `jk = COSX`, 32 GB machine | RI-K tensor on disk, stopped after 2 iterations of 70 s | 171.7 | - | 288 | - / 9 / 9 |

Where it comes from: the second-order solver (10 to 40 response builds of 1 to 1.5 s for gly3+) is not reached any more; one to four
iterations less from the model Hessian; the first step and damped densities without a K build of their own; the final XC grid
evaluated twice instead of in every late iteration.

Error of the converged density against `Convergence::tight()`, 16 cases, largest element: 7e-8 to 9.2e-6 before, 2.8e-7 to 6.4e-6
now, median 1.2e-6 both; energies within 6e-10 Eh before, 2e-10 Eh now.

Tried without gain: `guess_rank_cut` 1e-2 (0.97 to 1.01 of the time), occupied-only K in the DIIS iterations before the quasi-Newton
steps (620 against 548 iterations over 56 cases), the same plus the virtual block of the last full K (661), single precision
down to a commutator of 2e-5 (one iteration more for sucrose HF and C40 B3LYP), renewing the grid correction instead of
going to the final grid (a soft d mode cycled), a lowest-eigenvalue test with a few response builds after every open-shell run
(the model's lowest eigenvalue does not tell saddle from minimum: ferrocene+ HF 0.16 against -0.12 exact).

## NoSpherA2 `-occ` HAR SCF: XC block loop without zero-fill, dgemm assembly, largest blocks first (2026-12-20, AD1, branch `claude/ad1-vxc-assembly`)

Follow-up of AC2 (cases `ac2-alanine-tzvp-pbe0-ri`, `ac2-gly3-tzvp-pbe0-ri`; base claude/integration 756f327). Re-profile
at the base (prof.sh, alanine, 8 threads, AKL006 shared; `$D/bench/20261220-084145-prof-*`), top 5 by self time: MKL
dgemm kernels (kernel_0_b0 10.7, nocopy_nn_b0 7.7, kernel_0 6.6, nocopy_nt_b1 5.0 %), libc 10.0 %, `densities_lr`
5.5 %, the incremental subset gather in the XC block lambda 4.9 %, the `over_blocks` scatter 4.5 %. Stage cpu of the
XC loop (alanine): AO values 0.46 / density 2.40 / libxc 0.83 / Vxc assembly 3.63 s. libc by caller (a script that
walks the gperftools stacks, `$D/logs/ad1/callers.py`): `vector::resize` zero-fill in `ao_block` 2.0 % (AO cache and
uncached-block buffer), RI-K `exchange` 1.3 % (src/integrals, not touched here), the subset buffer 0.6 %, the chunk
triangles 0.4 %.

Changes (src/dft/xc.cpp, each bit-identical except the dgemm one):
1. Block scratch grown, never shrunk (`grow`): a thread_local buffer resized down and up again was zero-filled anew
   whenever a block was larger than the one before; the AO cache vectors use a default-initialising allocator
   (`bite::ao_values` writes every element). Incremental passes: `potential()` takes the kept functions as an index
   list, Z reads their components in place and only the rows of the product (the value; with tau the gradient too)
   are gathered (was all 4-5 components). The scatter adds each run of consecutive global indices (a shell) as one
   contiguous, vectorised piece. ab n = 5: alanine 0.972 [0.963, 0.981], gly3 0.962 [0.952, 0.973].
2. Vxc block product T = A^T Z by dgemm, Vb = upper(T + T^T) (the flops of dsyr2k): alanine 0.986 [0.981, 0.992],
   gly3 no difference (on top of 1).
3. `over_blocks` hands each chunk's blocks to the dynamic schedule largest first (by function count), so a chunk does
   not end on a big block while the other threads wait at the barrier; the scatter still adds in block order:
   alanine 0.979 [0.976, 0.983] (on top of 1+2), gly3 no difference.

Total, ab.sh n = 5, config A, 8 threads, exclusive Debug node AKL006 (`$D/bench/20261220-091832-ad1-final`): alanine
0.950 [0.943, 0.958], gly3 0.928 [0.902, 0.954], RESULT 2 faster / 0 slower; SCF energies bit-identical (largest
difference 0). Config B (GCC + OpenBLAS, 8 threads, shared AKL014 at load 42, n = 5 interleaved, `$D/logs/ad1/b`):
alanine 0.959 [0.854, 1.077], gly3 0.939 [0.902, 0.977]; energies 2e-13 / 7e-12 Eh apart (OpenBLAS dsyr2k against
dgemm rounding). Profile after (`$D/bench/20261220-092253-prof-*`): libc 10.0 -> 6.4 % (no XC caller left above
0.2 %), the subset gather gone, Vxc assembly cpu 3.63 -> 3.40 s. The response (TDDFT, Hessian) and VV10 passes use
the same `potential()` and `over_blocks` (slow-dft, slow-hessian pass).

Not done: SAD per HAR cycle (option c) is 1.3 % of the alanine run (the guess's 13 % is its full Fock build), no cache.
Screening functions in full passes with the incremental bound would keep 87 % of the assembly flops at 1e-12 and
76 % at 1e-10 (alanine, instrumented run): not worth the inexactness. What remains in the XC loop is the dgemm
work (density and assembly), the memory-bound Z build and gradient dots, and the deterministic scatter (~4 %).

## CCSD density: operand permutations into strided dgemm loops (2026-12-20, backlog AA3, branch `claude/aa3-tape-operand-permutes`)

Z7 (next section) left the operand copies into dgemm order, two thirds of `t_tn_permute`, because avoiding them changes
the last bits. `tn::einsum_product` (src/post/tape.hpp) now plans, for a contraction whose one-dgemm path copies an
operand, a loop over one or two labels on strided views (`detail::plan_loop`, cached per spec and shape): a free loop
label picks a block of the product, the blocks run in parallel with one-thread BLAS (mode 1); a summed loop label adds
into the product, one dgemm after the other (mode 0) or, for a small product, in 16 fixed chunks in parallel into private
buffers added in chunk order (mode 2; independent of the thread count). The smaller operand may still be copied. A time
model (one core ~30 G multiply-adds/s with a size penalty, 0.5 ns per permuted element, 4 us per threaded dgemm call)
picks the loop only when it beats copy + one dgemm by 5 % and needs no more temporary elements. Contractions without an
operand copy run as before. Taken at alanine size (o 24, v 95), e.g. `kdac,id->akci` (loop k,a; was a copy of the o v^3
integral), `iacb,jc->ijab` (loop i,a), `kdac,akci->id` and `iacb,ijab->jc` (summed loop over two labels, mode 2),
`kdac,ikcd->ia` (copy of the o^2 v^2 operand instead of the o v^3 one). The o^3 v^3 / o^2 v^3 contractions keep their
copies (the copy is a few % of their dgemm). `tn::strided_gemm` (0 off, 1 model, 2/3 forced) is for the tests.

Bit change: the loops sum in another order. Densities (`BENCH_DENSITY_OUT`, old = claude/integration) differ by at most
3.1e-16 (benzene def2-SVP at memory_mb 1600), 1.4e-16 (benzene default), 1.1e-16 / 9.7e-17 (alanine default / 1600),
8e-17 / 1.7e-16 (water at 1 MB, CH3 UHF), relaxed alanine 6.4e-15; E_CCSD equal in all 14 printed digits.

| config A, 8 threads | default old / new | memory_mb 1600 old / new |
|---|---|---|
| benzene `t_tn_permute` | 4.0 / 2.4 s | 6.6 / 4.4 s |
| alanine `t_tn_permute` | 8.8 / 5.8 s | 15.1 / 11.2 s |
| alanine `t_tn_gemm` | 25.5 / 26.1 s | 25.4 / 26.4 s |
| peak RSS benzene / alanine | 3099 / 3099, 4330 / 4282 MB | 2419 / 2473, 1681 / 1610 MB |

ab.sh n = 5 (`$D/bench/20261220-053431-aa3-def-final`, shared node; `...-050005-aa3-def`, exclusive, first version):
default benzene 0.916 [0.888, 0.943] (0.940 [0.930, 0.950]), alanine 0.929 [0.915, 0.944] (0.945 [0.933, 0.957]);
memory_mb 1600 (first version, exclusive, `...-050935-aa3-1600`) benzene 0.975 [0.966, 0.983], alanine 0.992 [0.984,
0.999]; final version, shared, `...-062751-aa3-1600-final2`: benzene 0.973 [0.964, 0.982], alanine 0.988 [0.971, 1.005]; local -occ density (LNO-CCSD, `u1-ala-dens`, first version, shared, `...-051756-aa3-local`) 0.928 [0.907, 0.950],
at memory_mb 1000 0.896 [0.817, 0.983] (largest energy difference 4.4e-16); post: largest energy difference 0. MKL keeps per-thread packing buffers for the one-thread dgemms: kept, they cost
benzene at 1600 0.1-0.2 GB of peak, so each thread frees them at the end of a parallel loop (no measurable cost); about
55 MB more peak remains there (2413 -> 2470 MB, old median of 8 runs 2413, range 2348-2449): glibc's per-thread malloc
arenas of the worker threads (with `MALLOC_ARENA_MAX=1` new 2398 against old 2413 MB); water at 1 MB 15 -> 32 MB (the
per-thread BLAS state). Alanine is lower at both sizes. Open: a lower peak there needs the one-thread dgemms off the
worker threads' arenas (`cblas_dgemm_batch_strided` under MKL, not tried).

Review (2026-12-20): the parallel loops (modes 1, 2) set BLAS to one thread only inside their region, a no-op for
OpenBLAS (one global count): in config B each of their dgemms above OpenBLAS's threading threshold was threaded from
inside the region, serialised and on std::threads of its own (210 such calls in the config B test). Now set before the
region as well. Config B, same binary (`BENCH_STRIDED_GEMM=0` against the default, dusk_post), benzene def2-SVP CCSD
density, 8 threads, unpinned, n = 5, shared node (`$D/bench/aa3rev`): 0.890 [0.873, 0.907] (24.96 -> 22.21 s). Peak RSS at
memory_mb = the estimate (1597 MB, benzene def2-SVP, frozen core 6, config A, 8 threads, same binary, 2 runs each, old ->
new): relaxed CCSD 1856 -> 1805-1811 MB, CCSD density 1803-1807 -> 1814-1817, CCSD(T) density 1956-1961 -> 1833-1841,
all within estimate + 0.38 GB (1977); E_CCSD equal. ASan + UBSan (`san.sh -R ^cc$`) pass, including a new test with
labels of extent 1 and odd extents.

## NoSpherA2 `-occ` HAR SCF: profile and low-rank XC densities (2026-12-20, backlog AC2, branch `claude/ac2-occ-har-scf`)

Question: NoSpherA2 `-occ` (HAR wavefunction; alanine PBE0 def2-TZVP, RI def2-universal-jkfit, grid 3, DUSK default
Options) spends ~96 % of its run in the DUSK SCF (scout SC8). Bench cases `ac2-alanine-tzvp-pbe0-ri` (228 bf, 13 it.)
and `ac2-gly3-tzvp-pbe0-ri` (469 bf, 12 it.), `dusk_bench`, 8 threads, AKL006 (shared), config A; prof.sh (gperftools)
+ stage timers. Base claude/integration 576ccb8; raw: `$D/bench/20261220-07{2602,2706,4700}-prof-*`, `$D/logs/ac2/`.

| share of wall_run (8 thr.) | alanine base | alanine new | gly3 base |
|---|---|---|---|
| wall_run | 1.88 s | 1.63 s | 8.49 s |
| XC block loop (15 passes: guess, 13 it., 1 response) | 69 % | 65 % | 49 % |
| - of its cpu: density phi D / Vxc assembly / libxc / AO values | 44 / 40 / 9 / 7 % | 33 / 50 / 11 / 6 % | 48 / 42 / 5 / 5 % |
| J/K build (RI-K 13 %, of it dgemm 9 %; RI-J 3 %) | 16 % | 18 % | 36 % |
| guess (SAD + its Fock build) | 13 % | 14 % | 12 % |
| B tensor, Fock diagonalisation, grid, DIIS | 4, 4, 3, 1 % | 4, 4, 3, 1 % | 6, 4, 2, 0 % |

Top 5 by self time, alanine base: MKL dgemm kernels 35.5 % (nocopy_nn 17.5, kernel_0_b0 7.1, kernel_0 6.1, nt_b1 4.8),
libc 9.6 %, `densities` 9.1 %, `over_blocks` 5.1 %, the XC block lambda 4.1 % (RI-K lambda 3.1 %). Everything is DUSK
code or MKL called by DUSK; BITE's share is the B tensor and the grid (< 8 %): no BITE request.

Change (`XC::evaluate`): D[s] = L L^T by pivoted Cholesky (rank nocc for an SCF density), and a block's density from
phi0 L (np nb r) plus (phi0 L) L^T for the gradient dots (GGA, 2 np nb r against np nb^2; LDA and meta-GGA np nb r and
4 np nb r against nb^2) where 1.25 times that is below the dense product. Dense route unchanged for non-PSD D, the
laplacian and blocks without the saving. Alanine density cpu 4.03 -> 2.40 s. `ab.sh` n = 5 (shared AKL006, 8 threads):
alanine 0.884 [0.814, 0.959], gly3 0.942 [0.928, 0.956], RESULT 2 faster / 0 slower; largest energy difference
1.3e-11 Eh. Config B (head node, 4 threads, n = 5 interleaved): alanine 0.895 [0.772, 1.037], density cpu -38 %,
energy 5e-12 Eh apart. Water def2-TZVP E_xc / Vxc of both routes within 2e-15 / 9e-16 (new test). The gain shrinks
with size: nocc grows while the functions per block saturate (sucrose-size molecules stay on the dense route).

Not changed, for NoSpherA2: `-occ` starts every HAR cycle from SAD (no `set_guess`, 13 iterations); a patch proposal
that seeds the SCF from the previous cycle's `<stem>.owf.fchk` (existing `dusk_guess_from_fchk`, silent SAD fallback,
`scf.guess = "sad"` to switch off) is `$D/logs/ac2/nosphera2_occ_warm_start.patch` (not compiled). The Vxc assembly
(phi^T Z, now the largest XC part) has no factored form.

## CCSD density: tape permutations (2026-12-20, backlog Z7, branch `claude/z7-cc-tape-permutes`)

Question: how much of NoSpherA2's closed-shell CCSD density (`cc`, Lambda + density, no (T)) is tensor permutation, and
can it be cut without changing a bit? Case `z7-alanine-ccsd-dens` (alanine def2-SVP, 119 functions, `dusk_post ... cc 0
new d`), config A, 8 threads, `OMP_PLACES=cores OMP_PROC_BIND=close`, shared Debug/GPU nodes, at the default `memory_mb`
(8000: blocks in memory) and at 1600 ((ia|bc) and (ac|bd) on disk, the streamed route).

### Profile (base 378dd82, prof.sh, one run each)

| | default | memory_mb 1600 |
|---|---|---|
| wall | 66.1 s | 142.4 s |
| `t_tn_permute` | 10.8 s (16.3 %) | 21.3 s (15.0 %) |
| `t_tn_gemm` / `t_cc_vvvv` / `t_tn_streamed` / `t_tn_backward` | 34.0 / 7.4 / - / 4.8 s | 33.1 / 24.9 / 10.6 / 7.0 s |
| gperftools top | MKL dgemm 50 %, libc 16 %, permute tile loop 10 %, axpy 3 % | libc 36 % (disk route copies), dgemm 32 %, permute 7 % |

Where the permutations come from (a temporary per-call-site timer, not committed; seconds, default / 1600): operands
copied into a matrix order for dgemm 5.0 / 15.2 (forward 2.3 / 7.2, backward 2.7 / 8.0; the largest are the o v^3
constants `kdac->kcda`, `kdac->kacd`, `iacb->iabc`, 0.2-0.3 s each per run), products permuted to the output order
1.1 / 4.5 forward and 0.95 / 6.5 backward (of these 3.1 s at 1600 in one streamed backward sum,
`kdac,kaij->ijcd`, permuted batch by batch), plain `perm` ops 0.2 / 0.5. The kernel itself is near its limit: on a
compute node (8 threads, `$D/bench/z7/pbench`) permute moves 34-46 GB/s against 68-79 GB/s for a parallel memcpy with
streaming stores; with ordinary stores (a write-allocate read per line) the ceiling is about two thirds of memcpy.

### Changes (bit-identical: every element is added once, in the order of the copy + axpy before)

- `tn::permute_kernel<Add>`: the tiled/slab permute with output strides, also adding (`permute_add`, and
  `permute_add_axis` into the rows of one axis of a larger tensor).
- `Tape::backward`: a contraction whose gradient goes into an already started `g[var]` and whose product is not in
  var's order is permuted straight into it (`acc_einsum`); a `perm` op with alpha 1 likewise.
- Streamed contractions (integrals on disk): a batch sum over the streamed label is kept in the product order and
  permuted once at the end (`streamed_finish`) instead of once per batch; a share that lands in rows of the output is
  added there permuted; the product goes back to the pool as before (without it every batch zero-filled a fresh buffer).
- Not done: the operand permutations (two thirds of the time). Avoiding them means other dgemm shapes (batched over one
  label, or `lda` tricks), which changes the summation order and so the last bits; and streaming stores in the kernel.

### Result (final binaries, b5074d9 against integration 91fc98a, same node, alternating, medians of 3; `$D/bench/z7/timers2`)

| | default old / new | 1600 old / new |
|---|---|---|
| wall | 67.9 / 68.9 s | 161.2 / 158.9 s |
| `t_tn_permute` | 10.8 / 11.5 s (16.0 / 16.7 %) | 27.2 / 22.2 s (16.8 / 14.0 %) |
| `t_tn_backward` | 5.2 / 4.7 s | 8.1 / 7.5 s |
| `t_tn_streamed` | - | 12.6 / 11.9 s |
| peak RSS | 4328 / 4330 MB | 1682 / 1679 MB |

At the default memory the fused adds move time from `tn_backward` (the axpy) into `tn_permute` (the add in the kernel)
and the wall time does not change measurably; at 1600 the streamed sums save about a fifth of `tn_permute`, 1-4 % of
the wall time (shared nodes). Densities (`BENCH_DENSITY_OUT`, %.17g) and energies are byte-identical for water (RHF
default and 1 MB, CCSD(T) density), CH3 UHF (spin-blocked and spin-orbital), benzene at 1600, alanine at default and
1600. ab.sh n = 5 (shared nodes, `$D/bench/20261220-011557-z7f-1600`, `...-011604-z7f-aladef`):
alanine default 0.989 [0.989, 0.990], alanine 1600 0.953 [0.918, 0.990], benzene 1600 0.993 [0.980, 1.007];
`RESULT: 1 faster / 0 slower / 0 no difference` (default), `RESULT: 1 faster / 0 slower / 1 no difference` (1600),
largest energy difference 0. Gains stay below the backlog's 10 % mark: what is left of the permutation time needs
bit-changing dgemm shapes.

## Config B RI-JK gap: the B tensor ran in BITE's scalar fallback (2026-12-19, backlog V10, branch `claude/v10-cfgb-rik`)

Question (V10): config B (GCC 11.5, libgomp, pthreads OpenBLAS 0.3.34, BITE built with `BITE_BLAS=NONE`) RI-HF was
4.8-5.7x config A in BENCH_W51. X2 fixed the RI-K half-transform regression. Is the rest OpenBLAS's dgemm/dsyrk on
RI-K's shapes?

**Answer: no. RI-K's BLAS takes the same time in both configs. The gap was the setup of the B tensor.** With
`BITE_BLAS=NONE`, BITE does `B = (mu nu|P) X` in `bite::DensityFitter::b_tensor_pairs` with its built-in
`trmm_right_upper`, an axpy loop over one row at a time. It also forms X = L^-T by scalar forward substitution
(`invert_lower`). Profile of B on sucrose RI-HF (gperftools, 8 threads; prof.sh is A only, so the job was written by
hand with the same profiler): `trmm_right_upper` 60 %, libopenblas 23 %, `dot` 4 %, `invert_lower` 3.7 %. In A, MKL's
dgemm kernels lead. Per-section times (s) at the parent aece045, all from one node (AKL006), n = 4:

| case | cfg | wall_run | ri_btensor | ri_fitter | ri_j | ri_k_dgemm | ri_k_dsyrk |
|---|---|---|---|---|---|---|---|
| sucrose RI-HF | A | 8.09 | 1.50 | 0.09 | 0.44 | 3.89 | 1.62 |
| sucrose RI-HF | B | 25.96 | 18.12 | 0.99 | 0.52 | 4.00 | 1.74 |
| sucrose RI-PBE | A | 10.92 | 1.64 | 0.09 | 0.52 | - | - |
| sucrose RI-PBE | B | 27.83 | 17.00 | 0.98 | 0.61 | - | - |

The B tensor is built inside the SCF's first Fock build, so it counts in `wall_run`. Because RI-K's sections already
match A, no change of dgemm shapes, batching or BLAS thread counts in the exchange loop can close this gap.

Fix in DUSK (`src/integrals/ri_jk.cpp`, under `DUSK_BITE_NO_BLAS`, which CMake defines for a BITE without BLAS):
BITE still computes the three-index integrals (`bite::coulomb_3c_pairs`) and decides between the Cholesky and eigen
paths. DUSK then forms X itself: LAPACK dpotrf + dtrtri of `metric()`, run sequentially and kept in the RIBuilder; on
the eigen path BITE's X is used. DUSK also does the product itself. It follows BITE's `apply_inverse_root` with a BLAS:
fixed blocks of 64 (naux > 2048: 128) nonzero rows, one sequential dtrmm per block (dgemm over the kept modes on the
eigen path), and OpenMP over the blocks under `ThreadScope(1)`. B is therefore the same for every thread count. Config
A calls `b_tensor_pairs` as before.

After the fix: A = parent aece045, B before = parent, B after = d485e20. One shared node (AKL003G), 8 threads, B
unpinned, `OMP_WAIT_POLICY=passive`, n = 5 interleaved rounds, minimum of 2 in-process repeats after a warm-up
(`bench/v10/v10_run.py` under `$D/bench`). Ratio = geometric mean of the paired rounds with a 95 % t interval:

| case | A s | B before s | B after s | B/A before | B/A after | after/before (B) |
|---|---|---|---|---|---|---|
| sucrose RI-HF | 8.70 | 24.22 | 9.89 | 2.78 [2.40, 3.23] | 1.07 [0.88, 1.29] | 0.38 [0.35, 0.43] |
| sucrose RI-PBE | 10.42 | 27.18 | 13.80 | 2.47 [2.04, 2.99] | 1.32 [1.25, 1.38] | 0.53 [0.42, 0.67] |
| alanine RI-HF | 0.170 | 0.304 | 0.227 | 1.72 [1.52, 1.95] | 1.30 [1.18, 1.43] | 0.76 [0.68, 0.84] |
| alanine RI-PBE | 0.971 | 1.283 | 1.246 | 1.28 [1.16, 1.41] | 1.24 [1.08, 1.44] | 0.97 [0.91, 1.04] |

Sucrose `ri_btensor`: A 1.59 s, B 16.0 s before, 1.68 s after.

What is left of B/A:
- `ri_fitter`, 1.0 s against A's 0.09 s. This is BITE's fallback Cholesky and condition estimate inside the
  `DensityFitter` constructor, which DUSK cannot replace without bypassing the fitter. It is a BITE item: build BITE
  with a BLAS for config B, or use a blocked fallback.
- RI-PBE's XC block loop, 8.3 s against 6.9 s. This is not RI.
- `ri_j` is 1.5-2x A on that node (0.9 s against 0.5 s). It is bound by memory bandwidth, and B is unpinned.

Energies:
- Config A: bit-identical (tight sucrose RI-HF and RI-PBE, %.17g).
- Config B: changes by the rounding of X and B only. Sucrose RI-HF, tight convergence: 1.4e-10 Eh (1e-13 relative).
  Before the change, A and B already differed by 1.2e-10. Alanine: 1e-11 at default convergence.
- B tensor of the water-dimer test against BITE's own: 1.4e-12 of max|B|. Almost all of that comes from the second
  Cholesky; BITE's X with DUSK's product gave 1.9e-12 Eh in the alanine energy.
- Config A, the same binaries as before in the code they run: new/old on AKL027, n = 3-4 (`v10_run.py`): sucrose RI-HF
  0.999 [0.981, 1.018], sucrose RI-PBE 0.963 [0.883, 1.051], alanine RI-HF 0.950 [0.812, 1.113], alanine RI-PBE
  0.988 [0.952, 1.026]. The energies are identical.
  `ab.sh` (old aece045, new 9476a1b), shared node AKL032, n = 5, the 4 cases: geometric mean 0.999, largest energy
  difference 0. `RESULT: 0 faster / 0 slower / 4 no difference`.

## NoSpherA2 XCW: integral file written in the background; RI-K B C_occ reuse dropped (2026-12-19, backlog Y2, branch `claude/y2-xcw-eri-save`)

V1's setup (section below): NoSpherA2 dusk-bite 9202b10 built by `gate.sh`, `-do_XCW` on P1 (def2-SVP, 280 bf), 8
threads, `-mem 24000`, `NOSPHERA2_DUSK_VERBOSE=2`; base = gate build of claude/integration d0737b4, new = this branch
(1797a5b + the reverted 0eba31c); one shared Slurm job (AKL003G, Xeon 8160), base and new alternating per round.
Scripts and logs `$D/logs/y2/` (ysweep.sh, sw1, sw2; ratio by `$D/logs/v1/abstat.py`).

**(a) `save_eri`, kept.** Every run computes the integrals and writes the file (removed before each run). The write
now runs on a std::thread while the SCF iterates; `SCF::run` waits for it before it returns.

| P1, `save_eri`, n = 5 | base | new |
|---|---|---|
| wall (mean) | 25.25 s | 23.00 s |
| ratio new/old | | **0.911 [0.876, 0.948]** |
| write of the 2.8 GB file | 5.8 s (V1), before iteration 1 | 6.1-6.4 s, beside lambda 0 |
| wait for it at the end of lambda 0 (`eri_file_wait`) | | 3.85-4.11 s |
| J/K builds / responses / final energy | 60 / 226 / -1984.6062034537 | the same |

The two files are identical (`cmp`, md5 60f42da5...). Lambda 0 lasts only ~2.3 s after the integrals, so ~4 s of
the write still waits. Waiting at the SCF's destruction instead would hide the rest in XCW (NoSpherA2 keeps one `SCF`
for all lambdas), but `run()` could then return before the file is complete and a write error could no longer be
thrown from it: not done.

**(b) RI-K: B C_occ of the Fock build for the first response, measured and dropped.** `build_occ` wrote its half
transform into the response buffer when one was held (responses earlier in the run; no extra memory) and the first
response at the same orbitals skipped its B Co (bit-identical K, test written). With `df_basis
def2-universal-jkfit`: half transforms 86 -> 79 per run (the first reference of each lambda has no buffer yet; V1's 12
needs one more), their time 5.75 -> 5.45 s (mean of 8), builds and energies unchanged, but the wall ratio was 0.960
[0.864, 1.067] (n = 5) and 1.037 [1.002, 1.074] (n = 8, same node): writing into the large buffer and copying each
block back costs about what the saved transforms gain. Reverted (a882db9).

## NoSpherA2 XCW at a realistic size: where the time goes (2026-12-19, backlog V1, branch `claude/v1-xcw-realistic`)

NoSpherA2 dusk-bite 9202b10 CLI built by `gate.sh` against claude/integration 5e15301, `-do_XCW` on the P1 fixture
(C7H6ClN3O4S2, 23 atoms, all 3216 reflections of P1_test.hkl), def2-SVP (280 bf), `normal normal_conv params 177 rhf`,
lambda 0..0.05 step 0.01 (6 SCF runs, lambda > 0 warm-started), 8 threads (`-cpus 8`), `-mem 24000` (memory_mb 12000),
one shared Slurm node (Xeon 8160). Variants: `df_basis def2-universal-jkfit` (ri), plus `hessian_df_basis` of the same
basis (rih), stored integrals read from `read_eri` (eri), eri plus `hessian_df_basis` (erih). DUSK's timer table
(`-tune NOSPHERA2_DUSK_VERBOSE=2`, cumulative over the 6 runs) and gperftools. Scripts and data `$D/logs/v1/`
(mkjob.sh, sweep.sh, summ.py, abstat.py, abtests.sh).

Split of one ri run (22.5 s wall; mean of 3: 20.2 s) and one eri run (20.9 s; 19.7 s):

| section | ri: calls | s | share | eri: s | share | owner |
|---|---:|---:|---:|---:|---:|---|
| J/K builds (40 Fock incl. 6 confirmations, 26 response) | 66 | 10.59 | 47 % | 6.28 | 30 % | DUSK (RI-K) / BITE (stored) |
|  of which RI-K half transform / contraction / RI-J | 92/80/66 | 6.14/3.16/0.73 | | | | DUSK |
| `perturbation_response` (XCW response) | 226 | 7.34 | 33 % | 7.23 | 35 % | NoSpherA2 |
|  of which asked by `trah_precondition` (10 CG steps) | ~200 | 6.33 incl. | 28 % | 6.24 | 30 % | DUSK's choice |
| `perturbation_eval` | 39 | 1.13 | 5 % | 1.08 | 5 % | NoSpherA2 |
| TRAH algebra (`second_order` + `trah_precondition` exclusive) | | 1.3 | 6 % | 1.3 | 6 % | DUSK |
| setup: B tensor + fitter / integral file read | | 0.43 | 2 % | 3.41 | 16 % | DUSK / BITE |
| guess, diagonalisation, commutator, DIIS, SOSCF | | 0.7 | 3 % | 0.4 | 2 % | DUSK |
| outside `SCF::run` (NoSpherA2 setup, grid, structure factors, files) | | ~2 | 9 % | ~2 | 10 % | NoSpherA2 |

- RI-K runs near the machine: the half transform at ~250 GF/s, the contraction at ~300 GF/s on 8 cores (about 55 % of
  AVX-512 peak); its cost is the count of builds. Lambda 0 (DIIS, then SOSCF) is 18 builds, each later lambda ~10
  (4-5 Fock builds incl. the confirmation, ~5 responses).
- The post-run eigenvalue check (`Trah::lowest_eigenvalue`) does not run in XCW: lambda 0 converges without second order,
  the warm-started lambdas skip it (`warm_start_eigenvalue_check` false). It costs nothing here.
- rih = ri (21.0 vs 22.0 s, one profile each): the Hessian builder is a second B tensor of the same basis. erih: the RI
  response builds cost ~157 ms against ~94 ms for a stored J/K build.
- Stored integrals (2654 MB): computed in 1.65 s, written to the file in 5.8 s on the first run, read back in 3.4 s
  (BITE reads and checksums single-threaded; /work is NFS): reading costs twice the computation.
- `trah_refine_steps` (scratch build with an environment override, n = 3, ratio to 10 steps): 2 steps ri 0.892
  [0.887, 0.898], eri 0.858 [0.753, 0.976] (responses 226 -> 145, J/K builds 66 -> 69, final energies within 3e-8 Eh);
  4 steps 1.01 [0.80, 1.28]; 0 steps 1.20 (101 J/K builds). As on the sto-3g tests (U3), 2 steps pay although a
  response here costs a third of an RI J/K build; the default stays 10 (U3) and the setting goes to NoSpherA2
  (`$D/logs/v1/nosphera2_patch_proposal.md`, with the integral-file and hessian_df_basis findings).

**Changed in DUSK.** The confirmation iteration (`Options::confirm_convergence`, every NoSpherA2 SCF) rebuilt J/K at the
converged density, which the last iteration had just built in full (always under second order). FockModel now keeps a
full double-precision J/K (and a full Vxc) of a bitwise-equal density for that build (`reuse_built`); the terms are
evaluated again, the build is still counted. One J/K build of ~10 per warm-started lambda.
Before/after (gate builds of 5e15301 and of this branch; U10, merged in between, leaves HF with a perturbation response
as it was; one node, alternating, n = 5, ratio new/old with 95 % interval): ri 25.0 -> 23.6 s, 0.943 [0.898, 0.991],
J/K builds 66 -> 60, perturbation responses 226 = 226, final energy -1984.6052365242 -> ...5198 Eh (within
normal_conv); eri 21.5 -> 20.7 s, 0.964 [0.897, 1.037], 66 -> 60, energy unchanged to 1e-10. NoSpherA2's XCW gate tests
(sto-3g, J/K ~3 ms: little to gain): P1_test_XCW 0.989 [0.967, 1.011], P1_test_XCW_incremental 1.003 [0.942, 1.068],
P1_F2_test_XCW 0.990 [0.927, 1.058], MethodSwitchesReachTheSameSteps 0.995 [0.973, 1.017],
HessianVectorProductMatchesFiniteDifference 0.908 [0.901, 0.915] (many short SCFs, each with a confirmation).
Not done (open): the first response build at each TRAH reference recomputes B C_occ, which the Fock build of the same
orbitals had just formed (12 of 92 RI-K half transforms here, ~4 %).

## TRAH second order for DFT: where the products go (2026-12-19, backlog U10, branch `claude/u10-trah-dft-cost`)

BENCH_W51 s.3 found `second_order = on` 5.5x (r2SCAN) and 5.2x (TPSS) the DIIS time on alanine. Base 7d80b7d, alanine
def2-SVP RI (def2-universal-jkfit), grid 3, `dusk_bench` with `BENCH_OPTS="second_order=on"`, 8 threads, AKL006.

### Profile (r2SCAN, base)

wall_run 7.8 s, 7 iterations (6 TRAH steps from SAD). XC response 6.0 s (77 %), XC evaluations 0.6 s (8), TRAH algebra
0.85 s exclusive (the CG refinement's dot products, `orthonormalise`), RI-J 0.11 s. **101 response builds**: 41 in the
Davidson micro-iterations (per step 6, 6, 6, 5, 9, 9; HF from the same start: 2, 2, 3, 4) and **60 in the
lowest-eigenvalue check after the run**, which ended at its cap unconverged. Per response build about half the grid
work is the density change (phi dD on 4 np rows for a meta-GGA), half the Vxc assembly; libxc's fxc is computed once
per reference and kept (already so before U10). gperftools: MKL dgemm 61 % (densities, potential), `dot` 8 %.

### What was changed

1. Preconditioner (a599eab). The CG refinement on the J/K memory (U3) rests, without a perturbation response, on the
   memory alone; with an XC kernel that memory is stale across references and the refined corrections slowed the
   Davidson (PBE step 4: 17 products, the residual growing for 12 of them). Experiments on the base: memory size 80 or
   200 and 30/50 CG steps did not change the counts; not carrying the memory across references gave 34/32/32
   (r2SCAN/PBE/B3LYP); the diagonal alone 24/27/24 (was 41/50/27). Taken: the diagonal when an XC functional and no
   perturbation response; HF keeps the refinement (11 products against 13 with the diagonal), XCW-type terms too.
   Solver products, base -> new: alanine def2-SVP r2SCAN 41 -> 24, PBE 50 -> 27, B3LYP 27 -> 24; def2-TZVP r2SCAN
   40 -> 26, PBE 47 -> 26; gly3 r2SCAN 19 -> 12, PBE 31 -> 17, B3LYP 20 -> 12; small molecules lose a little (water
   7 -> 9-10, acetaldehyde PBE 13 -> 15, B3LYP 10 -> 13, benzene 9-10 -> 10-12) where 40 memory vectors span much of
   the rotation space. Macro iterations unchanged in all 17 cases (5-7) but one (acetaldehyde PBE 6 -> 5).
2. Meta-GGA density change from the orbital factors (7af5cab): dD = Co Y^T + Y Co^T, so phi_c [Co | Y] (2 nocc
   columns) replaces phi_c dD (nb columns) in blocks wider than 2 nocc; same values to rounding (test 1e-12).
3. The lowest-eigenvalue check (65e8e45): its start vector had 1e-2 noise per element (norm 0.48 over 2280
   rotations), first Ritz value 4.5 against a smallest diagonal element of 0.36 (PBE); 60 products, residual 1.8,
   reported 4.0 (r2SCAN 3.9). With noise of norm 1e-2 (as `lowest_mode`): r2SCAN 0.512, PBE 0.397, equal to
   stability_check's Davidson, in ~11-15 products. Run totals (Result::response_builds): r2SCAN 101 -> 35, PBE 110 -> 39.

Energies: within 1e-10 of the base in every case (largest gly3 r2SCAN 8.0e-11; alanine 2-11e-12), default criteria.

### Timing

`ab.sh` base 7d80b7d -> 65e8e45, `BENCH_OPTS="second_order=on"`, n = 5, 8 threads, shared AKL002G (load ~20),
`bench/20261219-140953-u10-so`: median wall_run old -> new, ratio new/old [95 %]:

| case (alanine def2-SVP RI) | old s | new s | new/old |
|---|---|---|---|
| r2SCAN | 10.61 | 3.72 | 0.344 [0.329, 0.359] |
| TPSS | 11.55 | 4.00 | 0.347 [0.330, 0.366] |
| PBE | 5.44 | 1.97 | 0.346 [0.317, 0.378] |
| B3LYP | 4.54 | 2.40 | 0.532 [0.477, 0.593] |

RESULT: 4 faster / 0 slower; largest energy difference 5.1e-12. Most of the gain is the eigenvalue check (60 -> ~11
products), then the preconditioner; the factored meta-GGA densities alone changed r2SCAN's per-product time little
next to the Vxc assembly (not separately timed). The DIIS path is untouched (no product is made there). NoSpherA2 gate
(fast, AKL002G, same node type as the U12 gate run of 14:04): 390/390, its 149 Xcw/P1 tests 339.6 s (U12 tree) and
328.6 s (this branch) summed ctest times, no slowdown; XCW is HF with a perturbation response, so its products are
unchanged apart from the eigenvalue check after a cold second-order run.

Review (2026-12-19, base 7d80b7d against 65e8e45, `dusk_cli`, 16 threads, AKL006). Lowest Hessian eigenvalue after
the run against the first Davidson of `stability_check` (both with 65e8e45): equal to the printed digits for water
HF/r2SCAN/B3LYP, alanine HF/r2SCAN/B3LYP, AuH PBE, stretched I2 (4.5 A) RKS PBE, N2 at 2.2 A RKS PBE, water4/TZVP TPSS,
TiO triplet UKS PBE and r2SCAN, and the saddles stretched H2 UB3LYP (-0.2935) and stretched I2 UKS PBE (-0.0723). The
base had reported 0.668 for that I2 saddle (a minimum), 0.321 for N2 (0.139), 7.40 for water4 (0.880), 0.183 for TiO
PBE (6.1e-5). Where `stability_check` stops at its first negative Ritz value (stretched water UHF/UKS, O2 singlet, N2
UB3LYP) the check after the run is lower, as a converged lowest eigenvalue must be. Nothing in DUSK acts on the value
(Result, JSON, C API only). HF runs and DFT with PCM (water PBE/B3LYP/r2SCAN, alanine HF) bit-identical to the base;
NoSpherA2 gate P1 XCW outputs (wfn, fchk, tscb of all six points) byte-identical. Hard DFT cases, `second_order` on /
auto, macro iterations base -> new: stretched water UKS PBE 7 -> 6, N2 2.2 A RKS PBE 4 -> 5, water4 TPSS 5 -> 6, TiO
UKS PBE 14 -> 12, TiO UKS r2SCAN (auto) 14 -> 10, the rest equal (AuH, AgH, I2 RKS/UKS, N2 UB3LYP, HI, stretched water
UKS r2SCAN); all converge. TiO UKS r2SCAN reaches a different local minimum 1.5e-5 Eh lower than the base's (both
minima by `stability_check`), so "within 1e-10 of the base" holds for single-solution cases only. slow-solver,
slow-hard, slow-convergence: same messages as the base apart from the eigenvalue check's product counts.

Not changed: the per-product Vxc assembly (phi^T Z, nb^2 per point row), GGA densities (the factored form needs the
gradient rows too and is not cheaper there), the micro-iteration tolerance. Still open: second order stays slower than
DIIS on these easy cases (a response build costs about one XC evaluation, DIIS needs 15 evaluations, TRAH 7 + ~24).

## Local CCSD density profile (2026-12-19, backlog U5, branch `claude/u5-local-ccsd-profile`)

Question: where does NoSpherA2's `-occ` local CCSD density (LNO-CCSD, `density = true`, default LNO 1e-6, frozen core,
no fitting basis; `dusk_local ... local 1e-6 0 0 D`) spend its time after U1 and U4? Config A, 8 threads,
`OMP_PLACES=cores OMP_PROC_BIND=close`, default `memory_mb` 8000 (NoSpherA2 passes half of the free memory; at 8000
alanine keeps its AO tensor, the C6 alkane takes BITE's mo_eri per cluster). gly3 (237 functions, ~37 clusters of up to
~140 orbitals) takes hours, so the C6H14 alkane (154 functions, 19 clusters, LNOs 57-91) is the larger proxy. With
`aux_basis` the density is not implemented (local_correlation refuses it), so only the exact-integral route is profiled.
Profile: gperftools (prof.sh, main thread; libc samples attributed to their callers with a small script,
`$D/work_u5/prof_callers.py`), `$D/bench/20261219-140015-prof-u5-local-ccsd-profile-u1-ala-dens` and
`...-140019-...-u5-c6-dens`.

### Where the time went (base 7d80b7d)

| main-thread share | alanine (155 s) | C6H14 (340 s) |
|---|---|---|
| MKL dgemm (tape einsums, transform) | 37 % | 37 % |
| libc memset / memcpy | 33 %: tape backward 9.5, Tape::sum 4.0, transform_eri 6.4, DIIS / flat copies ~3 | 22 % |
| `ccdetail::Diis::next` (serial overlaps and combination) | 9.3 % | 6.1 % |
| tape permute / axpy kernels | 11 % | 10 % |
| BITE mo_eri (per cluster, not the AO route) | - | 26 % (t_post_mo_eri 88 s) |

By timer (exclusive s, alanine): tn_gemm 48, tn_permute 23, tn_backward 19, cc_amplitudes 15, post_transform 15,
cc_lambda 13, cc_vvvv 10, tn_add 9. Three costs had a serial cause outside the tape: (1) the CC solvers' own loops
(cc_amplitudes + cc_lambda exclusive, 18 %): DIIS overlaps and extrapolation on one thread, copies of every vector
into the history, the flat amplitude / Jacobi-step vectors, the Lambda residual's symmetrisation and max |r| on one
thread in freshly zeroed vectors; (2) `transform_eri`'s quarter steps zero-filled their outputs (up to nbf^3 n doubles,
about 2.7 GB per alanine cluster) on one thread before dgemm overwrote them; (3) the tape's own copies and zero fills
(backward, `Tape::sum`, `take`), left alone here: U12 (tape backward memory) rewrites that code.

### Changes (bit-identical: every sum keeps its serial order)

- `ccdetail::Diis`: new overlaps one stored vector per thread, combination in element chunks, vectors moved into the
  history (in memory; the disk history stays serial). Test "cc: DIIS steps of long vectors are the same on one thread,
  on several and on disk".
- `cc_rhf.cpp` amplitude and Lambda solvers: Jacobi step, symmetrisation, max |r| and copy-back threaded, buffers from
  the tape pool.
- `transform_eri`: intermediates in buffers that are not zero-filled (same dgemm calls).

### Result (one run each on one shared node, AKL010, 8 threads; `$D/work_u5/phases-*`)

| case | wall old -> new (s) | post_transform | cc_amplitudes | cc_lambda | peak RSS (MB) |
|---|---|---|---|---|---|
| water dimer | 2.39 -> 2.17 | 0.21 -> 0.10 | 0.17 -> 0.12 | 0.13 -> 0.09 | 246 -> 239 |
| alanine | 181.0 -> 150.9 | 16.6 -> 8.2 | 17.8 -> 5.4 | 14.6 -> 4.1 | 5925 -> 5445 |
| C6H14 | 232.4 -> 213.2 | (mo_eri route) | 18.3 -> 6.1 | 12.0 -> 3.6 | 4870 -> 4795 |

A second run on a loaded node (AKL002G): alanine 211.9 -> 195.6 s, C6H14 286.0 -> 260.9 s, the same phase drops.
Energies and the density fingerprints (`dn_`, `dw_`, %.17g) identical old/new in all runs. ab.sh n = 5 (shared
AKL002G, load 16-31, new/old [95 %]): alanine 0.850 [0.769, 0.940], water dimer 0.929 [0.884, 0.976], alanine at
`memory_mb` 1000 (mo_eri route) 0.961 [0.929, 0.995] (`$D/bench/20261219-144212-u5-ala-sh`, RESULT: 3 faster / 0
slower / 0 no difference); C6H14 0.979 [0.918, 1.045], no difference within the interval on that node, whose 16
allowed cpus were scattered hyperthreads of both sockets (`20261219-142656-u5-c6`).

What is left (alanine after): tape einsum dgemm 61 s, tn_permute 25, tn_backward 21, cc_vvvv 13, tn_add 9, i.e. the
tape (about 80 % of the run); its serial copies and zero fills (libc 13 % of the main thread before) are the next
target once U12 has landed. At `memory_mb` 8000 the C6 alkane's clusters take BITE's mo_eri (26 % of its run);
NoSpherA2's half of the free memory keeps the AO tensor on most machines.

## Small-molecule fixed costs at high thread counts (2026-12-19, backlog P3, branch `claude/p3-fixed-costs`)

Question: after P1, P2, P7, S5 and F5b, where do alanine runs spend the time that does not shrink with threads?
`dusk_bench` (RI-JK, def2-universal-jkfit, grid 3, default convergence), config A (clang 19, static MKL, libiomp5),
`OMP_PLACES=cores OMP_PROC_BIND=close`, Slurm shared allocations of 48 cpus (24 cores and their hyperthreads) on
Xeon 8160 nodes (2 x 24 cores), load 20-43. An exclusive node was not to be had (expected start 6 h later), so the
46-thread column runs on hyperthreads of 24 cores; it is slower than 23 threads in every case. Driver and raw CSVs
(all `t_` sections per run): cluster `$D/bench/p3/` (`sec.sh`, `sec_ab.py`; profile `20261219-071953-base-sh`, A/B
`20261219-074420-ab-sec`).

### Where the time went (base 9a6a576, 23 threads)

| case | wall_run | largest sections (s) |
|---|---|---|
| def2-SVP HF (nbf 119) | 0.13 | B tensor 0.023, RI-K dgemm 0.019, Fock diagonalisation 0.019, RI-K dsyrk 0.014, RI-J 0.010, DIIS 0.007 |
| def2-SVP PBE | 0.45 | XC blocks 0.29, grid 0.040, Fock diagonalisation 0.028, RI-J 0.023, B tensor 0.023, DIIS 0.013 |
| def2-TZVP HF (nbf 228) | 0.53 | RI-K dgemm 0.11, RI-J 0.077, B tensor 0.073, Fock diagonalisation 0.071, RI-K dsyrk 0.039, guess 0.032, DIIS 0.022 |
| def2-TZVP PBE | 1.28 | XC blocks 0.78, RI-J 0.11, Fock diagonalisation 0.11, B tensor 0.066, DIIS 0.044, grid 0.040, guess 0.031 |

RI-J and the B tensor scaled worst (TZVP RI-J 0.35 s at 1 thread, 0.074 at 8, 0.077-0.113 at 23): B was zeroed by
one thread (value-initialised `std::vector`), so all its pages lay on one socket and the bandwidth-bound RI-J passes and
the RI-K half transform read half of it remotely. The Fock diagonalisation is flat in the thread count: 80-85 % of it
is the serial `dsyevd` (5-6 ms per call at nbf 228, 1.6 ms at 119; measured with a temporary sub-timer, not kept).
DIIS is serial and recomputed every CDIIS overlap in every iteration.

### Changes

1. `ri_jk`: B (and the float B of `ri_single_precision`) is allocated without initialisation and zeroed by a parallel
   loop over its rows (schedule static, the builder's team) before the fitter fills it (f9381c1).
2. `diis`: CDIIS keeps the overlaps `<e_i|e_j>` of the stored error vectors; `push` computes the new row only (a05d6fa).

Both leave every number bit-identical (same values, same dot products in the same order): largest |dE| old/new 0 in all
4 x 4 x 5 paired runs.

### Results

Paired A/B, same allocation (node AKL048, cpus on both sockets), old = 9a6a576, new = a05d6fa, n = 5 fresh processes
per point (min of in-process repeats 2-3), order old/new per round; medians and new/old with 95 % t interval:

| case | threads | wall_run old -> new (s) | new/old | RI-J | B tensor | DIIS |
|---|---|---|---|---|---|---|
| SVP HF | 1 | 0.785 -> 0.793 | 1.01 [0.96, 1.07] | 1.01 [0.96, 1.05] | 1.02 [0.99, 1.05] | 0.50 [0.45, 0.55] |
| SVP HF | 8 | 0.184 -> 0.172 | 0.93 [0.91, 0.95] | 1.00 [0.95, 1.05] | 0.78 [0.74, 0.81] | 0.49 [0.48, 0.49] |
| SVP HF | 23 | 0.140 -> 0.121 | 0.86 [0.84, 0.89] | 0.66 [0.59, 0.74] | 0.63 [0.58, 0.68] | 0.49 [0.48, 0.49] |
| SVP HF | 46 (HT) | 0.165 -> 0.142 | 0.87 [0.82, 0.94] | 0.69 [0.57, 0.83] | 0.61 [0.56, 0.65] | 0.54 [0.52, 0.56] |
| SVP PBE | 1 | 6.051 -> 5.962 | 0.98 [0.94, 1.01] | 0.97 [0.91, 1.03] | 1.04 [0.90, 1.20] | 0.45 [0.43, 0.47] |
| SVP PBE | 8 | 0.999 -> 0.968 | 1.00 [0.98, 1.02] | 0.94 [0.82, 1.07] | 0.85 [0.79, 0.92] | 0.46 [0.44, 0.47] |
| SVP PBE | 23 | 0.474 -> 0.437 | 0.93 [0.90, 0.96] | 0.54 [0.49, 0.59] | 0.64 [0.57, 0.72] | 0.44 [0.41, 0.48] |
| SVP PBE | 46 (HT) | 0.500 -> 0.454 | 0.92 [0.89, 0.95] | 0.59 [0.57, 0.60] | 0.55 [0.47, 0.65] | 0.49 [0.43, 0.56] |
| TZVP HF | 1 | 2.683 -> 2.737 | 1.04 [0.95, 1.13] | 1.01 [0.92, 1.11] | 1.03 [0.93, 1.14] | 0.47 [0.41, 0.54] |
| TZVP HF | 8 | 0.657 -> 0.584 | 0.92 [0.87, 0.96] | 0.90 [0.86, 0.93] | 0.74 [0.70, 0.78] | 0.44 [0.42, 0.47] |
| TZVP HF | 23 | 0.507 -> 0.399 | 0.79 [0.76, 0.83] | 0.47 [0.46, 0.48] | 0.54 [0.42, 0.68] | 0.45 [0.41, 0.49] |
| TZVP HF | 46 (HT) | 0.623 -> 0.503 | 0.83 [0.78, 0.88] | 0.52 [0.44, 0.61] | 0.50 [0.45, 0.57] | 0.54 [0.40, 0.72] |
| TZVP PBE | 1 | 15.33 -> 15.48 | 1.02 [0.97, 1.07] | 1.00 [0.92, 1.08] | 1.01 [0.95, 1.08] | 0.43 [0.40, 0.47] |
| TZVP PBE | 8 | 2.632 -> 2.588 | 0.98 [0.97, 1.00] | 0.83 [0.80, 0.86] | 0.75 [0.70, 0.80] | 0.39 [0.33, 0.47] |
| TZVP PBE | 23 | 1.298 -> 1.173 | 0.90 [0.89, 0.92] | 0.42 [0.39, 0.45] | 0.57 [0.51, 0.63] | 0.42 [0.38, 0.45] |
| TZVP PBE | 46 (HT) | 1.433 -> 1.286 | 0.90 [0.88, 0.93] | 0.44 [0.42, 0.47] | 0.52 [0.45, 0.60] | 0.47 [0.45, 0.48] |

RI-K dgemm (reads B too) 0.78 [0.72, 0.83] TZVP HF 23 threads. Controls (code unchanged): Fock diagonalisation 0.91-1.05,
guess, commutator, XC blocks 0.98-1.02. `ab.sh _integration p3-fixed-costs scf` (23 threads, n = 5, node AKL006,
shared, `$D/bench/20261219-074623-p3-ab23`): alanine-tzvp-hf-ri 0.867 [0.829, 0.906], alanine-hf-ri 0.904 [0.852, 0.960],
alanine-tzvp-pbe-ri 0.924 [0.913, 0.935], alanine-pbe-ri 0.956 [0.936, 0.976]; RESULT: 4 faster / 0 slower / 0 no difference.

The first-touch gain depends on where the job's cpus lie: on cpus of one socket (or 1 thread) there is nothing to gain,
and the 1-thread rows are unchanged; the gain grows with the share of threads on the other socket (on an allocation
with the master on one socket and 22 threads on the other, TZVP HF 23 threads RI-J 0.39 [0.38, 0.40]). The DIIS gain
is the same at every thread count (serial code), 0.01-0.03 s per run here, more with nbf^2 and the subspace size.

### Not changed

- Fock diagonalisation: threaded `dsyevd` (`DUSK_SERIAL_DENSE=0`) was no faster (TZVP 23 threads, eigensolver 0.083 s
  against 0.073 serial, n = 2), and running the three gemms of `solve_fock` on one thread below 400 functions changed
  nothing within noise; the serial default stays. It is now the largest section that does not scale (18 % of TZVP HF
  at 23 threads); left: a solver that uses the previous orbitals, or fewer eigenvectors (the orbital gradient wants all).
- The B tensor fill itself (BITE `b_tensor_pairs`) and the metric (`make_fitter`, 6-12 ms): BITE code, read-only here.
- RI-J is still two passes over B per build (memory bandwidth); for hybrids the first pass could come from the RI-K
  intermediate Z (gamma = sum W Z), not done.
- The guess (0.03 s TZVP, flat beyond 8 threads: one thread per element kind) and the grid build (0.04 s at 23 threads).

## NoSpherA2 XCW: where the time goes, TRAH preconditioner steps (2026-12-19, backlog U3, branch `claude/u3-xcw-profile`)

NoSpherA2 dusk-bite 9202b10 built by `gate.sh` against claude/integration c719572 (+ the timer sections of this branch),
5 XCW tests run in-process from `NoSpherA2_Tests` as ctest does (P1 fixture, sto-3g, stored integrals read from the shared
file), 8 threads (`OMP_NUM_THREADS`; NoSpherA2 passes threads 0 = OpenMP default and `memory_mb` = half the job's memory),
one shared Slurm node (AKL002G, 16 cpus). gperftools 500 Hz (CPU samples; the release build has no frame pointers, so
MKL and libc samples cannot be traced to their caller) and DUSK's verbosity-2 timer table (`-tune NOSPHERA2_DUSK_VERBOSE=2`).
Scripts and raw data: `$D/logs/u3/` (mkjob.sh, sweep.sh, xcwprof.py).

Walls (n = 3 unprofiled, mean): P1_test_XCW 5.0 s, P1_test_XCW_incremental 10.1 s, P1_F2_test_XCW 10.4 s,
MethodSwitchesReachTheSameSteps 7.1 s, HessianVectorProductMatchesFiniteDifference 21.7 s (the 61-97 s of the scout's
gate log were ctest -j6 runs, 4 threads each, on a shared node; the gate run of 08:28 had 11-34 s).

Split of P1_test_XCW (one run, 4.9 s wall; timer table, wall seconds):

| section | calls | s | share | owner |
|---|---:|---:|---:|---|
| `perturbation_response` (XCW response: grid density, structure factors, adjoint) | 362 | 3.10 | 64 % | NoSpherA2, asked by DUSK |
|  of which from `trah_precondition` (conjugate-gradient refinement, 10 steps max) | ~306 | 2.63 incl. | 54 % | DUSK's choice |
| `perturbation_eval` (criterion and its Fock term, once per Fock build) | 44 | 0.34 | 7 % | NoSpherA2 |
| `stored_eri_setup` + `jk_setup` (read the integral file) | 1 | 0.34 | 7 % | DUSK/BITE |
| `jk_build` (44 Fock + 36 response builds, stored integrals) | 80 | 0.26 | 5 % | DUSK/BITE |
| TRAH algebra (`second_order` + `trah_precondition` exclusive) | | 0.25 | 5 % | DUSK |
| diagonalisation, commutator, DIIS, SOSCF, guess | | 0.04 | 1 % | DUSK |
| outside `SCF::run` (setup, grid, report) | | ~0.5 | 10 % | NoSpherA2 |

P1_test_XCW_incremental and P1_F2_test_XCW show the same DUSK part (4.3-4.4 s, 362 / 378 responses) and another ~5 s
outside `SCF::run` (NoSpherA2). CPU samples of P1_test_XCW: MKL 35 % (mostly sgemm/strmm of NoSpherA2's fp32 grid,
small dgemm), NoSpherA2 functions 27 % (`xcw_fb::sum`, `structure_factors::grid_rho`, `grid_apply_V`, `xcw_fb::adjoint`),
libc and `std::vector` fill 16 %, BITE 11 % (integral file, screening), DUSK's own code 1.6 %. CPU / wall = 2.6 of 8
threads. The Hessian and MethodSwitches tests look the same, with more BITE (each of their SCFs reads the integrals).

**The DUSK-side cost with a local cause** is the preconditioner: `Trah::precondition` refined the diagonal by up to 10
conjugate-gradient steps, each one `Perturbation::response` (its premise: cheaper than a J/K build). Here a response is
~8.5 ms against ~3 ms for a stored-integral J/K build. Sweep of the number of steps (env override in a scratch build,
n = 2): 10 -> 80 J/K builds, 362 responses; 4 -> 80, 244; 2 -> 79, 180; 0 -> 130, 255 (diagonal only needs 60 % more
Davidson products). Now `Options::trah_refine_steps` (default 10: every result unchanged, bit-identical). With 2
(n = 5, ratio new/old, 95 % interval, same node, alternating): P1_test_XCW 0.61 [0.57, 0.66], P1_test_XCW_incremental
0.66 [0.63, 0.71], P1_F2_test_XCW 0.64 [0.56, 0.72], MethodSwitches 0.88 [0.85, 0.92], HessianVectorProduct 0.79
[0.76, 0.82]; all five pass. The energies move within the SCF threshold (F2 scan, lambda 0.01-0.05: |dE| <= 1.5e-6 Eh,
target <= 1.3e-7 Eh; lambda 0 identical); so does 0 against 10.

*Why 1.5e-6 Eh, and why it is the path, not the minimum* (review of the branch, `$D/logs/u3r/`, exp.sh e1). The scan
converges with NoSpherA2's `normal` preset (energy 1e-6, gradient 7e-5, density rms 1e-6). The SCF minimises the
target E + lambda chi^2, so at a density error dP the target moves in second order but each of its parts (the printed
total energy, the criterion) in first order: the 1.5e-6 is the total energy of two densities that both meet the
thresholds, the target moved <= 1.3e-7. The same scan with thresholds 1e-9..1e-11 (energy 1e-11, gradient 1e-9, density
rms 1e-10) and the double-precision grid (`i_double`): 10 steps, 2 steps and the 0.1 / 0.3 stops below give the same
energies to <= 1e-10 Eh at every lambda (-1961.8858080255 .. -1961.6853359093; J/K builds 133 / 144 / 136 / 141). With
the fp32 grid such thresholds are not reachable (the target scatters by ~3e-8 Eh, 100 iterations, the scan retries
smaller steps); there the energies after 100 iterations agree to 2.5e-9 Eh, and lie 2.2e-7 (10 steps) and 9.6e-7
(2 steps) Eh from the `normal` results: the old default is no closer to the minimum than 2 steps.

*An adaptive default instead* (tried, reverted, commit 66d439e). A relative stop of the refinement at 0.1 instead of
0.01 wherever its products include a term's response (plain HF/DFT bit-identical by construction): of the 631 SCF runs
of DUSK's convergence, perturbation, pcm, solver and hard suites incl. slow-*, every converged one within 1e-10 Eh of
the old energy (one run that is meant not to converge, the 1e-3 jitter, differs by 5e-7), but XCW gained only half: P1_test_XCW 0.79 [0.74, 0.85], P1_test_XCW_incremental 0.82 [0.70, 0.96],
P1_F2_test_XCW 0.81 [0.71, 0.93], Hessian 0.96 [0.85, 1.08], MethodSwitches 0.95 [0.87, 1.05] (n = 4-5, AKL051), and
where a response is cheap the looser stop costs J/K builds (test_interface's warm-start scan 53 -> 57, a stop of 0.3:
64). The number of steps that pays depends on the cost of a response next to a J/K build, which only the caller
knows: the default stays 10 / 0.01 and NoSpherA2 sets 2. Whether to set 2 is NoSpherA2's choice (one line in
`scf_options`, proposal `$D/logs/u3/nosphera2_patch_proposal.md`). Not changed: the XCW response itself (NoSpherA2 code;
the proposal lists its hot functions and the serial share). DUSK's own SCF benchmarks (no perturbation, 11 alanine cases, ab.sh n = 5,
shared node): RESULT 0 faster / 0 slower / 11 no difference, energies identical (0.0e+00).

## Closed-shell (T) kernel: W without strided add-backs (2026-12-19, backlog S9, branch `claude/s9-cc-triples`)

`triples_w` (src/post/cc_rhf.cpp) wrote each of its twelve dgemm products per (i, j, k) into scratch and added it to W
in six loops, four of them with a strided inner loop, and the energy loop read W at five strided positions per element over v^3
arrays larger than L2. Now dgemm writes every product (transposed operands where needed; the m-sum product reads
t2[m][z] through the leading dimension) into one of four orders of (a, b, c), the minimum (the products form two
triangles of orders; each needs two), accumulating with beta = 1; three tiled 3-D adds bring them into W; the energy
loops run in 16^3 tiles. One v^3 scratch per thread instead of two. Profile after (benzene def2-SVP, 4 threads): the
three tiled adds and the energy loop are each ~15 % of (T), the rest is dgemm.

| case (CCSD(T), 8 threads, n = 3, alternating) | cfg | (T) old s | (T) new/old [95 %] | wall new/old [95 %] |
| --- | --- | --- | --- | --- |
| benzene def2-SVP (114 bf) | A | 15.42 | 0.753 [0.738, 0.769] | 0.873 [0.845, 0.902] |
| acetaldehyde def2-TZVP | A | 4.99 | 0.751 [0.728, 0.775] | 0.916 [0.912, 0.920] |
| benzene def2-SVP | B | 16.37 | 0.677 [0.655, 0.699] | 0.832 [0.818, 0.846] |
| acetaldehyde def2-TZVP | B | 5.04 | 0.685 [0.674, 0.696] | 0.895 [0.888, 0.901] |

A on AKL003G, B on AKL013 (shared nodes, `$D/bench/s9/r1-{A,B}`); e_ccsd and e_t identical to all 14 printed digits.
`ab.sh` (n = 5, 8 threads, post cases `ccsd-t`: water, CH3 UHF, acetaldehyde def2-SVP, integration 0c92701 vs
47a8106): A acetaldehyde 0.950 [0.920, 0.981], RESULT 1 faster / 0 slower / 2 no difference; B (same binaries as
verify's B build, `dusk_run.py ab`) acetaldehyde 0.969 [0.956, 0.982], RESULT 1 faster / 0 slower / 2 no difference;
energies identical. Water is too small to see it, UHF (T) is separate code (cc.cpp) and unchanged.
Tried and dropped (within noise or mixed between A and B, +-3 %): visiting the tiles in orbits of block permutations,
adding two orders in one pass. Left: the CCSD part (tn::permute, small dgemms) is now ~55 % of benzene's wall.

## OpenBLAS threads next to OpenMP: config B (2026-12-19, backlog P7, branch `claude/p7-blas-threads`)

Question: why config B (GCC 11.5, libgomp, pthreads OpenBLAS 0.3.34 from `BITE/env/openblas`) ran the fast suite 3x
(normal nodes) to 8x (GPU nodes AKL002G/003G) slower than config A (clang, MKL, Intel OpenMP), while
`OPENBLAS_NUM_THREADS=1` made it 2.3x faster.

**Cause.** Two effects. (1) The pthreads build keeps its own pool of threads next to libgomp's. A *threaded* BLAS
call from serial code between two OpenMP regions waits for cpus held by the idle libgomp threads, which spin after a
region (GOMP_SPINCOUNT, about a millisecond), and OpenBLAS's threads spin (with `sched_yield`) after a call; MKL with
Intel OpenMP uses one pool, so config A never saw this. This is the large one (S2 below). (2) OpenBLAS 0.3.34's pthreads
build also threads calls made inside an OpenMP region (dgemm, dsyrk, dsymm, dtrsm, ddot, daxpy at n = 600 from a
2-thread region; "Detect OpenMP Loop and this application may hang" on stderr); the pool serialises them.
Microbenchmark (`$D/build/p7micro/micro.c`, 16 cpus, OMP_NUM_THREADS=16; S1 = 100 x a region of 64 96^3 dgemms
(below OpenBLAS's threading size, so sequential either way), S2 = 300 x [small parallel loop + 300^3 dgemm], S4 = 3 x 2000^3 dgemm):

| node, variant | S1 inside | S2 between | S4 big |
|---|---|---|---|
| AKL006, OpenBLAS pool (before) | 0.38 s | 21.7 s | 0.20 s |
| AKL006, jobs on OpenMP threads (after; callback without the mutex) | 0.21 s | 0.12 s | 0.18 s |
| AKL006, OPENBLAS_NUM_THREADS=1 | 0.36 s | 0.48 s | 0.87 s |
| AKL002G, OpenBLAS pool | 0.23 s | 24.7 s | - |
| AKL002G, OMP_WAIT_POLICY=passive | 0.14 s | 0.15 s | - |
| AKL005, count 1 around S1 only | 0.17 s | 19.3 s | - |

**Change.** `src/core/blas.hpp`: with a pthreads OpenBLAS 0.3.27+ (`openblas_get_parallel() == 1`)
`blas::openblas_on_openmp()` installs `openblas_set_threads_callback_function` once (DUSK's programs and tests at
start-up, see below); the callback runs OpenBLAS's jobs on an OpenMP team of the
same size, so BLAS and DUSK share libgomp's threads as MKL shares Intel OpenMP's. The jobs of one call wait on each
other, so from inside a parallel region or when the team would be smaller (OMP_DYNAMIC, OMP_THREAD_LIMIT) they run on
std::threads; one call at a time (a mutex), because concurrent calls share OpenBLAS's per-job buffers: in the callback path job i
of every call runs `exec_threads(i, ...)`, which packs into the process-global `blas_thread_buffer[i]` and sets
`thread_status[i]` (driver/others/blas_server.c, 0.3.34); OpenBLAS's own pool instead hands each call idle threads
under its server lock. Without the mutex, and before the region guards below, alanine PBE RI on 2 threads ended
unconverged at -293 Eh (concurrent calls from inside DUSK's XC region); with the guards DUSK itself never calls it
concurrently, the mutex covers a host's calls. `blas::ThreadScope` is the one RAII thread-count guard (MKL per
thread, OpenBLAS global and only from serial code, no-op for Accelerate and any other cblas); one `ThreadScope(1)`
stands in front of each of the 14 OpenMP regions of DUSK that call BLAS (XC, CC, gradient, SAD, COSX, RI-K), so inside
them every OpenBLAS call is sequential and none reaches the callback (alanine PBE RI, acetaldehyde CCSD(T): 0 calls from
inside a region, counted with an LD_PRELOAD shim). `DUSK_OPENBLAS_POOL=1` keeps OpenBLAS's own pool. CMake checks
`openblas_get_num_threads` and `openblas_set_threads_callback_function` (NoSpherA2 adds DUSK with its own BLAS: without
them both are no-ops; an OpenBLAS older than 0.3.27 now also links, `openblas_set_num_threads_local` is no longer used).
**Correction (2026-12-19, branch `claude/x2-cfgb-rihf`).** The RI-K half transform (`half_transform` in
src/integrals/ri_jk.cpp, the dgemm part of every RI-K build) had no `ThreadScope(1)`, so its dgemms reached the callback
from inside the region (1547 calls in an alanine RI-HF): serialised by the mutex, each on freshly started std::threads,
which inherit the caller's affinity (with `OMP_PROC_BIND=close` all on one core). Config B RI-HF was therefore slower
than before P7 (bisect over the first-parent merges, sucrose def2-SVP RI-HF, 8 threads, n = 3, AKL005: P2 1.02x,
P2b 0.98x, P7 1.58x of START; `DUSK_OPENBLAS_POOL=1` on 5412458 0.98x). With the guard (n = 5, AKL006, 8 threads,
unpinned): sucrose 21.5 s START, 39.1 s before, 16.6 s after (0.77x [0.70, 0.86] of START); alanine 0.42 / 0.84 /
0.30 s; alanine PBE RI 2.39 / 1.12 / 1.12 s; pinned (`OMP_PLACES=cores OMP_PROC_BIND=close`) now equal to unpinned
(sucrose 1.02x [0.91, 1.14]) instead of 176x slower. `blas::detail::nested_calls` counts such calls; the test "jk: RI-J/K
make no threaded OpenBLAS call from inside their OpenMP regions (config B)" keeps it at 0 for the RI-J/K paths.
Raw data `$D/bench/x2/out_{bis,ev}`.
**Who installs it (review, 2026-12-19).** The callback is process-wide and cannot be undone (OpenBLAS has no getter, a
host's earlier callback cannot be restored), and once set it routes *every* threaded OpenBLAS call of the process: a
host program's too, serialised by the mutex, on std::threads from inside the host's regions. So the library does not
install it by itself: `src/core/program_init.cpp` (CMake OBJECT library `dusk_program_init`, excluded from libdusk) calls
`blas::openblas_on_openmp()` from a static initialiser and is linked into DUSK's programs (dusk_cli, run_scf, the bench
programs, examples) and test executables only. A host program (NoSpherA2, the C interface, python ctypes) opts in by
calling `dusk::blas::openblas_on_openmp()` or with `DUSK_OPENBLAS_OPENMP=1` in the environment; `DUSK_OPENBLAS_POOL=1`
vetoes it everywhere. Without it a host gets the region guards only, i.e. the slow OpenBLAS pool between regions
(numbers below). OpenBLAS's OpenMP build (`openblas_get_parallel() == 2`) and MKL are untouched.

**Results.** GPU nodes: the `jk` fast test (B build of this branch, 16 cpus spread over the 4 sockets of AKL003G, one
job, run after run): callback 249 s, `DUSK_OPENBLAS_POOL=1` 224 s, `OPENBLAS_NUM_THREADS=1` 215 s,
`OMP_WAIT_POLICY=passive` 9.7 s (config A on any node and B on a normal node: 7-9 s). So on the GPU nodes the
10-57x is libgomp's active waiting, not OpenBLAS: neither this change nor single-threaded BLAS helps there, a passive
wait policy does. It is read by libgomp at start-up only, so DUSK cannot set it; for config B jobs on those nodes set
`OMP_WAIT_POLICY=passive` (or `GOMP_SPINCOUNT`) in the environment. Not found in the time box: what on those nodes
keeps spinning threads from yielding (4 sockets, the job's cpus scattered over them, other jobs on the rest).
Fast suite of config B on AKL002G with this branch: 3010 s, pass 34/34 (before: AKL003G 1977 s and 2127 s, 2026-12-18
runs of other branches with fewer tests, e.g. no `pcm`, 296 s here; normal nodes 700-775 s): unchanged on GPU nodes, as
the `jk` numbers say. Config A on AKL002G: 4 min.

Normal node, the BLAS part:

Same binary, config B, 16 threads on 16 cpus (shared node AKL020), old = `DUSK_OPENBLAS_POOL=1` (OpenBLAS's own pool,
with the region guards), new = callback; `dusk_run.py ab` n = 5, order alternating, `ab.sh --summary`:

| case | old | new | new/old, 95 % interval | energies |
|---|---|---|---|---|
| scf alanine-pbe-ri (def2-SVP, RI-JK) | 3.01 s | 0.93 s | 0.310 [0.306..0.314] | identical |
| post acetaldehyde-ccsd-t (def2-SVP) | 37.8 s | 1.91 s | 0.052 [0.051..0.054] | identical |

Config A unchanged: `ab.sh` _integration (41ebac4) vs this branch, scf alanine-pbe-ri, n = 5, AKL039 (shared): 1.002
[0.981..1.023], RESULT 0 faster / 0 slower / 1 no difference.

Review (2026-12-19, branch after the opt-in change c681f13, merged with integration 3f09cb5): what each part buys.
One Slurm job, shared node AKL005 (16 cpus, load 27-41), 16 threads, `dusk_run.py ab` n = 5 per pair, new = callback
in every pair; median seconds:

| variant | alanine-pbe-ri | acetaldehyde-ccsd-t |
|---|---|---|
| before: ba09aeb binary, `DUSK_OPENBLAS_POOL=1` (no region guards, OpenBLAS pool) | 9.52 | 44.2 |
| region guards only (`DUSK_OPENBLAS_POOL=1`) | 3.16 | 37.4 |
| region guards + `OMP_WAIT_POLICY=passive` | 2.45 | 2.60 |
| guards + callback (DUSK's programs now) | 1.11-1.15 | 2.37 |

new/old: before 0.118 [0.115..0.121] and 0.054 [0.049..0.059]; guards only 0.359 [0.348..0.370] and 0.063
[0.060..0.065]; passive 0.468 [0.452..0.484] and 0.913 [0.889..0.937]. The guards alone give 76 % (SCF) and 16 % (CCSD(T))
of the gain, so the callback stays (for DUSK's programs; hosts opt in). Same binary 20 x at 16 threads with the callback:
alanine PBE RI -323.08287820803696 and CCSD(T) e_ccsd/e_t bit-identical in all 20 runs, 5 x at 2 threads identical too.

Not done: an older OpenBLAS (< 0.3.27, no callback) still has the contention; there `OMP_WAIT_POLICY=passive` or
`OPENBLAS_NUM_THREADS=1` in the environment are the workarounds.

## Small-molecule fixed costs and thread scaling (2026-12-05, issue #30, BITE f3438fc)

Question: where do small molecules spend the time that occ does not, and why does nothing gain beyond 8 threads?
`dusk_bench` (RI-JK, def2-universal-jkfit, grid 3, default convergence), Windows i9 machine, A = the main build
(`D:/Claude_SCF/build/win-clang-release`, 4e296a2), B = this branch; A and B alternated run by run, the arm order
flipped every round, n = 5 pairs per case, B/A = geometric mean of the paired ratios with a 95 % t-interval. The
machine was loaded by other agents' builds and tests the whole time (others' CPU share 97 % in a parallel log), so
runs at 8 and 16 threads competed for cores; see "Limits" below. Files, scripts and the raw CSVs (columns: round, case,
arm, then `dusk_bench --header`, in `header.txt`): `bench/results/2026-12-05_small_fixed_costs/`.

### What was slow

Per-section times of main at 16 threads, alanine def2-SVP HF (0.36 s in all): the SAD guess 0.09 s was the largest
part, then RI-K 0.09 s, the B tensor 0.04 s, RI-J 0.03 s, the Fock diagonalisation 0.02 s. The guess ran every atomic
SCF (tens of damped iterations each) integral-direct, one kind after the other, each with all threads on a 5 to 30
function problem. With DFT the `xc` section itself (allocating and freeing the block buffers of every XC call) took
0.11 to 0.26 s per run at every thread count (alanine, 14 to 17 iterations).

### Changes (B)

1. SAD guess (`src/guess/sad.cpp`): the atomic SCFs of the different kinds run in parallel, one thread each, with
   stored atomic integrals (over its share, integral-direct, never a file). In the measured B binary each worker got
   `memory_mb`/workers; after review the atoms together get 1/16 of `memory_mb` on top of the molecule's J/K builder
   (`dusk_bench` sets 100000 MB, so 6250 MB shared: every atom of these runs still stores its integrals, same timing).
2. XC (`src/dft/xc.cpp`): the block-triangle buffers of `over_blocks` are kept in the XC object across calls.
3. RI-K (`src/integrals/ri_jk.cpp`): Z and the per-thread K triangles are zeroed by the threads that fill them instead
   of serial fills before the parallel parts (same sums, same order).

### Results

Time per run (wall_total, whole process, s) and the exclusive time of the guess section. Medians of A and B; the
ratio is the paired one, so it can disagree with the ratio of the medians when one pair had a load spike.

| case | n | wall_total A / B (s) | B/A [95 %] | guess A / B (s) | B/A [95 %] | max abs dE (Eh) |
|---|---|---|---|---|---|---|
| alanine def2-svp hf 1 | 5 | 1.398 / 1.376 | 0.99 [0.95, 1.03] | 0.065 / 0.016 | 0.25 [0.22, 0.30] | 1.4e-12 |
| alanine def2-svp pbe 1 | 5 | 13.605 / 10.351 | 0.92 [0.72, 1.19] | 0.066 / 0.015 | 0.24 [0.20, 0.29] | 2.5e-12 |
| alanine def2-svp b3lyp 1 | 5 | 12.382 / 10.944 | 0.96 [0.83, 1.11] | 0.071 / 0.017 | 0.28 [0.17, 0.45] | 0.0e+00 |
| alanine def2-tzvp hf 1 | 5 | 3.300 / 3.950 | 0.96 [0.80, 1.16] | 0.501 / 0.122 | 0.22 [0.19, 0.27] | 1.5e-12 |
| alanine def2-tzvp pbe 1 | 5 | 31.113 / 29.628 | 0.94 [0.91, 0.97] | 0.496 / 0.119 | 0.25 [0.23, 0.28] | 1.1e-12 |
| alanine def2-tzvp b3lyp 1 | 5 | 36.206 / 38.936 | 0.99 [0.83, 1.19] | 0.534 / 0.110 | 0.20 [0.17, 0.24] | 2.7e-12 |
| alanine def2-svp hf 4 | 5 | 0.499 / 0.547 | 0.73 [0.50, 1.06] | 0.081 / 0.008 | 0.07 [0.03, 0.16] | 0.0e+00 |
| alanine def2-svp pbe 4 | 5 | 3.075 / 2.106 | 0.78 [0.70, 0.88] | 0.097 / 0.007 | 0.08 [0.05, 0.11] | 4.0e-13 |
| alanine def2-svp b3lyp 4 | 5 | 3.185 / 2.401 | 0.76 [0.60, 0.95] | 0.085 / 0.006 | 0.08 [0.05, 0.14] | 5.7e-14 |
| alanine def2-tzvp hf 4 | 5 | 1.754 / 1.488 | 0.92 [0.81, 1.04] | 0.255 / 0.046 | 0.18 [0.11, 0.28] | 1.3e-12 |
| alanine def2-tzvp pbe 4 | 5 | 8.622 / 8.057 | 0.88 [0.76, 1.03] | 0.254 / 0.045 | 0.16 [0.11, 0.23] | 1.2e-12 |
| alanine def2-tzvp b3lyp 4 | 5 | 8.773 / 8.020 | 0.94 [0.66, 1.33] | 0.214 / 0.047 | 0.22 [0.19, 0.24] | 6.5e-12 |
| alanine def2-svp hf 8 | 5 | 0.499 / 0.352 | 0.70 [0.47, 1.06] | 0.089 / 0.008 | 0.07 [0.04, 0.14] | 8.5e-13 |
| alanine def2-svp pbe 8 | 5 | 1.826 / 1.545 | 0.85 [0.78, 0.93] | 0.104 / 0.007 | 0.07 [0.06, 0.09] | 1.6e-12 |
| alanine def2-svp b3lyp 8 | 5 | 2.026 / 1.753 | 0.85 [0.77, 0.95] | 0.129 / 0.007 | 0.06 [0.03, 0.12] | 1.2e-12 |
| alanine def2-tzvp hf 8 | 5 | 1.365 / 1.075 | 0.83 [0.76, 0.90] | 0.191 / 0.044 | 0.24 [0.18, 0.33] | 5.7e-14 |
| alanine def2-tzvp pbe 8 | 5 | 5.400 / 4.631 | 0.89 [0.83, 0.96] | 0.190 / 0.050 | 0.31 [0.22, 0.43] | 3.0e-12 |
| alanine def2-tzvp b3lyp 8 | 5 | 5.831 / 5.168 | 0.86 [0.78, 0.95] | 0.173 / 0.048 | 0.30 [0.23, 0.39] | 3.6e-12 |
| alanine def2-svp hf 16 | 5 | 0.611 / 0.370 | 0.93 [0.38, 2.25] | 0.105 / 0.007 | 0.07 [0.04, 0.11] | 1.6e-12 |
| alanine def2-svp pbe 16 | 5 | 1.602 / 1.148 | 0.78 [0.61, 1.01] | 0.095 / 0.007 | 0.06 [0.02, 0.15] | 5.7e-14 |
| alanine def2-svp b3lyp 16 | 5 | 1.717 / 1.341 | 0.86 [0.63, 1.19] | 0.106 / 0.007 | 0.06 [0.02, 0.17] | 1.9e-12 |
| alanine def2-tzvp hf 16 | 5 | 1.411 / 1.107 | 1.01 [0.71, 1.42] | 0.255 / 0.053 | 0.15 [0.06, 0.36] | 2.1e-12 |
| alanine def2-tzvp pbe 16 | 5 | 4.280 / 3.250 | 0.86 [0.73, 1.02] | 0.177 / 0.048 | 0.13 [0.04, 0.46] | 1.8e-12 |
| alanine def2-tzvp b3lyp 16 | 5 | 4.454 / 4.046 | 0.84 [0.74, 0.95] | 0.230 / 0.047 | 0.17 [0.09, 0.33] | 0.0e+00 |
| sucrose def2-svp hf 1 | 5 | 76.296 / 78.401 | 1.00 [0.87, 1.16] | 0.074 / 0.032 | 0.49 [0.37, 0.65] | 2.4e-11 |
| sucrose def2-svp hf 4 | 5 | 41.545 / 28.120 | 0.95 [0.58, 1.57] | 0.133 / 0.015 | 0.09 [0.01, 0.61] | 4.1e-11 |
| sucrose def2-svp hf 8 | 5 | 54.057 / 23.842 | 0.75 [0.38, 1.46] | 5.148 / 0.033 | 0.03 [0.00, 0.28] | 1.8e-11 |
| sucrose def2-svp hf 16 | 5 | 13.558 / 26.808 | 1.32 [0.80, 2.18] | 0.217 / 0.043 | 0.17 [0.04, 0.83] | 3.4e-11 |

Pooled over the 24 alanine cases (120 pairs; 80 for the DFT and RI-K sections; normal interval, `pool.py`):

| quantity | B/A [95 %] |
|---|---|
| wall_total | 0.872 [0.838, 0.908] |
| guess (exclusive) | 0.140 [0.123, 0.159] |
| xc (exclusive: the buffer allocation) | 0.055 [0.052, 0.058] |
| xc_blocks | 0.938 [0.911, 0.967] |
| ri_k_dgemm (now with the zeroing of Z) | 0.875 [0.835, 0.917] |
| ri_k_dsyrk (now with the zeroing of the K triangles) | 1.049 [0.993, 1.108] |
| ri_k (exclusive) | 0.959 [0.932, 0.987] |
| ri_j (code unchanged: control) | 1.005 [0.949, 1.063] |
| fock_diag (code unchanged: control) | 0.933 [0.884, 0.986] |

Two sections whose code is the same in A and B are the controls: ri_j shows no difference, fock_diag moved by 7 %
with an interval that excludes 1. So in this loaded sitting unchanged code shifted by up to about 7 %, and the pooled
normal intervals understate the run-to-run and load bias: wall-time differences below about 10 % are not
distinguishable from load or order effects.

Headline: the guess is no longer the largest part of a small run. Per basis: about 4x faster at 1 thread
(B/A 0.20 to 0.28); at 8 to 16 threads about 15x for def2-SVP (0.06 to 0.08) and 3 to 8x for def2-TZVP (0.13 to 0.31);
sucrose def2-SVP 2x at 1 thread, 6x at 16. Alanine runs are 13 % faster on average (0.87 [0.84, 0.91]), 11 to 17 % in
the five 8-thread cases whose intervals exclude 1; that is close to the 7 % shift of the control above, so only
the guess and xc gains (factors, not percent) are firm. Sucrose: no difference in wall time at any thread count (the guess is 0.1 % of it); its 8- and 16-thread
rows are dominated by load (see "Limits"). Energies: all within 4.1e-11 Eh of main (sucrose; alanine 6.5e-12),
the scale of the convergence threshold, since the stored atomic integrals give the same atomic densities to round-off.
B also carried a fourth change, the grid bisection as OpenMP tasks and the block copy in parallel loops: grid_build
B/A 1.000 [0.927, 1.078] pooled over the 16 DFT cases (80 pairs), so it was not taken (`git show cd1668d -- src/dft/grid.cpp`).

### Thread scaling and what was not changed

After the change, alanine HF stops gaining at 8 threads (def2-SVP 0.35 s at 8, 0.37 at 16; def2-TZVP 1.08 and 1.11 s);
DFT still gains from 8 to 16 threads in `xc_blocks` (def2-SVP PBE 1.17 -> 0.79 s), the rest does not. Medians of B at
16 threads, alanine def2-SVP HF: RI-K 0.11 s (dgemm 0.055, dsyrk 0.036, rest 0.018), B tensor 0.053, RI-J 0.043, Fock
diagonalisation 0.032, fitter 0.029, one-electron 0.018: no section above a third of the run, each a few ms per call.

- RI-J (`coulomb_rows`): two dgemv over B per call, already threaded by MKL. Sucrose def2-SVP (432 functions, 2143
  auxiliary, working set 1.65 GB, nearly all of it B): 2.4 s at 1 thread and 0.76 s at 16 for about 12 calls (main,
  medians of this run), i.e. about 0.06 s per call for twice the tensor: roughly 50 GB/s, the memory bandwidth of the
  machine. More threads cannot help; less data can (`ri_single_precision` halves B).
- Fock diagonalisation: dsyevd runs on one thread below 1000 functions (`kSerialDim`, `src/core/linalg.cpp`).
  Threaded MKL dsyevd measured again (same B binary, `DUSK_SERIAL_DENSE=0` against the default, interleaved, n = 5):
  fock_diag B/A 3.98 [1.52, 10.41] alanine def2-SVP 16 threads, 8.17 [1.99, 33.53] def2-TZVP 16 threads, 5.91
  [0.97, 35.89] def2-TZVP 8 threads, 7.36 [2.55, 21.23] sucrose 16 threads (`ab2_eig.csv`): threaded is slower, the
  serial default stays. dsyevr in place of dsyevd (a build of the earlier part of this work, not kept; `evr_earlier_run.csv`):
  fock_diag 1.19 [1.01, 1.40] alanine def2-TZVP, 1.23 [0.68, 2.20] def2-SVP, 1.09 [0.96, 1.25] sucrose, 16 threads:
  no gain.
- SAD caching across SCF objects: the guess is now 7 to 50 ms; not worth a cache.

### Limits

- The 8- and 16-thread runs shared the 32 cores with other agents' jobs. Sections whose code is the same in A and B
  moved with the load: in the sucrose 16-thread pairs, RI-J 1.31 [1.05, 1.64] and the fitter 0.6 -> 3.8 s (median), so
  those rows, and any thread-scaling statement above 8 threads from this run, are not interpretable. A quiet-node run
  (cluster, `bench/cluster_time.sbatch`) is open.
- The guess column is the exclusive time of the `guess` section; in A the atoms' J/K builds may also have been booked
  to other sections. wall_total is the number to trust.
- The B binary of the tables still had the grid change of the paragraph above; HF runs do not build a grid, and the
  grid build showed no difference, so the DFT totals stand for the final code within their intervals.
## MP2, MPn and coupled cluster: speed (2026-12-05, issue #12, BITE f3438fc)

A = main 4ccd8a4 (with the `dusk_post` of this branch, so that it can run `mpn`), B = b9f8a1f. Windows, 32 cores,
`bench/ab_post.py`: per thread count and round each case runs once with A and once with B in its own process, the order
alternating by round; `OMP_NUM_THREADS` = `MKL_NUM_THREADS` = the thread count. Speed-up = geometric mean of the paired
ratios A/B, 95 % t-interval, n = 5 pairs. Other agents built and tested on the machine the whole time (CPU at 100 %
during the 1-thread and the second 8-thread sitting), so the absolute times are of a loaded machine: 8 and 16 threads
are often not faster than 1, and the 16-thread intervals are wide. Raw lines, summary and stage timers:
`bench/results/2026-12-05_post_ab/` (`python bench/stages_post.py raw.jsonl <threads>` prints the stages). def2-SVP
unless noted; CCSD(T) "+ density" = CCSD, (T), Lambda and the unrelaxed density; no frozen core.

| case (basis functions) | threads | A s | B s | A/B [95 %] | peak MB A / B |
|---|---|---|---|---|---|
| MP2 relaxed density, benzene (114) | 1 | 7.35 | 3.11 | **2.38** [2.33, 2.44] | 2928 / 1876 |
| | 8 | 5.07 | 1.16 | **4.19** [3.93, 4.46] | 2931 / 1880 |
| | 16 | 7.78 | 1.64 | **4.70** [3.75, 5.89] | 2940 / 1887 |
| MP3 + density, water dimer (48) | 1 | 2.18 | 2.05 | 1.06 [1.04, 1.08] | 1188 / 1206 |
| | 8 | 1.05 | 0.92 | 1.16 [1.09, 1.24] | 1204 / 1222 |
| | 16 | 1.44 | 1.19 | 1.18 [1.11, 1.25] | 1385 / 1402 |
| MP4, water dimer (48) | 1 | 17.04 | 7.31 | **2.33** [2.32, 2.35] | 1338 / 1395 |
| | 8 | 15.92 | 2.91 | **6.35** [4.50, 8.97] | 1353 / 1510 |
| | 16 | 24.48 | 3.92 | **6.21** [5.54, 6.95] | 1534 / 1805 |
| CCSD(T) + density, CH3CHO (62) | 1 | 7.88 | 5.22 | **1.51** [1.50, 1.52] | 378 / 370 |
| | 8 | 5.02 | 2.31 | **2.23** [1.97, 2.53] | 399 / 381 |
| | 16 | 6.87 | 2.87 | 2.28 [0.73, 7.19]: no difference resolved | 390 / 382 |
| CCSD(T) energy, benzene (114) | 8 | 43.58 | 31.43 | **1.52** [1.17, 1.99] | 2987 / 3373 |
| UHF CCSD(T) + density, CH3 def2-TZVP (49) | 1 | 2.42 | 1.79 | **1.34** [1.32, 1.36] | 310 / 310 |
| | 8 | 2.08 | 1.41 | **1.57** [1.46, 1.68] | 314 / 314 |
| | 16 | 2.58 | 1.66 | **1.92** [1.13, 3.27] | 318 / 318 |
| UHF CCSD(T) + density, allyl (67) | 8 | 38.34 | 16.25 | **2.07** [1.69, 2.52] | 1800 / 1837 |
| | 16 | 36.71 | 15.58 | **2.89** [1.36, 6.14] | 1790 / 1828 |
| under a memory limit (`BENCH_MEMORY_MB`, post-HF only): | | | | | |
| MP2 relaxed, benzene, 100 MB: (pq\|jb) blocks on disk | 8 | 9.14 | 6.15 | **1.48** [1.45, 1.51] | 377 / 377 |
| CCSD(T) + density, CH3CHO, 10 MB: (ac\|bd), (ia\|bc) on disk | 8 | 6.90 | 4.65 | **1.48** [1.45, 1.50] | 265 / 266 |
| UHF CCSD(T) + density, CH3, 20 MB: blocks streamed | 8 | 6.41 | 6.12 | **1.05** [1.04, 1.05] | 152 / 153 |

After the review (B = 2bc2a3c: `memory_mb` caps the threads of the (T) gradient, the MP2 Lagrangian holds one
reordered amplitude copy instead of two), a second sitting with the same A, 8 threads, n = 5 pairs,
`bench/results/2026-12-05_post_ab_r2/`. "(T) density" = flag `T`: CCSD(T) with the (T) part of the density, the
path whose (T) gradient is now threaded (the "+ density" rows above use the Lambda density only):

| case (basis functions) | threads | A s | B s | A/B [95 %] | peak MB A / B |
|---|---|---|---|---|---|
| CCSD(T) (T) density, CH3CHO (62) | 8 | 388.40 | 116.66 | **3.37** [3.24, 3.51] | 5682 / 5871 |
| CCSD(T) (T) density, water dimer (48), `memory_mb` 1 | 8 | 90.85 | 58.28 | **1.54** [1.50, 1.58] | 2222 / 2295 |
| MP2 relaxed density, benzene (114) | 8 | 4.70 | 1.14 | **4.10** [3.99, 4.22] | 2932 / 1880 |
| MP2 relaxed, benzene, 100 MB | 8 | 9.05 | 6.16 | **1.47** [1.45, 1.48] | 377 / 377 |

At `memory_mb` 1 (below what `cc()` already holds) the (T) gradient now runs on one thread and holds no copy of the
derivatives; at the default 8000 MB it takes all threads. Single runs of the water dimer (8 threads, n = 1 each,
`(T)` stage timer / process peak): A 71 s / 2223 MB at 1 MB and 73 s / 2229 MB at 8000 MB; b9f8a1f 17 s / 2302 MB
and 17 s / 2309 MB (the limit changed nothing); 2bc2a3c 47 s / 2295 MB and 17 s / 2309 MB. The process peak of these
runs falls outside the (T) phase, so it does not show the per-thread copies; the remaining +73 MB against A is
there at one thread as well (the buffer pool, see below). The MP2 rows did not change against b9f8a1f (4.19 and 1.48
in the first sitting). Not measured: the canonical (T) density (`triples_semicanonical = false`), now threaded as far
as `memory_mb` allows (before the fix always one thread), and the relaxed CCSD(T) density (integral derivatives per
thread), which `bench_post` cannot run; both are covered by the tests.

Same results: in every pair the printed energies (14 digits) and the density checksum of A and B differ by at most
1.0e-12 (mostly 0); the tests below pass. Not run: allyl and benzene CCSD(T) at 1 thread (several minutes per arm),
water trimer.

Where the time went (A, 8 threads, medians of the stage timers) and what was done:
- Tensor permutations (`t_tn_permute`) were the largest single cost of coupled cluster: allyl 14.8 of 38.3 s, CH3CHO
  1.9 of 5.0 s, benzene 8.4 of 43.6 s. Most of it were fresh multi-MB buffers, which Windows hands out zeroed one 4 KB
  page fault at a time, made again in every iteration, and the element-wise transpose when the last axis moves. Now:
  a buffer pool for the tape's tensors inside `cc()` and `mpn()` (`tn::PoolScope`, `src/post/tape.hpp`), a tiled 2-D
  transpose in `tn::permute`, and the reverse pass skips derivatives of nodes that depend on the integrals only
  (`t_tn_backward` allyl 4.5 -> 0.8 s, the pool included). Permutations B: allyl 2.2 s, CH3CHO 0.3 s, benzene 2.1 s.
- The closed-shell particle-particle ladder (one dgemm with the whole (ac|bd), o^2 v^4) was the largest dgemm of the
  CCSD iterations; it now uses the parts of (ac|bd) symmetric and antisymmetric in (c, d) (`vvvv_packed` in
  `src/post/cc_rhf.cpp`): half the flops and half the memory of the stored block (in-memory route only; the disk
  route is unchanged). Benzene CCSD iterations (`s_cc_amplitudes`) 26.2 -> 14.3 s.
- MP4 triples and the CCSD(T) density in spin orbitals (`src/post/cc.cpp`): the (T) energy and gradient loops ran on
  one thread (MP4 water dimer 17 s at 1 thread, 16 s at 8). Now threaded over the occupied triples with dgemm straight
  into the sums and P(a/bc) applied once per triple; the t3 t3 density blocks in `mpn.cpp` by dgemm. Every thread
  after the first holds its own copy of the derivatives (o^2 v^2, relaxed also o v^3): in `cc()` only as many threads
  as `memory_mb` leaves room for (one when nothing is left), in `mpn()` all (it has no memory limit).
- MP2: the density, the Lagrangian and the transformation. A spent 3.6 of 5.1 s (8 threads) outside the timed
  integral steps, mostly in plain loops (density, Lagrangian; the Z-vector had no timer in A, 0.26 s in B); the loops
  are dgemm now (B: amplitudes, density, Lagrangian and Z-vector 0.34 s together, round 1). `transform_eri` contracts the
  cheaper index pair first (MP2's (pq|jb): about four times fewer flops; `t_post_transform` 1.04 -> 0.39 s); the
  process peak went from 2.9 to 1.9 GB.
- Under a memory limit the disk reads (`t_post_mo_block_disk`) and the integral passes did not change, so the gain is
  only that of the in-memory work around them (UHF CH3 at 20 MB: 1.05).

What is left (B, 8 threads):
- Benzene CCSD(T): (T) 14.7 of 31.4 s, unchanged. It is already dgemm-bound (closed-shell Rendell-Lee-Komornicki, one
  i <= j <= k triple per task, two dgemm per permutation): about 1.4e12 flops by a count by hand. Faster only with
  fewer flops or a less loaded machine.
- UHF allyl: dgemm 6.4 of 16.3 s, permutations 2.2 s, (T) 2.4 s; the spin-block chain is still ordered for
  spin-orbital tensors (see the spin-block notes in `docs/HANDOVER.md`).
- MP3: 1.06 to 1.18, dominated by dgemm (`t_tn_gemm` 0.4 of 0.9 s) on tensors this small.
- Memory-limited routes: the disk passes themselves (MP2 benzene at 100 MB: 4.7 of 6.2 s in `post_mo_block_disk`,
  one integral pass per block; UHF CH3 at 20 MB: 3.0 of 6.1 s integrals and 2.0 s streaming). Several blocks per BITE
  pass would be the next step.
- Peak memory grew in some cases: benzene CCSD(T) 2987 -> 3373 MB, MP4 water dimer 1338 -> 1395 MB (1 thread) and
  1534 -> 1805 MB (16 threads): the buffer pool keeps freed tensors until the call ends, and the threaded (T) holds
  per-thread work arrays. The pool is not counted against `memory_mb`; the per-thread copies of the (T) gradient are,
  in `cc()` (since 2bc2a3c), not in `mpn()`. The memory-limited runs above did not grow, except the (T)-density water
  dimer at 1 MB (+73 MB, also at one thread, so the pool). Not measured which of the two dominates elsewhere.
- Since c6a-tape-pool-memory (2026-12-18, AKL cluster, 8 threads, n = 5) the pool is capped at half of what `memory_mb`
  leaves after the blocks the call holds, holds nothing before that cap is known, and is freed before (T). Peak RSS
  old -> new: benzene CCSD(T) default 3448 -> 3449 MB (pool peak 1587 MB, cap 3747 MB, does not bite), at
  `memory_mb` 2092 (about the in-memory need) 3287 -> 2906 MB (pool 772 of 793 MB), time 1.022 [1.015, 1.028] there
  (the page faults the pool saved), 0.997 [0.987, 1.008] at the default; MP4 water dimer 1564 -> 1495 MB (default and
  `memory_mb` 572), time 0.996 [0.970, 1.022]; MP4 + density water dimer 5823 MB either way: its peak is the triples
  kept for the density (o^3 v^3 / 6, not counted in `memory_mb`), not the pool. The process still exceeds `memory_mb`
  (benzene at 2092: 2906 MB): the SCF's holdings and the tape's live intermediates are not counted.

## CCSD(T) density: triples kept for the occupied block (2026-12-04, issue #46 follow-up, BITE f3438fc)

The occupied-occupied block of the invariant (T) density (`triples_density`) needs, per pair j<k, the t and z of all
triples (i, j, k). Before: recomputed in a second pass, three times per triple. Now: t and z kept from the energy loop
(2 v^3 doubles per occupied triple i<j<k in spin orbitals) when they fit `memory_mb` less what the path holds (8 nso^4 bytes at the time of this timing; since then counted from
the live tensors), else the old
pass. Same numbers: e_t and the density checksum identical in every pair below, the test "cc: triples density with
the triples kept equals the recomputed one" 1.5e-21. `dusk_post ... cc <nfc> new T`, Windows, 8 threads
(`OMP_NUM_THREADS` = `MKL_NUM_THREADS` = 8), BENCH_MEMORY_MB 16000, old (9c28911) and new binaries alternated, n = 5
pairs each, ratios new/old per pair with a 95 % t-interval. The machine was fully loaded by other agents' tests the
whole time (CPU 100 %), so the intervals are wide; files in `bench/results/2026-12-04_t_density_keep/`.

| Case | s_cc_triples old -> new (median) | triples new/old | wall new/old | peak memory |
|---|---|---|---|---|
| water dimer cc-pVDZ, 2 frozen (o 16, v 76 spin orbitals; (T) is 70 % of the old run) | 150 -> 81 s | 0.57 [0.34, 0.79] | 0.68 [0.45, 0.91] | 1.6 -> 4.9 GB |
| water cc-pVDZ (o 10, v 38) | 4.5 -> 2.0 s | 0.50 [0.42, 0.58] | 0.78 [0.69, 0.87] | 154 -> 208 MB |

The expected ratio from the work count is about 4/7 (the energy loop with its gradient products costs about four
C/V constructions per triple, the old pass three more). Amplitudes: no difference (1.00 [0.78, 1.22], 1.19 [0.77,
1.61]). The kept triples cost memory: 2 o^3 v^3 / 6 doubles (3.9 GB = 3.66 GiB for the dimer); when they do not fit, nothing is
faster than before.

## Memory limits (2026-12-03, branch `claude/memory-limits-9fa714`, BITE f3438fc)

AKL007 head node (2 x Xeon 8160; others' load about 5, so a head-node run, not a quiet node; Lukas: "just do the work on
the main node" for the night), 23 threads pinned to one socket, one process per run, n = 5 rounds, A and B interleaved
(order alternating). Ratios are paired by round, mean with the half-width of the 95 % t-interval. Scratch files on
`/home.old/lukas/dusk-scratch` (local XFS; not the NFS home). Script, raw lines and table: `bench/results/
2026-12-03_memory_limits/` (`memlimit2.sbatch`, `memlimit_scf.sbatch`, `memlimit_stored.sbatch`, `summary.py`,
`runs-head*.txt`). Peak memory is the process peak, the SCF included (it runs at the default memory_mb in the post-HF
cases), so it hides the post-HF savings.

Default memory_mb, main f51d3a4 (A) against the branch at d109f27 (B), def2-SVP:

| case | A s | B s | B / A | energies |
|---|---|---|---|---|
| MP2 relaxed, alanine (frozen core 6) | 19.74 +- 0.90 | 11.06 +- 0.29 | **0.561 +- 0.029** | equal (all printed digits) |
| CCSD(T) + density, butane (fc 4) | 14.96 +- 0.26 | 14.91 +- 0.15 | 0.996 +- 0.019: no difference | equal |
| UHF CCSD(T), propane triplet (fc 3) | 15.04 +- 0.19 | 15.06 +- 0.28 | 1.001 +- 0.008: no difference | equal |
| HF integral-direct, sucrose | 37.74 +- 0.56 | 37.06 +- 0.68 | 0.982 +- 0.030: no difference | equal |

MP2 is faster because its CPHF now uses AO J/K builds instead of contracting the stored MO integrals.

Under a memory limit (branch only; reference = everything in memory):

| case (memory_mb) | route | time / reference | peak MB | energy |
|---|---|---|---|---|
| MP2 relaxed alanine (150, post-HF only) | (pq\|jb) blocks on disk | 0.992 +- 0.052: no difference | 501 vs 3560 | identical; density checksum 1.0e-12 of 54.4 |
| CCSD(T) + density butane (800) | per-block integrals, (ac\|bd) on disk | 1.762 +- 0.007; after cycle 6: 1.591 +- 0.055 | 2120 vs 2419 | equal |
| CCSD(T) + density butane (450) | (ia\|bc) on disk too | 2.792 +- 0.021; after cycle 6: 2.134 +- 0.075; fused reads: 1.437 +- 0.062 | 1672 vs 2419 | equal |
| HF RI-JK sucrose (1000) | Never: B recomputed, K exact (> 2 passes) | 7.36 +- 0.10 | 859 vs 2133 | RI-J + exact K, 1.5e-3 Eh off RI |
| | Always: B on disk | 3.78 +- 0.05 | 1015 | RI-K (1.1e-12) |
| | Auto (after the fix below) | 3.79 +- 0.05 | 1017 | RI-K (1.1e-12) |
| HF stored sucrose (1000; 14.5 GB tensor) | Never: integral-direct | 3.46 +- 0.06 | 834 vs 14923 | equal (4e-12) |
| | Always: streamed from disk | 2.74 +- 0.11 | 1058 | identical |
| | Auto (after the fix below; runs-head6) | 3.22 +- 0.19 (Always 2.69 +- 0.07, Never 3.41 +- 0.03 in that run) | 1092 | identical |

The first run of these arms (d109f27) showed the Auto rule as the worst arm in both SCF cases: RI 7.57 +- 0.04 (it
dropped the disk and the exact K took over, so the timing also changed the method and the energy by 1.5e-3 Eh), stored
5.12 +- 0.20 (it decided on the first build, a guess density, where the direct build took 0.54 s against 3.6 s later).
Cycle 6 (runs-head7): (ac|bd) is reordered once into a file of [a][b][c][d] rows, so every application is one dgemm per
batch (the per-row reordering was most of `t_cc_vvvv`: 9.1 s -> 7.1 s, the rest is reading 500 MB from the page cache
about 60 times); (T) over ovvv on disk takes occupied blocks of at least (24 threads)^(1/3) (with one or two orbitals per
block most threads were idle: 6.3 s -> 2.1 s, in memory 1.8 s).
Benchmark 6 (runs-head8, `memlimit_fuse.sbatch`): (ia|bc) on disk read once per residual and once per Lambda backward
pass (`Tape::ein_streamed`) instead of six times: butane CCSD(T) + density at memory_mb 450, 55dbde0 against 6d76cf3 in
the same sitting **0.848 +- 0.003**; against everything in memory 1.437 +- 0.062 (was 1.694 +- 0.074 in that run;
2.13 in runs-head7, a busier node). Energies equal.
Benchmark 7 (runs-head9, `memlimit_uhf.sbatch`; the node got busier during the run, so wide intervals, ratios paired):
- DIIS history on disk (91935df) against 55dbde0, butane at 450: 1.047 +- 0.032 of the time (a small cost), peak
  1644 -> 1452 MB (the peak includes the SCF at the default memory_mb).
- UHF CCSD(T) propane triplet (fc 3), new build, against everything in memory (17.8 s, peak 2309 MB): memory_mb 1600
  (per-block route, <ab||cd> streamed) 2.65 +- 0.24, peak 1918 MB; memory_mb 900 (ovvv, vovv, vvvo streamed too)
  3.46 +- 0.43, peak 1554 MB. Energies equal. Where the time goes (round 3): the per-block route's integral passes
  (`t_post_mo_eri` 14 s at 1600; at 900 `mo_eri` 9 s + `post_mo_block_disk` 15 s, one integral pass per row block)
  and `t_tn_streamed` 13 / 18 s, mostly the per-slice reordering on one thread (threaded afterwards, benchmark 8).
Benchmark 8 (runs-head10, `memlimit_uhf2.sbatch`): the streamed UHF slices reordered on all threads, against 91935df in
the same sitting, n = 5: memory_mb 1600 **0.887 +- 0.046** (`t_tn_streamed` 14.2 -> 9.6 s), 900 **0.930 +- 0.038**
(21.4 -> 16.2 s). Energies equal. Still open: one integral pass per UHF block or row block on the per-block route
(would need several blocks per pass from BITE).

Fixed: with a usable disk K stays RI-K (the spill choice never changes the result; the exact K only without a usable
disk, by memory, as before); the stored rule decides on the second build. Its remaining cost against Always is the one
measuring direct build per run (about 5 s here); deciding on both of the first two builds cost the same (3.21 +- 0.11).

## Cluster timing of 2026-12-01 (DUSK 530aece, BITE 78931c4)

### Setup

- Slurm job 1995583, one exclusive AKL007 compute node (AKL043), 2.49 h in one sitting.
- DUSK `main` at 530aece, BITE 78931c4 (head of the BITE branch `codex/open-issues`). RelWithDebInfo, clang, MKL, Intel OpenMP.
- Driver `bench/bench_loop.py`: 79 cases, case order shuffled in every round, a fresh process per run. A case is converged at 5 or more runs and a 95 % t half-width of at most 2 % of the mean (at most 0.02 s for means under 1 s). A converged case leaves the later rounds.
- 76 of 79 cases converged. The other three failed (see the anomalies below); they have no numbers.
- Time in the tables: wall of the SCF run (`wall_run` of `dusk_bench`) for SCF cases, wall of the post step for post cases. Setup, basis and integral set-up are not in it.
- SCF cases use `dusk_bench` with the default convergence, grid level 3, `memory_mb` 100000, def2-universal-jkfit for RI. 23 threads unless the table says otherwise.
- n = number of runs, mean and 95 % half-width (Student t) over those n runs. Peak MB = largest peak working set over the runs.
- Files: `bench/results/2026-12-01_cluster_bite-78931c4/` (`summary.md` is the driver's own table with energies and iterations, `times.csv` one line per run, `raw.csv` the full program line per run, `bench_loop.py` and `bench_full.sbatch` as run). How to repeat it: `bench/README.md`.
- Ratios and speedups: a difference is quoted only when the 95 % intervals of the two means do not overlap, otherwise the table says "no difference". Uncertainties of ratios are propagated roughly, relative half-widths added in quadrature. That treats the two means as independent and ignores that a t half-width at n = 5 is itself uncertain.
- One sitting, interleaved rounds, so the rows of one table can be compared with each other. They are not comparable with the Windows numbers below (other machine, other commit).

### Results

#### Table 1. RI-JK, 23 threads: molecule, basis, functional

| molecule | basis | method | n | mean s | CI half-width s | peak MB | iterations |
|---|---|---|---|---|---|---|---|
| water | def2-svp | HF | 5 | 0.024 | 0.001 | 57 | 9 |
| water | def2-svp | PBE | 5 | 0.050 | 0.001 | 102 | 7 |
| water | def2-svp | B3LYP | 5 | 0.056 | 0.006 | 114 | 7 |
| water | def2-svp | r2SCAN | 5 | 0.061 | 0.001 | 110 | 7 |
| water | def2-svp | wB97X | 5 | 0.057 | 0.001 | 126 | 8 |
| alanine | def2-svp | HF | 5 | 0.216 | 0.002 | 310 | 11 |
| alanine | def2-svp | PBE | 5 | 0.531 | 0.006 | 666 | 16 |
| alanine | def2-svp | B3LYP | 5 | 0.642 | 0.005 | 815 | 14 |
| alanine | def2-svp | r2SCAN | 5 | 0.959 | 0.017 | 662 | 15 |
| alanine | def2-svp | wB97X | 5 | 0.654 | 0.004 | 872 | 12 |
| sucrose | def2-svp | HF | 5 | 5.848 | 0.051 | 2131 | 10 |
| sucrose | def2-svp | PBE | 5 | 6.145 | 0.022 | 5024 | 12 |
| sucrose | def2-svp | B3LYP | 5 | 10.412 | 0.023 | 5376 | 11 |
| sucrose | def2-svp | r2SCAN | 5 | 13.219 | 0.029 | 5046 | 11 |
| sucrose | def2-svp | wB97X | 5 | 16.141 | 0.084 | 7024 | 11 |
| gly15 | def2-svp | HF | 5 | 93.466 | 0.780 | 7602 | 12 |
| gly15 | def2-svp | PBE | 5 | 20.241 | 0.045 | 12590 | 14 |
| gly15 | def2-svp | B3LYP | 5 | 99.989 | 0.388 | 13181 | 12 |
| gly15 | def2-svp | r2SCAN | 5 | 29.345 | 0.081 | 12651 | 13 |
| gly15 | def2-svp | wB97X | 5 | 200.2 | 0.767 | 19943 | 12 |
| water | def2-tzvp | HF | 5 | 0.046 | 0.002 | 108 | 8 |
| water | def2-tzvp | PBE | 5 | 0.077 | 0.003 | 147 | 7 |
| water | def2-tzvp | B3LYP | 5 | 0.084 | 0.002 | 190 | 8 |
| water | def2-tzvp | r2SCAN | 5 | 0.099 | 0.002 | 166 | 7 |
| water | def2-tzvp | wB97X | 5 | 0.089 | 0.001 | 203 | 8 |
| alanine | def2-tzvp | HF | 5 | 0.551 | 0.003 | 496 | 11 |
| alanine | def2-tzvp | PBE | 5 | 1.417 | 0.009 | 1242 | 17 |
| alanine | def2-tzvp | B3LYP | 5 | 1.625 | 0.009 | 1453 | 14 |
| alanine | def2-tzvp | r2SCAN | 5 | 37.390 | 0.092 | 1365 | 9 |
| alanine | def2-tzvp | wB97X | 5 | 1.681 | 0.004 | 1613 | 12 |
| sucrose | def2-tzvp | HF | 5 | 21.786 | 0.069 | 5782 | 11 |
| sucrose | def2-tzvp | PBE | 5 | 22.474 | 0.083 | 11391 | 13 |
| sucrose | def2-tzvp | B3LYP | 5 | 37.589 | 0.322 | 11841 | 12 |
| sucrose | def2-tzvp | r2SCAN | 5 | 48.231 | 0.118 | 11435 | 12 |
| sucrose | def2-tzvp | wB97X | 5 | 57.171 | 0.277 | 16870 | 12 |

#### Table 2. Direct, stored and RI, 23 threads (HF, PBE, B3LYP)

`x direct` = time(direct) / time(this row), with the uncertainty propagated in quadrature from the two relative half-widths (a rough propagation). It is quoted only when the 95 % intervals of the two means do not overlap. RI rows use def2-universal-jkfit, so their energies differ from direct and stored by about 1e-4 to 1e-3 Eh (the RI error).

| molecule | basis | method | JK | n | mean s | CI half-width s | peak MB | x direct |
|---|---|---|---|---|---|---|---|---|
| water | def2-svp | HF | direct | 5 | 0.025 | 0.000 | 12 | - |
| water | def2-svp | HF | stored | 5 | 0.023 | 0.001 | 12 | 1.09 +- 0.05 |
| water | def2-svp | HF | ri | 5 | 0.024 | 0.001 | 57 | no difference |
| water | def2-svp | PBE | direct | 5 | 0.050 | 0.002 | 93 | - |
| water | def2-svp | PBE | stored | 5 | 0.048 | 0.001 | 86 | no difference |
| water | def2-svp | PBE | ri | 5 | 0.050 | 0.001 | 102 | no difference |
| water | def2-svp | B3LYP | direct | 5 | 0.055 | 0.001 | 90 | - |
| water | def2-svp | B3LYP | stored | 5 | 0.051 | 0.002 | 86 | 1.08 +- 0.05 |
| water | def2-svp | B3LYP | ri | 5 | 0.056 | 0.006 | 114 | no difference |
| water | def2-tzvp | HF | direct | 5 | 0.062 | 0.002 | 14 | - |
| water | def2-tzvp | HF | stored | 5 | 0.045 | 0.002 | 18 | 1.38 +- 0.08 |
| water | def2-tzvp | HF | ri | 5 | 0.046 | 0.002 | 108 | 1.35 +- 0.07 |
| water | def2-tzvp | PBE | direct | 5 | 0.090 | 0.002 | 119 | - |
| water | def2-tzvp | PBE | stored | 5 | 0.076 | 0.003 | 122 | 1.18 +- 0.05 |
| water | def2-tzvp | PBE | ri | 5 | 0.077 | 0.003 | 147 | 1.17 +- 0.05 |
| water | def2-tzvp | B3LYP | direct | 5 | 0.108 | 0.003 | 117 | - |
| water | def2-tzvp | B3LYP | stored | 5 | 0.087 | 0.002 | 120 | 1.24 +- 0.04 |
| water | def2-tzvp | B3LYP | ri | 5 | 0.084 | 0.002 | 190 | 1.29 +- 0.05 |
| alanine | def2-svp | HF | direct | 19 | 0.920 | 0.020 | 45 | - |
| alanine | def2-svp | HF | stored | 5 | 0.266 | 0.002 | 221 | 3.46 +- 0.08 |
| alanine | def2-svp | HF | ri | 5 | 0.216 | 0.002 | 310 | 4.26 +- 0.10 |
| alanine | def2-svp | PBE | direct | 6 | 1.504 | 0.029 | 566 | - |
| alanine | def2-svp | PBE | stored | 5 | 0.634 | 0.008 | 716 | 2.37 +- 0.05 |
| alanine | def2-svp | PBE | ri | 5 | 0.531 | 0.006 | 666 | 2.83 +- 0.06 |
| alanine | def2-svp | B3LYP | direct | 5 | 1.516 | 0.018 | 561 | - |
| alanine | def2-svp | B3LYP | stored | 5 | 0.686 | 0.003 | 723 | 2.21 +- 0.03 |
| alanine | def2-svp | B3LYP | ri | 5 | 0.642 | 0.005 | 815 | 2.36 +- 0.03 |
| alanine | def2-tzvp | HF | direct | 5 | 6.859 | 0.029 | 404 | - |
| alanine | def2-tzvp | HF | stored | 5 | 1.757 | 0.022 | 2563 | 3.90 +- 0.05 |
| alanine | def2-tzvp | HF | ri | 5 | 0.551 | 0.003 | 496 | 12.4 +- 0.1 |
| alanine | def2-tzvp | PBE | direct | 5 | 9.436 | 0.121 | 1178 | - |
| alanine | def2-tzvp | PBE | stored | 5 | 2.478 | 0.022 | 3557 | 3.81 +- 0.06 |
| alanine | def2-tzvp | PBE | ri | 5 | 1.417 | 0.009 | 1242 | 6.66 +- 0.10 |
| alanine | def2-tzvp | B3LYP | direct | 39 | 9.595 | 0.189 | 1120 | - |
| alanine | def2-tzvp | B3LYP | stored | 5 | 2.971 | 0.036 | 3586 | 3.23 +- 0.07 |
| alanine | def2-tzvp | B3LYP | ri | 5 | 1.625 | 0.009 | 1453 | 5.90 +- 0.12 |
| sucrose | def2-svp | HF | direct | 5 | 36.459 | 0.635 | 1433 | - |
| sucrose | def2-svp | HF | stored | 5 | 10.144 | 0.065 | 14886 | 3.59 +- 0.07 |
| sucrose | def2-svp | HF | ri | 5 | 5.848 | 0.051 | 2131 | 6.23 +- 0.12 |
| sucrose | def2-svp | PBE | direct | 5 | 40.442 | 0.549 | 3690 | - |
| sucrose | def2-svp | PBE | stored | 5 | 11.828 | 0.071 | 18217 | 3.42 +- 0.05 |
| sucrose | def2-svp | PBE | ri | 5 | 6.145 | 0.022 | 5024 | 6.58 +- 0.09 |
| sucrose | def2-svp | B3LYP | direct | 5 | 44.009 | 0.771 | 3808 | - |
| sucrose | def2-svp | B3LYP | stored | 5 | 14.519 | 0.124 | 18364 | 3.03 +- 0.06 |
| sucrose | def2-svp | B3LYP | ri | 5 | 10.412 | 0.023 | 5376 | 4.23 +- 0.07 |

#### Table 3. Thread scaling, sucrose def2-SVP, RI-JK

Speedup = time(1 thread) / time(t); efficiency = speedup / t. Uncertainty by quadrature of the relative half-widths. Threads are set by OMP_NUM_THREADS and MKL_NUM_THREADS with OMP_PLACES=cores and OMP_PROC_BIND=close; the 23-thread rows are the ones of Table 1.

| method | threads | n | mean s | CI half-width s | peak MB | speedup | efficiency |
|---|---|---|---|---|---|---|---|
| HF | 1 | 7 | 39.111 | 0.733 | 1668 | 1 | 1 |
| HF | 8 | 5 | 7.691 | 0.055 | 1819 | 5.1 +- 0.1 | 0.64 +- 0.01 |
| HF | 23 | 5 | 5.848 | 0.051 | 2131 | 6.7 +- 0.1 | 0.29 +- 0.01 |
| HF | 46 | 6 | 5.100 | 0.087 | 2636 | 7.7 +- 0.2 | 0.17 +- 0.00 |
| PBE | 1 | 5 | 50.719 | 0.191 | 4532 | 1 | 1 |
| PBE | 8 | 5 | 8.784 | 0.140 | 4702 | 5.8 +- 0.1 | 0.72 +- 0.01 |
| PBE | 23 | 5 | 6.145 | 0.022 | 5024 | 8.3 +- 0.0 | 0.36 +- 0.00 |
| PBE | 46 | 5 | 4.526 | 0.011 | 5518 | 11.2 +- 0.1 | 0.24 +- 0.00 |

#### Table 4. Post-HF, 23 threads

Time is the wall of the post step (MP2 relaxed density, or CCSD + (T) + unrelaxed density), on a tightly converged HF reference. Water uses frozen core 0, alanine frozen core 5. `uhf3` = UHF triplet, `uhf1` = UHF closed-shell singlet.

| molecule | basis | reference | method | n | mean s | CI half-width s | peak MB | result |
|---|---|---|---|---|---|---|---|---|
| water | def2-tzvp | rhf1 | MP2 | 5 | 0.105 | 0.002 | 132 | converged |
| water | def2-tzvp | rhf1 | CCSD(T) | 5 | 0.356 | 0.003 | 178 | converged |
| water | def2-tzvp | uhf3 | MP2 | 5 | 0.170 | 0.003 | 190 | converged |
| water | def2-tzvp | uhf3 | CCSD(T) | 5 | 6.398 | 0.036 | 976 | converged |
| alanine | def2-svp | rhf1 | MP2 | 0 | - | - | - | FAILED: rc=2 error: SCF not converged |
| alanine | def2-svp | rhf1 | CCSD(T) | 0 | - | - | - | FAILED: rc=2 error: SCF not converged |
| alanine | def2-svp | uhf1 | MP2 | 5 | 28.370 | 0.384 | 6665 | converged |
| alanine | def2-svp | uhf1 | CCSD(T) | 0 | - | - | - | FAILED: timeout |

### Anomalies seen in this run

Observations only. None of them is explained.

- alanine def2-TZVP r2SCAN RI: 37.390 s (n = 5, half-width 0.092 s, 9 iterations). PBE takes 1.417 s (17 iterations) and B3LYP 1.625 s (14 iterations) on the same molecule and basis. At def2-SVP r2SCAN is 0.959 s against 0.531 s for PBE. Water and sucrose r2SCAN at def2-TZVP do not show it (sucrose 48.2 s against 22.5 s PBE).
  **Explained and fixed on branch `issue-37-r2scan-speed` (issue #37, 2026-12-02).** Breakdown of the cluster run (raw.csv, round 1): PBE 17 DIIS
  iterations, XC 0.88 s (18 evaluations), RI-J 0.05 s, first-step response 0.07 s, diagonalisation 0.12 s, no second order. r2SCAN 9 iterations,
  of which 7 second order: XC response 32.5 s (50 response builds = 100 meta-GGA XC evaluations), XC 1.5 s (10 evaluations), RI-J 0.33 s,
  other second-order work 2.9 s, diagonalisation 0.01 s. Cause: the optimal-damping first step took the local finite-difference meta-GGA kernel,
  whose curvature along the Roothaan step was -3.3 while the energy along that step has a curvature of +14..+17 (line scan t = 0.01..1); the
  whole step was taken, E rose 7.1 Eh, and `SecondOrder::Auto` handed over to TRAH. Fix: the first step's meta-GGA kernel is the secant over
  D +- 0.1 step (`XC::response(..., secant)`, same cost); LDA/GGA keep libxc's fxc. WSL, 2 threads, n = 3 each, same sitting, interleaved:
  r2SCAN 152.8-155.1 s -> 11.76-11.91 s (14 DIIS iterations, 0.081 of the first step, 1 response build); PBE 4.65-4.70 s -> 4.62-4.67 s
  (no difference, same energy to all digits). r2SCAN energy -323.66406179949718 -> -323.66406179945454 (4.3e-11 Eh). What remains:
  one r2SCAN XC evaluation costs about 3x a PBE one (0.67 against 0.21 s here; tau and its potential), not examined. Cluster not rerun.
- gly15 def2-SVP: HF RI 93.5 s, B3LYP RI 100.0 s and wB97X RI 200.2 s against PBE 20.2 s and r2SCAN 29.3 s. The cases with exact exchange are 4.6 to 9.9 times the PBE time; RI-K dominates their cost. Peak memory is 7.6 GB (HF) to 19.9 GB (wB97X).
- `dusk_post` alanine def2-SVP RHF MP2 and RHF CCSD(T) failed with `rc=2 error: SCF not converged` (both cases, round 1 and round 2; a case that fails twice is dropped). Each failed after 1.4 to 1.5 s. The plain SCF case `scf alanine def2-svp hf ...` of the same molecule and basis converges in 11 iterations. Facts from `bench_loop.py` and `bench/bench_post.cpp`:
  - `dusk_post` does not use the SCF cases' settings. It sets the convergence to `{1e-13, 1e-10, 1e-10, 1e-11, 1e-10}` (energy 1e-13; `Convergence::tight()` is `{1e-9, 1e-7, 7e-6, 1e-8, 1e-7}`) and `integral_threshold = 1e-14`. The SCF cases use the default convergence.
  - `dusk_post` gives no auxiliary basis, so `Options::jk` stays `Auto` (Stored if the integrals fit in the memory budget, else Direct). The SCF cases above use RI, direct or stored by name.
  - `max_iterations` is the default, 100. Verbosity is 0, so the iteration count of the failed runs is not in the output and the `raw.csv` lines of those runs are empty.
  - The same call with `uhf` and multiplicity 1 (`post alanine def2-svp uhf1 mp2 fc5 r`) converged in all 5 runs, energy -321.5668844174 Eh, equal to the direct HF energy of the SCF case to 1e-10 (-321.5668844173).
  - Water def2-TZVP RHF with the same settings converged (MP2 and CCSD(T) rows).
  - A failure after 1.4 s means the SCF ended early; whether that was the iteration limit or another exit is not known from this run.
- `dusk_post` alanine def2-SVP UHF (singlet) CCSD(T) hit the per-case timeout of 1500 s (`--run-timeout`, default 1500, not changed in `bench_full.sbatch`) in round 1 and round 2 and was dropped. The MP2 case of the same reference takes 28.4 s.
- Two cases ran many more rounds than the rest: alanine def2-SVP HF direct (n = 19) and alanine def2-TZVP B3LYP direct (n = 39). Their half-widths (2.2 % and 2.0 % of the mean) stayed at the edge of the rule. Alanine def2-SVP PBE direct has n = 6.

### Per-phase profile of 2026-12-02 (Slurm job 2002264, DUSK c86917d, BITE 78931c4)

Separate job, not the same sitting as the tables above: do not subtract its times from theirs. One exclusive node (AKL010),
8 cases x 3 runs, interleaved; DUSK's own phase timers (`dusk_bench`, grid 3, default convergence); `perf` is not installed on the
nodes, so there is no call-graph profile. Files: `bench/results/2026-12-02_cluster_profile/` (`profile.md` = all phases,
`raw.csv`, `prof.py`, `prof.sbatch`). The DUSK binary was c86917d, so the r2SCAN case below is still the #37 behaviour.
Phase shares are exclusive seconds as % of `wall_run`; times are mean (min-max) of n = 3.

| case | threads | wall_run s | iterations | where the time goes |
|---|---|---|---|---|
| sucrose SVP HF direct | 23 | 36.94 (36.80-37.07) | 10 | J/K build 98.6 % |
| sucrose SVP HF direct | 8 | 73.86 (73.73-74.06) | 10 | J/K build 99.5 % |
| sucrose SVP HF direct | 1 | 516.85 (516.47-517.37) | 10 | J/K build 99.9 % |
| sucrose SVP HF RI | 23 | 5.95 (5.91-6.02) | 10 | RI-K 69 % (dgemm 53 %, dsyrk 13 %), B tensor 16 %, RI-J 5 % |
| sucrose SVP HF stored | 23 | 10.33 (10.29-10.36) | 10 | ERI setup 40 %, J/K build 56 % |
| alanine TZVP r2SCAN RI | 23 | 37.89 (37.69-38.01) | 9 | XC 90 % (mostly second-order response), other second order 8 % |
| alanine TZVP PBE RI | 23 | 1.43 (1.41-1.45) | 17 | XC 67 %, diagonalisation 8 % |
| sucrose TZVP r2SCAN RI | 23 | 48.77 (48.74-48.81) | 12 | XC 84 %, B tensor 7 %, diagonalisation 4 % |

- Direct HF thread scaling (sucrose SVP): 7.0x on 8 threads (87 % efficiency), 14.0x on 23 (61 %), against 1 thread.
- Inside XC, CPU-seconds summed over threads: density on the grid and V_xc assembly dominate (sucrose TZVP r2SCAN 269 and 320 cpu-s),
  libxc itself is small (6 cpu-s), AO values 7 cpu-s. The next XC target is the density / V_xc contraction, not libxc.
- RI HF: one dgemm of RI-K is half the time; the B tensor (16 %) is built once.

### Not covered by this run

- RI-J with exact K (no case in `bench_loop.py`).
- Analytic gradients (no bench entry).
- ECP, grid levels other than 3, other molecules than water, alanine, sucrose and gly15, other thread counts than 1, 8, 23 and 46.
- Comparison with occ: not part of this run (see the older sections).

---

# Older report: overnight run of 2026-11-26/27, Windows i9-13900 (DUSK e85d50d, BITE eb8e903)

Written for the owner; all numbers come from `bench\results\2026-11-26_overnight.csv` (pass 1) and `2026-11-27_overnight2.csv` (pass 2),
recomputed by `bench\analyse_overnight.py` (`python -I bench\analyse_overnight.py`, standard library only; it prints every table below).
The driver's own summaries (`*_summary.md`) agree with it for pass 1 (checked on the group-a, c and d tables).

## Summary

1. Compared: DUSK (e85d50d, BITE eb8e903) against occ (the occ inside NoSpherA2) for SCF on alanine (119 basis functions) and sucrose (432),
   def2-SVP with def2-universal-jkfit density fitting, same thread count, HF/PBE/B3LYP/r2SCAN, on an i9-13900 that was not idle (other programs, median 8-11 % load).
2. DUSK against occ, SCF time (DUSK `SCF::run` / occ's own SCF time, ratio below 1 = DUSK faster; 95 % interval; n = 7 per arm, alanine 14):
   sucrose at 8 threads HF 0.93 [0.92, 0.94], PBE 0.72 [0.72, 0.77], B3LYP 0.79 [0.79, 0.80]; sucrose r2SCAN at 24 threads 0.84 [0.84, 0.86];
   alanine PBE 0.72, r2SCAN 0.67, B3LYP 0.91 (8 threads). DUSK is slower only for alanine HF: 1.13 [1.09, 1.15] at 8 threads, 1.56 [1.53, 1.60] at 24.
3. Iterations: DUSK needs fewer for sucrose (8-10 against 9-13); per iteration it costs 5-12 % more than occ on sucrose HF, B3LYP and r2SCAN,
   and is equal (sucrose PBE at 8 threads, 0.94 [0.93, 1.00]) or cheaper (alanine DFT, 0.67-0.91) in the other cases. With DUSK's stricter default convergence the gain shrinks (sucrose HF 1.08, B3LYP 0.91, r2SCAN 0.97).
4. Neither program gets faster beyond 8 threads on this machine; DUSK's best is 12-16 threads, about 6 % better than 8 (sucrose), and 24 or 32 threads are slower.
5. Main caveat: the machine was not idle (median other load 8-11 %, up to 21 %), the two programs use different DFT grids (r2SCAN energies differ
   by 1e-4 to 3.5e-4 Eh, so the work is not equal), and occ's SCF timer may exclude set-up that DUSK's `run` includes (section 3.3).

## 1. Method

### 1.1 Machine, load, binaries

| item | value |
|---|---|
| CPU | i9-13900: 8 P-cores with hyper-threading (16 threads) + 16 E-cores = 32 logical CPUs; 128 GB; Windows 11; power plan Balanced |
| thread control | `OMP_NUM_THREADS` = `MKL_NUM_THREADS` = t for DUSK (also set inside `dusk_bench`); occ gets t in its TOML. No affinity (`KMP_AFFINITY`, `OMP_PROC_BIND`, `OMP_PLACES` unset): where the OS put the threads is not recorded |
| DUSK | commit e85d50d (recorded in the CSV), `dusk_bench.exe` built 2026-11-26 20:01 against BITE eb8e903 (from `docs\STATUS.md`; the CSV does not record the BITE commit) |
| occ | `v0.7.5-186-g61ce962d3`, compiled into `NoSpherA2_TEST\build\release-windows\bin\NoSpherA2.exe` (`tests\ref\README.md`, `bench\run_bench.py`) |
| run discipline | one process at a time, a fresh process per run, normal priority, 5 s pause, rounds interleaved (round 1 of every case, then round 2, ...), the arms of a case run next to each other |
| pass 1 | 2026-11-26 22:36-2026-11-27 01:49, complete, 544 runs (a 336, b 40, c 90, d 64, e 14) |
| pass 2 | 2026-11-27 01:59-02:16, stopped by the convergence check, 151 runs, group a for alanine only |
| failures | none: all 695 rows have status ok, no case was dropped, no run timed out |

Both passes started 10 minutes after their start time because a stale lock file (marked RELEASED) was still present; this does not change any number.

Background load: `other_load_mean_pct` is the CPU use of other processes during each run. Percentiles over runs:

| pass | tool | runs | p5 | p25 | median | p75 | p95 | max |
|---|---|---|---|---|---|---|---|---|
| 1 | occ | 112 | 5.7 | 7.1 | 7.8 | 8.4 | 10.6 | 20.7 |
| 1 | dusk | 432 | 4.7 | 6.9 | 10.0 | 11.9 | 16.8 | 20.5 |
| 2 | occ | 51 | 4.9 | 6.8 | 8.6 | 9.4 | 11.7 | 14.1 |
| 2 | dusk | 100 | 6.1 | 8.0 | 11.1 | 15.0 | 17.2 | 19.8 |

Runs of DUSK saw 2-3 points more other load than runs of occ (the cause is not known; it may be the way the two processes are accounted).
Within a case, occ's run time correlates with the load (rank correlation 0.38), DUSK's much less (0.14-0.17). A correlation is not a size of effect; the load was not corrected for, and if it biases the ratios it works against occ.

### 1.2 What "same approximation" means

Same: basis def2-SVP (spherical; the basis files are numerically the same, `tests\ref\README.md`), density fitting with def2-universal-jkfit for J
(and for K in HF and the hybrid B3LYP; occ's default policy), same molecule geometry, same thread count. Different, and not made equal:

* Convergence. occ's rule is fixed: |dE| < 1e-6 |E_elec| and max|FDS-SDF| < 1e-5. Arm `ms-occconv` of DUSK uses that rule (E_elec taken from occ's run of the same
  round); this is the arm of all ratios below. Arm `ms-default` is DUSK's own, stricter default.
  The iteration counts are each program's own count; whether both count the guess step the same way is not verified, so "per iteration" ratios depend on that.
* DFT grids. Neither grid can be made identical. Point counts (occ from its log, DUSK level 3), and the energy difference E(DUSK default) - E(occ):

| case | occ grid points | DUSK grid points (level 3) | DUSK / occ | E(DUSK default) - E(occ), round 1 (Eh) | max abs over rounds (Eh) |
|---|---|---|---|---|---|
| alanine/pbe-ri | 132838 | 135583 | 1.021 | +1.67e-06 | 1.7e-06 |
| alanine/b3lyp-ri | 132838 | 135583 | 1.021 | -7.32e-07 | 7.3e-07 |
| alanine/r2scan-ri | 132838 | 135583 | 1.021 | +1.07e-04 | 1.1e-04 |
| sucrose/pbe-ri | 460724 | 453746 | 0.985 | -8.18e-06 | 8.2e-06 |
| sucrose/b3lyp-ri | 460724 | 453746 | 0.985 | -1.32e-05 | 1.3e-05 |
| sucrose/r2scan-ri | 460724 | 453746 | 0.985 | +3.49e-04 | 3.5e-04 |

  The point counts are within 2 %, but the grids are built differently. PBE and B3LYP energies agree to 1e-6..1.3e-5 Eh. r2SCAN differs by 1.1e-4 (alanine) and 3.5e-4 Eh (sucrose):
  the r2SCAN rows compare programs that do not solve the same problem to the same accuracy (`docs\STATUS.md`: on ethane occ's r2SCAN energy moves by 8e-5 Eh between its own grids, most likely its grid, not proven; not examined here).
* HF energies agree to 1e-9..5e-9 Eh (DUSK default convergence) and up to 2.4e-8 Eh (occ's rule); occ's own convergence error is about 2e-9 (`tests
ef\README.md`).
* Peak memory is the peak working set of the process; for occ the whole NoSpherA2 process.

### 1.3 Statistics

Every number is a median with a 95 % bootstrap percentile interval of the median (2000 resamples, fixed seed; the code is copied from `bench\run_bench.py`).
Ratios are formed per round from the two arms of the same round, and carry their own interval. A ratio whose interval contains 1 is called "no difference".
n < 3 has no interval; n = 3 has an interval that is little more than min to max. The first run of every case (a warm-up flag in the CSV) is included, as in the driver's summary;
leaving it out changes no group-a median ratio by more than 1.1 % (`--section nowarmup`). The intervals measure run-to-run spread inside one night; slow changes of the machine are not in them.

### 1.4 Convergence criterion that ended the run, and cases with too few runs

The rule (`docs\STATUS.md`, check script `build\conv_check.py`): stop when pass 1 is finished and at least 90 % of the cases with n >= 3 have a bootstrap half-width of the median run time of at most 3 %,
and the median half-width of group a is at most 2 %. Recomputed from the CSVs:

| group | cases (arms counted separately) | cases with n >= 3 | median half-width | max half-width | share <= 3 % |
|---|---|---|---|---|---|
| a | 48 | 48 | 1.00 % | 5.97 % | 98 % |
| b | 14 | 12 | 1.01 % | 8.07 % | 83 % |
| c | 30 | 30 | 0.42 % | 3.52 % | 97 % |
| d | 25 | 14 | 1.04 % | 7.46 % | 71 % |
| e | 7 | 0 | - | - | - |

all groups: 92 % of 104 cases with n >= 3 have half-width <= 3 %; group a median half-width 1.00 %.

rows per pass and group: pass 1 group a: 336, pass 1 group b: 40, pass 1 group c: 90, pass 1 group d: 64, pass 1 group e: 14, pass 2 group a: 151

rows not ok or dropped: 0

The check passed at 02:16, which ended pass 2. It does not cover the 20 cases with fewer than 3 runs (no interval): all 7 of group e, 11 of the 25 group-d arms, and 2 group-b cases (sucrose HF direct); `--section convergence` lists them. Pass 2 holds one unpaired occ run (r2SCAN, alanine, 24 threads, round 2, written when the run was stopped); the committed pass-2 summary
counts it as n = 1 for occ, the CSV has 2 occ and 1 DUSK run for that case. Alanine r2SCAN at 24 threads therefore has 8 pairs (7 + 1), not 14.

## 2. Headline

SCF time, DUSK with occ's convergence rule (`SCF::run`) divided by occ's own SCF time. n = pairs of runs from the same round.

| case | threads | occ SCF s | DUSK run s | ratio DUSK / occ | n |
|---|---|---|---|---|---|
| sucrose HF | 8 | 7.605 [7.573, 7.650] | 7.076 [7.018, 7.138] | 0.93 [0.92, 0.94] | 7 |
| sucrose PBE | 8 | 12.202 [12.131, 12.369] | 8.912 [8.755, 9.371] | 0.72 [0.72, 0.77] | 7 |
| sucrose B3LYP | 8 | 18.709 [18.503, 18.823] | 14.790 [14.743, 14.884] | 0.79 [0.79, 0.80] | 7 |
| sucrose R2SCAN | 24 | 25.599 [25.589, 25.659] | 21.553 [21.462, 22.038] | 0.84 [0.84, 0.86] | 7 |
| alanine HF | 8 | 0.099 [0.098, 0.102] | 0.112 [0.110, 0.115] | 1.13 [1.09, 1.15] | 14 |
| alanine PBE | 8 | 0.816 [0.809, 0.823] | 0.591 [0.585, 0.596] | 0.72 [0.71, 0.73] | 14 |
| alanine B3LYP | 8 | 0.716 [0.710, 0.724] | 0.651 [0.633, 0.661] | 0.91 [0.89, 0.92] | 14 |
| alanine R2SCAN | 8 | 1.728 [1.704, 1.745] | 1.160 [1.156, 1.166] | 0.67 [0.66, 0.68] | 14 |

## 3. DUSK against occ (group a)

### 3.1 What is compared

* `run / SCF`: DUSK `SCF::run` (grid build, RI B tensor, guess and iterations; construction before `run` is 0.01 s) against occ's own "SCF energy converged after" time. Used for the headline.
* `total / occ process wall`: DUSK construction + run against the whole occ process (start-up, basis and grid set-up, output, SCF).
  `DUSK process wall / occ process wall` is the same with DUSK's whole process, including its own start-up.
* `per iteration`: ratio of seconds per iteration, from each program's own iteration count.
* `default conv.`: DUSK run time with DUSK's own convergence, against occ's SCF time.

### 3.2 Tables

Pass 1 and pass 2 are pooled for alanine (both have the case, 7 + 7 pairs); sucrose is pass 1 only (7 pairs). Times are medians with intervals; "n pairs" shows pass 1 + pass 2.

**8 threads**

| case | n pairs (pass 1 + 2) | occ SCF s | DUSK run s (occ conv.) | iterations DUSK / occ | occ s/iter | DUSK s/iter | run / SCF | per iteration | total / occ process wall | DUSK process wall / occ process wall | default conv.: run / occ SCF | default conv. iterations |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| alanine/hf-ri | 14 (7+7) | 0.099 [0.098, 0.102] | 0.112 [0.110, 0.115] | 9 / 10 | 0.0099 [0.0098, 0.0102] | 0.0124 [0.0122, 0.0127] | 1.13 [1.09, 1.15] | 1.25 [1.21, 1.28] | 0.45 [0.43, 0.46] | 0.53 [0.51, 0.55] | 1.26 [1.21, 1.28] | 11 |
| alanine/pbe-ri | 14 (7+7) | 0.816 [0.809, 0.823] | 0.591 [0.585, 0.596] | 14 / 14 | 0.0583 [0.0578, 0.0588] | 0.0422 [0.0418, 0.0426] | 0.72 [0.71, 0.73] | 0.72 [0.71, 0.73] | 0.58 [0.57, 0.59] | 0.68 [0.67, 0.69] | 0.79 [0.78, 0.81] | 16 |
| alanine/b3lyp-ri | 14 (7+7) | 0.716 [0.710, 0.724] | 0.651 [0.633, 0.661] | 12 / 11 | 0.0651 [0.0646, 0.0658] | 0.0543 [0.0528, 0.0551] | 0.91 [0.89, 0.92] | 0.83 [0.82, 0.84] | 0.72 [0.70, 0.73] | 0.83 [0.82, 0.84] | 1.00 [0.98, 1.01] no difference | 14 |
| alanine/r2scan-ri | 14 (7+7) | 1.728 [1.704, 1.745] | 1.160 [1.156, 1.166] | 13 / 13 | 0.1329 [0.1311, 0.1343] | 0.0892 [0.0889, 0.0897] | 0.67 [0.66, 0.68] | 0.67 [0.66, 0.68] | 0.61 [0.60, 0.62] | 0.66 [0.65, 0.67] | 0.75 [0.74, 0.76] | 15 |
| sucrose/hf-ri | 7 (7) | 7.605 [7.573, 7.650] | 7.076 [7.018, 7.138] | 8 / 9 | 0.8450 [0.8415, 0.8500] | 0.8844 [0.8772, 0.8922] | 0.93 [0.92, 0.94] | 1.05 [1.04, 1.06] | 0.73 [0.72, 0.73] | 0.74 [0.73, 0.74] | 1.08 [1.07, 1.09] | 10 |
| sucrose/pbe-ri | 7 (7) | 12.202 [12.131, 12.369] | 8.912 [8.755, 9.371] | 10 / 13 | 0.9386 [0.9332, 0.9514] | 0.8912 [0.8755, 0.9371] | 0.72 [0.72, 0.77] | 0.94 [0.93, 1.00] | 0.57 [0.57, 0.62] | 0.62 [0.62, 0.67] | 0.82 [0.81, 0.83] | 12 |
| sucrose/b3lyp-ri | 7 (7) | 18.709 [18.503, 18.823] | 14.790 [14.743, 14.884] | 9 / 12 | 1.5591 [1.5419, 1.5686] | 1.6434 [1.6382, 1.6538] | 0.79 [0.79, 0.80] | 1.05 [1.05, 1.07] | 0.67 [0.67, 0.71] | 0.71 [0.71, 0.75] | 0.91 [0.90, 0.92] | 11 |

**24 threads**

| case | n pairs (pass 1 + 2) | occ SCF s | DUSK run s (occ conv.) | iterations DUSK / occ | occ s/iter | DUSK s/iter | run / SCF | per iteration | total / occ process wall | DUSK process wall / occ process wall | default conv.: run / occ SCF | default conv. iterations |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| alanine/hf-ri | 14 (7+7) | 0.102 [0.101, 0.104] | 0.160 [0.158, 0.161] | 9 / 10 | 0.0102 [0.0101, 0.0104] | 0.0177 [0.0176, 0.0179] | 1.56 [1.53, 1.60] | 1.74 [1.71, 1.78] | 0.61 [0.60, 0.62] | 0.71 [0.70, 0.72] | 1.70 [1.68, 1.74] | 11 |
| alanine/pbe-ri | 14 (7+7) | 0.806 [0.800, 0.815] | 0.611 [0.608, 0.618] | 14 / 14 | 0.0576 [0.0571, 0.0582] | 0.0437 [0.0434, 0.0441] | 0.76 [0.75, 0.77] | 0.76 [0.75, 0.77] | 0.62 [0.60, 0.62] | 0.72 [0.70, 0.73] | 0.85 [0.82, 0.85] | 16 |
| alanine/b3lyp-ri | 14 (7+7) | 0.705 [0.698, 0.713] | 0.696 [0.688, 0.710] | 12 / 11 | 0.0641 [0.0635, 0.0648] | 0.0580 [0.0573, 0.0591] | 0.99 [0.97, 1.00] | 0.91 [0.89, 0.92] | 0.77 [0.76, 0.78] | 0.89 [0.88, 0.90] | 1.09 [1.08, 1.11] | 14 |
| alanine/r2scan-ri | 8 (7+1) | 1.602 [1.581, 1.608] | 1.104 [1.097, 1.117] | 13 / 13 | 0.1232 [0.1216, 0.1237] | 0.0850 [0.0844, 0.0859] | 0.69 [0.68, 0.70] | 0.69 [0.68, 0.70] | 0.62 [0.61, 0.62] | 0.68 [0.67, 0.68] | 0.77 [0.77, 0.78] | 15 |
| sucrose/hf-ri | 7 (7) | 7.826 [7.761, 7.870] | 7.367 [7.349, 7.396] | 8 / 9 | 0.8696 [0.8624, 0.8744] | 0.9209 [0.9186, 0.9245] | 0.95 [0.94, 0.95] | 1.06 [1.06, 1.07] | 0.75 [0.75, 0.75] | 0.76 [0.76, 0.76] | 1.09 [1.08, 1.09] | 10 |
| sucrose/pbe-ri | 7 (7) | 11.602 [11.516, 11.631] | 9.333 [9.274, 9.405] | 10 / 13 | 0.8924 [0.8859, 0.8947] | 0.9333 [0.9274, 0.9405] | 0.81 [0.80, 0.82] | 1.05 [1.04, 1.06] | 0.67 [0.63, 0.67] | 0.72 [0.68, 0.73] | 0.91 [0.90, 0.91] | 12 |
| sucrose/b3lyp-ri | 7 (7) | 18.346 [18.244, 18.407] | 14.985 [14.937, 15.008] | 9 / 12 | 1.5288 [1.5203, 1.5339] | 1.6650 [1.6597, 1.6675] | 0.82 [0.81, 0.82] | 1.09 [1.08, 1.09] | 0.70 [0.69, 0.70] | 0.73 [0.73, 0.73] | 0.93 [0.93, 0.94] | 11 |
| sucrose/r2scan-ri | 7 (7) | 25.599 [25.589, 25.659] | 21.553 [21.462, 22.038] | 9 / 12 | 2.1333 [2.1324, 2.1382] | 2.3947 [2.3847, 2.4486] | 0.84 [0.84, 0.86] | 1.12 [1.12, 1.14] | 0.77 [0.77, 0.78] | 0.80 [0.79, 0.81] | 0.97 [0.96, 0.97] | 11 |

**32 threads**

| case | n pairs (pass 1 + 2) | occ SCF s | DUSK run s (occ conv.) | iterations DUSK / occ | occ s/iter | DUSK s/iter | run / SCF | per iteration | total / occ process wall | DUSK process wall / occ process wall | default conv.: run / occ SCF | default conv. iterations |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| sucrose/hf-ri | 7 (7) | 7.844 [7.781, 7.888] | 7.624 [7.618, 7.662] | 8 / 9 | 0.8715 [0.8646, 0.8765] | 0.9530 [0.9522, 0.9578] | 0.97 [0.97, 0.98] | 1.09 [1.09, 1.10] | 0.77 [0.77, 0.78] | 0.79 [0.79, 0.79] | 1.12 [1.12, 1.14] | 10 |

Reading the ratios, per method:

* HF, alanine: DUSK needs one iteration fewer (9 against 10) but each costs 25 % more at 8 threads and 74 % more at 24; total 13 % and 56 % slower. The run is 0.1 s long: thread start-up and the
  small-matrix parts (guess 14 %, fock_diag 13 % of DUSK's time at 24 threads, section 4) do not scale. Whole process: DUSK 0.45 [0.43, 0.46] (8 threads) of occ's wall time, because occ's process needs 0.16 s outside its SCF time.
* HF, sucrose: one iteration fewer (8 against 9); each costs 5-9 % more; SCF time 0.93 / 0.95 / 0.97 at 8 / 24 / 32 threads, all intervals below 1 but close to it (3-7 % faster). With DUSK's default convergence DUSK is 8-12 % slower
  (10 iterations). Whole process 0.73-0.77: occ spends 2.2 s outside its SCF time on sucrose.
* PBE: DUSK is 19-28 % faster on SCF time (0.72 alanine and sucrose at 8 threads; 0.76-0.81 at 24); on sucrose with 10 against 13 iterations and an equal cost per iteration (0.94 [0.93, 1.00] at 8 threads, 1.05 at 24 threads).
* B3LYP: alanine 0.91 at 8 threads, 0.99 [0.97, 1.00] at 24 threads (equal to occ, the upper end of the interval is 1.00); sucrose 0.79 / 0.82, with 9 against 12 iterations and 5-9 % more per iteration.
  DUSK default convergence: alanine 1.00 [0.98, 1.01] at 8 threads, no difference; 1.09 at 24.
* r2SCAN: alanine 0.67-0.69, sucrose (24 threads only) 0.84: 9 against 12 iterations, 12 % more per iteration. This is the case where the grids and the converged energy differ most (section 1.2).

Memory (peak working set, whole process):

| case | occ peak working set GB (whole NoSpherA2 process) | DUSK peak working set GB | DUSK / occ |
|---|---|---|---|
| alanine/hf-ri/t24 | 0.22 | 0.13 | 0.56 |
| alanine/pbe-ri/t24 | 0.20 | 0.56 | 2.86 |
| alanine/b3lyp-ri/t24 | 0.25 | 0.63 | 2.53 |
| alanine/r2scan-ri/t24 | 0.21 | 0.56 | 2.64 |
| sucrose/hf-ri/t8 | 1.49 | 1.67 | 1.12 |
| sucrose/hf-ri/t24 | 1.64 | 1.77 | 1.08 |
| sucrose/pbe-ri/t24 | 1.52 | 4.58 | 3.02 |
| sucrose/b3lyp-ri/t24 | 1.68 | 4.92 | 2.92 |
| sucrose/r2scan-ri/t24 | 1.55 | 4.58 | 2.95 |

DUSK's DFT runs hold the AO cache (3 GB on sucrose; `memory_mb` default of the bench = 100000); HF-RI is equal to occ within 12 %.

### 3.3 Passes: pooling and agreement

Pass 1 and pass 2 were pooled for alanine. Each pass separately, with the disjoint-interval test (flag only if the two 95 % intervals do not overlap):

| case | n p1 | n p2 | run/SCF p1 | run/SCF p2 | per-iter p1 | per-iter p2 | occ SCF s p1 | occ SCF s p2 | DUSK run s p1 | DUSK run s p2 | verdict (disjoint intervals) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| alanine/hf-ri | 7 | 7 | 1.15 [1.12, 1.18] | 1.12 [1.07, 1.14] | 1.27 [1.24, 1.32] | 1.24 [1.18, 1.27] | 0.098 [0.097, 0.100] | 0.102 [0.099, 0.104] | 0.111 [0.108, 0.118] | 0.112 [0.109, 0.115] | agree |
| alanine/hf-ri | 7 | 7 | 1.57 [1.53, 1.60] | 1.56 [1.50, 1.62] | 1.74 [1.71, 1.78] | 1.73 [1.67, 1.80] | 0.101 [0.101, 0.106] | 0.102 [0.101, 0.104] | 0.159 [0.158, 0.161] | 0.160 [0.158, 0.162] | agree |
| alanine/pbe-ri | 7 | 7 | 0.71 [0.70, 0.72] | 0.72 [0.72, 0.76] | 0.71 [0.70, 0.72] | 0.72 [0.72, 0.76] | 0.822 [0.820, 0.833] | 0.810 [0.805, 0.813] | 0.590 [0.581, 0.593] | 0.595 [0.585, 0.602] | occ SCF s differs |
| alanine/pbe-ri | 7 | 7 | 0.77 [0.76, 0.77] | 0.75 [0.73, 0.77] | 0.77 [0.76, 0.77] | 0.75 [0.73, 0.77] | 0.806 [0.790, 0.806] | 0.815 [0.801, 0.831] | 0.613 [0.608, 0.619] | 0.610 [0.608, 0.623] | agree |
| alanine/b3lyp-ri | 7 | 7 | 0.91 [0.90, 0.94] | 0.90 [0.88, 0.92] | 0.83 [0.83, 0.86] | 0.83 [0.81, 0.84] | 0.714 [0.698, 0.720] | 0.719 [0.711, 0.725] | 0.652 [0.647, 0.657] | 0.642 [0.633, 0.666] | agree |
| alanine/b3lyp-ri | 7 | 7 | 1.00 [0.97, 1.03] no difference | 0.97 [0.96, 1.00] | 0.91 [0.89, 0.95] | 0.89 [0.88, 0.91] | 0.704 [0.697, 0.722] | 0.705 [0.698, 0.708] | 0.715 [0.690, 0.723] | 0.688 [0.679, 0.696] | agree |
| alanine/r2scan-ri | 7 | 7 | 0.68 [0.67, 0.69] | 0.67 [0.66, 0.68] | 0.68 [0.67, 0.69] | 0.67 [0.66, 0.68] | 1.727 [1.690, 1.731] | 1.737 [1.704, 1.749] | 1.159 [1.152, 1.169] | 1.161 [1.156, 1.168] | agree |
| alanine/r2scan-ri | 7 | 2 | 0.69 [0.68, 0.69] | 0.70 (n=1, no interval) | 0.69 [0.68, 0.69] | 0.70 (n=1, no interval) | 1.605 [1.582, 1.608] | 1.591 | 1.101 [1.097, 1.117] | 1.108 | run / SCF (pass 2 n too small to judge); per iteration (pass 2 n too small to judge); DUSK process wall / occ process wall (pass 2 n too small to judge) |

Seven of the eight cases agree in all three ratios (run/SCF, per iteration, process wall). Flags:

* alanine PBE, 8 threads: the ratio agrees (0.71 [0.70, 0.72] against 0.72 [0.72, 0.76]; the intervals touch), but occ's own SCF time is 1.5 % lower in pass 2 (0.822 [0.820, 0.833] against 0.810 [0.805, 0.813]): intervals disjoint. DUSK's time is the same (0.590 / 0.595).
* alanine r2SCAN, 24 threads: pass 2 has one DUSK run; its ratio 0.70 lies 1 % above the pass-1 interval [0.68, 0.69]. Not judgeable with n = 1.

Caveat on SCF-time against process-wall: DUSK's `run` contains the grid, B-tensor and guess set-up (sections in 4). Whether occ's SCF timer contains its own equivalents is not verified here.
`run / SCF` is therefore the least favourable comparison for DUSK if occ's timer leaves set-up out, and the process-wall ratios the most favourable (they include occ's start-up). The truth is between the two columns.

## 4. Where DUSK's time goes (group b)

Median over the default-convergence runs of group a and the group-b runs (24 threads; the 8-thread rows are in `analyse_overnight.py --section b`; their shares differ by at most 3 points for sucrose and up to 10 points for alanine, e.g. `stored_eri_setup` 25 % at 8 threads, 15 % at 24).
Alanine RI cases pool both passes (n = 14). Sections are exclusive timers of DUSK (`t_*` in the CSV); `xc_blocks` is split by the CPU-time shares of its four stages
(`c_*`). "xc:density" is DUSK's own per-point loops plus an MKL dgemm, "xc:vxc_assembly" DUSK's loops plus an MKL dsyr2k, "xc:ao_values" is BITE's `ao_values`, "xc:libxc" libxc.
Shares are of total time; n and peak memory are in the table (working set; commit in the CSV).

| case | threads | nbf | n | total s | iterations | peak working set GB | peak commit GB | top 5 sections (% of total; xc_blocks split by CPU shares) |
|---|---|---|---|---|---|---|---|---|
| alanine def2-svp b3lyp-ri | 24 | 119 | 14 | 0.76 [0.76, 0.78] | 14 | 0.63 | 1.18 | xc:density 28 %, xc:vxc_assembly 13 %, xc 9 %, ri_k_dgemm 8 %, xc:libxc 7 % |
| alanine def2-svp hf-direct | 24 | 119 | 3 | 1.10 [1.10, 1.12] | 11 | 0.12 | 0.32 | jk_build 94 %, guess 2 %, fock_diag 2 %, untimed 1 %, commutator 0 % |
| alanine def2-svp hf-ri | 24 | 119 | 14 | 0.18 [0.18, 0.18] | 11 | 0.13 | 0.43 | ri_k_dgemm 21 %, guess 14 %, fock_diag 13 %, ri_btensor 13 %, ri_j 10 % |
| alanine def2-svp hf-stored | 24 | 119 | 3 | 0.34 [0.33, 0.34] | 11 | 0.23 | 0.43 | jk_build 64 %, stored_eri_setup 15 %, guess 8 %, fock_diag 7 %, untimed 2 % |
| alanine def2-svp pbe-ri | 24 | 119 | 14 | 0.68 [0.67, 0.68] | 16 | 0.56 | 0.98 | xc:density 36 %, xc:vxc_assembly 16 %, xc 11 %, xc:libxc 6 %, grid_build 6 % |
| alanine def2-svp r2scan-ri | 24 | 119 | 8 | 1.23 [1.23, 1.24] | 15 | 0.56 | 0.97 | xc:density 43 %, xc:vxc_assembly 27 %, xc:libxc 6 %, xc 6 %, grid_build 3 % |
| alanine def2-svp wb97x-ri | 24 | 119 | 3 | 0.76 [0.73, 0.76] | 12 | 0.70 | 1.11 | xc:density 26 %, ri_k_dgemm 13 %, xc:vxc_assembly 11 %, xc 7 %, ri_btensor 6 % |
| sucrose def2-svp b3lyp-ri | 24 | 432 | 7 | 17.16 [17.04, 17.18] | 11 | 4.92 | 5.31 | ri_k_dgemm 27 %, xc:density 19 %, xc:vxc_assembly 16 %, ri_k_dsyrk 13 %, ri_btensor 7 % |
| sucrose def2-svp hf-direct | 24 | 432 | 2 | 70.00 | 10 | 0.32 | 0.55 | jk_build 99 %, fock_diag 0 %, untimed 0 %, commutator 0 %, diis 0 % |
| sucrose def2-svp hf-ri | 24 | 432 | 7 | 8.50 [8.48, 8.52] | 10 | 1.77 | 2.15 | ri_k_dgemm 47 %, ri_k_dsyrk 22 %, ri_btensor 14 %, ri_j 8 %, fock_diag 4 % |
| sucrose def2-svp hf-stored | 24 | 432 | 3 | 20.37 [20.33, 20.44] | 10 | 14.41 | 14.76 | jk_build 70 %, stored_eri_setup 27 %, fock_diag 2 %, untimed 1 %, commutator 1 % |
| sucrose def2-svp pbe-ri | 24 | 432 | 7 | 10.50 [10.45, 10.55] | 12 | 4.58 | 4.97 | xc:density 33 %, xc:vxc_assembly 28 %, ri_btensor 11 %, ri_j 7 %, grid_build 5 % |
| sucrose def2-svp r2scan-ri | 24 | 432 | 7 | 24.74 [24.66, 24.92] | 11 | 4.58 | 4.97 | xc:vxc_assembly 43 %, xc:density 40 %, ri_btensor 5 %, ri_j 3 %, grid_build 2 % |
| sucrose def2-svp wb97x-ri | 24 | 432 | 3 | 26.50 [26.45, 26.67] | 11 | 6.53 | 6.94 | ri_k_dgemm 36 %, ri_k_dsyrk 17 %, xc:density 13 %, ri_btensor 12 %, xc:vxc_assembly 11 % |
| sucrose def2-tzvp hf-ri | 24 | 845 | 3 | 38.50 [37.12, 43.33] | 11 | 5.36 | 6.03 | ri_k_dgemm 47 %, ri_k_dsyrk 23 %, ri_btensor 15 %, ri_j 7 %, fock_diag 4 % |
| sucrose def2-tzvp pbe-ri | 24 | 845 | 3 | 39.44 [37.56, 40.32] | 13 | 10.60 | 11.21 | xc:density 37 %, xc:vxc_assembly 26 %, ri_btensor 17 %, ri_j 8 %, fock_diag 4 % |

Notes. The AO values are cached after the first iteration (default), so BITE's `ao_values` shows only the first fill. XC stages (CPU time summed over threads):

| case | threads | n | xc_blocks wall s | CPU s in the four stages | CPU s / (wall s x threads) | ao_values (BITE) | density (DUSK loops + dgemm) | libxc | Vxc assembly (DUSK loops + dsyr2k) |
|---|---|---|---|---|---|---|---|---|---|
| alanine b3lyp-ri | 24 | 14 | 0.40 | 6.6 | 69 % | 8.0 % | 54.5 % | 12.9 % | 24.6 % |
| alanine pbe-ri | 24 | 14 | 0.42 | 6.8 | 68 % | 7.7 % | 57.7 % | 9.7 % | 24.9 % |
| alanine r2scan-ri | 24 | 8 | 0.97 | 18.2 | 78 % | 3.3 % | 54.5 % | 7.6 % | 34.6 % |
| alanine wb97x-ri | 24 | 3 | 0.35 | 5.7 | 68 % | 9.6 % | 56.2 % | 10.2 % | 24.1 % |
| sucrose b3lyp-ri | 24 | 7 | 6.72 | 132.2 | 82 % | 4.3 % | 49.1 % | 4.7 % | 41.9 % |
| sucrose pbe-ri | 24 | 7 | 6.96 | 135.4 | 81 % | 4.4 % | 50.1 % | 3.1 % | 42.3 % |
| sucrose r2scan-ri | 24 | 7 | 21.28 | 441.7 | 86 % | 1.5 % | 46.7 % | 2.1 % | 49.7 % |
| sucrose wb97x-ri | 24 | 3 | 6.69 | 130.5 | 81 % | 4.2 % | 49.8 % | 3.8 % | 42.2 % |

At 24 threads the four XC stages occupy 68-86 % of the thread-seconds of `xc_blocks` (idle or waiting time is the rest).

### 4.1 Next optimisation targets (measured shares at 24 threads, def2-SVP, % of total time)

| owner | target | sucrose hf-ri | sucrose pbe-ri | sucrose b3lyp-ri | sucrose r2scan-ri | sucrose wb97x-ri | sucrose hf-direct | sucrose hf-stored | alanine hf-ri | alanine pbe-ri |
|---|---|---|---|---|---|---|---|---|---|---|
| DUSK | XC density + Vxc assembly (xc_blocks, DUSK loops + MKL) | 0.0 | 61.3 | 35.8 | 83.0 | 23.2 | 0.0 | 0.0 | 0.0 | 51.1 |
| DUSK | RI-K dgemm + dsyrk (MKL called by DUSK) | 68.9 | 0.0 | 39.9 | 0.0 | 52.3 | 0.0 | 0.0 | 28.3 | 0.0 |
| DUSK | grid_build | 0.0 | 5.3 | 3.0 | 2.3 | 1.9 | 0.0 | 0.0 | 0.0 | 5.8 |
| DUSK | RI-J (ri_j) | 7.7 | 7.2 | 4.1 | 2.8 | 2.6 | 0.0 | 0.0 | 10.0 | 4.0 |
| DUSK | fock_diag | 4.1 | 4.0 | 2.2 | 1.6 | 1.4 | 0.4 | 1.6 | 13.4 | 4.8 |
| DUSK | guess | 0.3 | 0.3 | 0.2 | 0.1 | 0.2 | 0.0 | 0.2 | 14.3 | 3.9 |
| DUSK | xc, xc_alloc, xc_setup, xc_reduce, xc_response | 0.0 | 2.0 | 1.1 | 0.9 | 0.7 | 0.0 | 0.0 | 0.0 | 12.1 |
| DUSK | stored-ERI contraction (jk_build, stored) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 69.9 | 0.0 | 0.0 |
| DUSK | commutator + diis + ri_k, ri_k_factor | 3.4 | 1.9 | 2.1 | 0.7 | 2.2 | 0.2 | 0.7 | 11.5 | 1.8 |
| DUSK | untimed | 1.3 | 1.1 | 0.7 | 0.4 | 0.5 | 0.1 | 0.5 | 3.7 | 1.1 |
| BITE | direct build_jk (jk_build, direct) | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 99.2 | 0.0 | 0.0 | 0.0 |
| BITE | stored_eri_setup | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 0.0 | 27.0 | 0.0 | 0.0 |
| BITE | B-tensor set-up (ri_btensor) | 13.7 | 11.2 | 6.8 | 4.8 | 12.4 | 0.0 | 0.0 | 12.9 | 3.4 |
| BITE | ao_values (share of xc_blocks) | 0.0 | 2.9 | 1.7 | 1.3 | 1.1 | 0.0 | 0.0 | 0.0 | 4.7 |
| BITE | ri_fitter + one_electron | 0.7 | 0.6 | 0.4 | 0.3 | 0.5 | 0.0 | 0.0 | 5.2 | 1.2 |
| libxc | libxc (share of xc_blocks) | 0.0 | 2.1 | 1.8 | 1.8 | 0.9 | 0.0 | 0.0 | 0.0 | 6.0 |

Ranked from these shares. DUSK's own code:

1. RI-K `dgemm` + `dsyrk` (MKL called from DUSK): 69 % of sucrose HF-RI, 52 % wB97X, 40 % B3LYP, 28 % alanine HF; 70 % for def2-TZVP HF-RI (845 functions, 24 threads, n = 3).
2. XC density + Vxc assembly (DUSK loops around MKL): 83 % of r2SCAN, 61 % of PBE, 36 % of B3LYP on sucrose, 51 % of alanine PBE; the two stages are 33 / 28 % of the PBE run and use about half and 41-50 % of the CPU time of `xc_blocks`.
3. Small-molecule overhead at many threads: alanine HF-RI at 24 threads spends 14 % in `guess`, 13 % in `fock_diag` and 11 % in commutator, DIIS and RI-K bookkeeping; `fock_diag` rises from 0.12 s (8-16 threads) to 0.46 s (32) on sucrose.
4. `ri_j`: 7-8 % of sucrose HF/PBE, speeds up only 1.4x from 1 to 8 threads (section 5).
5. `grid_build`: 5 % of sucrose PBE, 6 % of alanine PBE (3 s at 1 thread, 0.5 s at 16).

BITE's functions:

1. Direct `build_jk`: 99 % of HF direct on sucrose (70 s against 8.5 s for RI-JK, 24 threads); 94-97 % on alanine.
2. `stored_eri_setup`: 27 % of HF stored on sucrose (5.5 s of 20.4 s; 14.4 GB peak).
3. B-tensor set-up (`ri_btensor`): 14 % of HF-RI, 11 % of PBE, 12 % of wB97X, 17 % of def2-TZVP PBE (n = 3); scales 5.8x from 1 to 8 threads, 1.1x beyond.
4. `ao_values`: 3 % of sucrose PBE and 5 % of alanine PBE with the cache; without the cache the total is 13 % (sucrose) and 24 % (alanine) longer (section 6), so it matters where the cache does not fit.
5. `one_electron` + `ri_fitter`: below 1 % on sucrose, 5 % on alanine HF.

libxc: 2 % (sucrose) to 6 % (alanine PBE).

## 5. Thread scaling (group c, sucrose def2-SVP)

Interleaved over thread counts, n = 3 per cell (HF direct starts at 4 threads: one thread would take about 9 minutes per run). Efficiency = speed-up x t_min / t, with the speed-up
formed per round. Interval for n = 3 is about min to max.

total time s [95 %], n = 3 per cell (n = 3 gives an interval that is little more than min to max); eff = parallel efficiency relative to the smallest thread count of the method (1; HF direct: 4)

| threads | hf-ri | pbe-ri | b3lyp-ri | hf-direct |
|---|---|---|---|---|
| 1 | 31.40 [31.32, 31.41], eff 1.00 | 39.01 [38.97, 39.04], eff 1.00 | 63.47 [63.31, 63.52], eff 1.00 | - |
| 2 | 17.55 [17.53, 17.67], eff 0.89 | 21.45 [21.34, 21.52], eff 0.91 | 36.22 [35.88, 36.28], eff 0.88 | - |
| 4 | 11.35 [11.30, 11.45], eff 0.69 | 13.94 [13.82, 13.98], eff 0.70 | 23.02 [22.90, 23.09], eff 0.69 | 113.50 [113.34, 115.05], eff 1.00 |
| 8 | 8.24 [8.22, 8.61], eff 0.48 | 10.09 [10.06, 10.11], eff 0.48 | 16.84 [16.79, 16.86], eff 0.47 | 78.46 [78.19, 78.66], eff 0.72 |
| 12 | 7.80 [7.79, 7.85], eff 0.33 | 9.54 [9.50, 9.57], eff 0.34 | 15.94 [15.92, 17.04], eff 0.33 | 71.60 [71.48, 72.83], eff 0.53 |
| 16 | 7.76 [7.72, 7.76], eff 0.25 | 9.55 [9.53, 9.73], eff 0.26 | 15.76 [15.72, 15.80], eff 0.25 | 69.27 [69.04, 72.63], eff 0.41 |
| 24 | 8.48 [8.42, 8.53], eff 0.15 | 10.42 [10.38, 10.50], eff 0.16 | 17.33 [16.96, 17.33], eff 0.15 | 71.60 [69.98, 71.74], eff 0.27 |
| 32 | 8.81 [8.80, 8.81], eff 0.11 | 10.96 [10.88, 10.97], eff 0.11 | 17.78 [17.68, 17.80], eff 0.11 | 71.29 [70.23, 71.68], eff 0.20 |

section times in s (median of 3); x = ratio of the two thread counts (above 1 = faster with more threads)

| method | section | t_min | t=8 | t=12 | t=16 | t=24 | t=32 | t_min -> 8 (x) | 8 -> 16 (x) | 8 -> 32 (x) |
|---|---|---|---|---|---|---|---|---|---|---|
| hf-ri | ri_k_dgemm | 14.87 | 3.74 | 3.54 | 3.67 | 3.96 | 4.12 | 4.0 | 1.02 | 0.91 |
| hf-ri | ri_k_dsyrk | 7.62 | 2.13 | 1.98 | 1.77 | 1.85 | 1.88 | 3.6 | 1.21 | 1.14 |
| hf-ri | ri_btensor | 7.24 | 1.24 | 1.15 | 1.14 | 1.16 | 1.18 | 5.8 | 1.09 | 1.05 |
| hf-ri | ri_j | 0.97 | 0.67 | 0.65 | 0.65 | 0.65 | 0.64 | 1.4 | 1.04 | 1.05 |
| hf-ri | fock_diag | 0.19 | 0.12 | 0.12 | 0.14 | 0.36 | 0.46 | 1.5 | 0.91 | 0.27 |
| pbe-ri | xc_blocks | 26.54 | 6.79 | 6.41 | 6.45 | 6.91 | 7.27 | 3.9 | 1.05 | 0.93 |
| pbe-ri | ri_btensor | 7.34 | 1.26 | 1.15 | 1.14 | 1.18 | 1.17 | 5.8 | 1.10 | 1.08 |
| pbe-ri | grid_build | 3.17 | 0.58 | 0.52 | 0.49 | 0.53 | 0.55 | 5.5 | 1.18 | 1.06 |
| pbe-ri | ri_j | 1.14 | 0.80 | 0.76 | 0.75 | 0.76 | 0.75 | 1.4 | 1.07 | 1.06 |
| pbe-ri | fock_diag | 0.22 | 0.16 | 0.16 | 0.17 | 0.43 | 0.54 | 1.4 | 0.95 | 0.29 |
| b3lyp-ri | xc_blocks | 25.36 | 6.54 | 6.26 | 6.32 | 6.72 | 7.00 | 3.9 | 1.03 | 0.93 |
| b3lyp-ri | ri_k_dgemm | 16.87 | 4.45 | 4.19 | 4.24 | 4.65 | 4.87 | 3.8 | 1.05 | 0.91 |
| b3lyp-ri | ri_k_dsyrk | 8.74 | 2.63 | 2.37 | 2.09 | 2.21 | 2.21 | 3.3 | 1.26 | 1.19 |
| b3lyp-ri | ri_btensor | 7.30 | 1.25 | 1.16 | 1.14 | 1.16 | 1.18 | 5.8 | 1.10 | 1.06 |
| b3lyp-ri | grid_build | 3.18 | 0.55 | 0.53 | 0.50 | 0.56 | 0.54 | 5.8 | 1.11 | 1.01 |
| b3lyp-ri | fock_diag | 0.21 | 0.14 | 0.15 | 0.15 | 0.38 | 0.49 | 1.5 | 0.92 | 0.29 |
| hf-direct | jk_build | 113.15 | 78.12 | 71.26 | 68.91 | 71.00 | 70.61 | 1.4 | 1.13 | 1.11 |

What stops scaling:

* Up to 4 threads efficiency is 0.69-0.70 for the RI methods; at 8 threads 0.47-0.48 (speed-up 3.8x). The big sections `ri_k_dgemm` (3.8-4.0x at 8 threads), `xc_blocks` (3.9x) and `ri_k_dsyrk` (3.3-3.6x)
  scale about as the whole; `ri_btensor` and `grid_build` scale best (5.5-5.8x), `ri_j` hardly (1.4x) and is then a fixed 0.65-0.80 s.
* Beyond 8 threads: 12 and 16 threads gain 5-6 % for the RI methods (HF-RI 8.24 [8.22, 8.61] s at 8, 7.76 [7.72, 7.76] s at 16; PBE 10.09 to 9.55; B3LYP 16.84 to 15.76) and 12 % for HF direct (78.5 to 69.3 s).
  24 and 32 threads are slower than 16 for the RI methods: HF-RI 8.48 [8.42, 8.53] and 8.81 [8.80, 8.81] s (HF direct: 12 to 32 threads are no difference, intervals overlap). `ri_k_dgemm` and `xc_blocks` are 0.91-0.93x as fast at 32 as at 8, `fock_diag` grows (section 4),
  `ri_k_dsyrk`, `ri_btensor`, `grid_build` stay flat or gain. 16 threads fill the 8 P-cores with both hyper-threads; 24 and 32 add E-cores. No affinity was set, so how threads were placed is not known.
* With n = 7 in group a: DUSK 24 threads against 8 threads, time ratio 1.04 [1.03, 1.04] (sucrose HF-RI), 1.06 [1.04, 1.06] (PBE), 1.01 [1.00, 1.03] (B3LYP); 32 threads 1.08 [1.06, 1.09] (HF-RI);
  alanine HF-RI 1.41 [1.37, 1.46], PBE 1.03 [1.02, 1.04], B3LYP 1.07 [1.05, 1.10].
* occ shows the same plateau, measured at 8, 24 (and 32) threads only (not at 1-4 or 12-16): 24 against 8 threads, occ SCF time ratio: sucrose HF 1.03 [1.02, 1.03], PBE 0.95 [0.94, 0.96], B3LYP 0.98 [0.97, 0.99];
  32 threads HF 1.03 [1.02, 1.04]; alanine HF 1.03 [1.01, 1.05], PBE 0.99 [0.96, 1.02] (no difference), B3LYP 0.98 [0.97, 1.00]. So occ also gains nothing beyond 8 threads (within -5 % to +3 %), and its single-thread scaling was not measured.

Practical optimum for DUSK on this machine: 12 threads for all four methods (HF-RI 7.80, PBE 9.54, B3LYP 15.94, HF direct 71.6 s: within 1-3.5 % of the fastest measured count, which was 16 for three methods and 12 for PBE);
8 threads reach 94-95 % (RI) or 88 % (HF direct) of the fastest speed and are the choice if cores are shared. More than 16 threads should not be used. For molecules of alanine size (0.1-1 s), use 8 or fewer: scaling was measured only at 8 and 24 there, 24 is slower.

## 6. Option effects (group d, 24 threads)

Interleaved A/B, first arm is the reference; ratio = arm / reference of total time and of time per iteration. Group d ran in pass 1 only: n = 3 for alanine and some sucrose blocks, n = 2 elsewhere (marked "no interval").

| block | arm | n | total s | iterations | total ratio | s/iter ratio | peak GB | max abs E difference to reference (Eh) |
|---|---|---|---|---|---|---|---|---|
| aocache/alanine/pbe-ri | cache-on | 3 | 0.70 [0.70, 0.72] | 16 | (reference) | (reference) | 0.56 | - |
| aocache/alanine/pbe-ri | cache-off | 3 | 0.86 [0.86, 0.92] | 16 | 1.24 [1.20, 1.31] | 1.24 [1.20, 1.31] | 0.19 | 0.0e+00 |
| aocache/sucrose/pbe-ri | cache-on | 3 | 11.42 [11.27, 11.50] | 12 | (reference) | (reference) | 4.59 | - |
| aocache/sucrose/pbe-ri | cache-off | 3 | 13.03 [12.83, 13.10] | 12 | 1.13 [1.12, 1.16] | 1.13 [1.12, 1.16] | 1.79 | 0.0e+00 |
| grid/sucrose/pbe-ri | grid2 | 3 | 7.43 [6.90, 7.54] | 12 | (reference) | (reference) | 3.33 | - |
| grid/sucrose/pbe-ri | grid3 | 3 | 10.53 [10.50, 10.74] | 12 | 1.44 [1.40, 1.52] | 1.45 [1.40, 1.52] | 4.59 | 3.9e-05 |
| grid/sucrose/pbe-ri | grid4 | 3 | 17.41 [17.37, 17.69] | 12 | 2.38 [2.30, 2.53] | 2.38 [2.31, 2.53] | 7.36 | 3.0e-05 |
| guess/alanine/pbe-ri | sad | 3 | 0.70 [0.68, 0.78] | 16 | (reference) | (reference) | 0.56 | - |
| guess/alanine/pbe-ri | core | 3 | 6.37 [6.36, 6.42] | 14 | 9.12 [8.13, 9.45] | 10.45 [9.31, 10.83] | 0.57 | 1.1e-11 |
| guess/alanine/pbe-ri | small | 3 | 0.93 [0.85, 0.94] | 16 | 1.33 [1.08, 1.38] | 1.33 [1.08, 1.38] | 0.57 | 6.7e-12 |
| guess/sucrose/hf-ri | sad | 2 | 8.51 | 10 | (reference) | (reference) | 1.77 | - |
| guess/sucrose/hf-ri | core | 2 | 223.67 | 29 | 26.29 (n=2, no interval) | 9.08 (n=2, no interval) | 1.79 | 4.0e-10 |
| guess/sucrose/hf-ri | small | 2 | 9.25 | 10 | 1.09 (n=2, no interval) | 1.09 (n=2, no interval) | 1.77 | 8.9e-11 |
| incremental/alanine/hf-direct | incr-on | 3 | 1.11 [1.11, 1.12] | 11 | (reference) | (reference) | 0.12 | - |
| incremental/alanine/hf-direct | incr-off | 3 | 1.18 [1.17, 1.19] | 11 | 1.06 [1.05, 1.07] | 1.06 [1.05, 1.07] | 0.12 | 1.2e-11 |
| incremental/sucrose/hf-direct | incr-on | 2 | 71.06 | 10 | (reference) | (reference) | 0.29 | - |
| incremental/sucrose/hf-direct | incr-off | 2 | 87.79 | 10 | 1.24 (n=2, no interval) | 1.24 (n=2, no interval) | 0.30 | 2.0e-10 |
| secondorder/sucrose/hf-ri | so-auto | 2 | 8.55 | 10 | (reference) | (reference) | 1.77 | - |
| secondorder/sucrose/hf-ri | so-off | 2 | 8.48 | 10 | 0.99 (n=2, no interval) | 0.99 (n=2, no interval) | 1.77 | 0.0e+00 |
| secondorder/sucrose/hf-ri | so-on | 2 | 78.23 | 6 | 9.15 (n=2, no interval) | 15.26 (n=2, no interval) | 1.79 | 3.3e-10 |
| secondorder/sucrose/pbe-ri | so-auto | 2 | 10.41 | 12 | (reference) | (reference) | 4.59 | - |
| secondorder/sucrose/pbe-ri | so-off | 2 | 10.44 | 12 | 1.00 (n=2, no interval) | 1.00 (n=2, no interval) | 4.59 | 0.0e+00 |
| secondorder/sucrose/pbe-ri | so-on | 2 | 67.75 | 6 | 6.51 (n=2, no interval) | 13.02 (n=2, no interval) | 4.61 | 1.2e-10 |
| uhf/sucrose/hf-ri | rhf | 3 | 9.30 [9.21, 9.30] | 10 | (reference) | (reference) | 1.77 | - |
| uhf/sucrose/hf-ri | uhf | 3 | 16.29 [16.22, 16.33] | 10 | 1.76 [1.75, 1.76] | 1.76 [1.75, 1.76] | 2.03 | 1.9e-11 |

* No difference: none of the n >= 3 comparisons. The n = 2 pairs SecondOrder auto against off (0.99 HF-RI, 1.00 PBE, identical iterations and energies) have no interval: not distinguishable from 1 in this data, but not proven equal.
* AO cache off: 24 % [20, 31] slower for alanine PBE, 13 % [12, 16] for sucrose PBE, for 0.34x (alanine) and 0.39x (sucrose) of the memory; energy identical.
* Grid level 2 / 3 / 4 (sucrose PBE): 1 / 1.44 [1.40, 1.52] / 2.38 [2.30, 2.53]; level 3 is 3.9e-5 Eh and level 4 3.0e-5 Eh from level 2.
* Incremental Fock (HF direct): off costs 6 % [5, 7] on alanine; 24 % on sucrose (n = 2, no interval); energies equal to 2e-10.
* SecondOrder forced on: 9.2x (HF-RI) and 6.5x (PBE) the time of auto, with 6 against 10-12 iterations (n = 2). Auto matched off in time, iterations and energy in both cases.
* Guess: core against SAD is 9.1x [8.1, 9.5] on alanine PBE (14 against 16 iterations) and 26x on sucrose HF-RI (29 against 10 iterations, n = 2); the small-basis guess 1.33x [1.08, 1.38] (alanine PBE, n = 3), 1.09x (sucrose HF-RI, n = 2): SAD is the best of the three.
* UHF instead of RHF for the closed-shell sucrose HF-RI: 1.76 [1.75, 1.76] times as long, same iterations, same energy to 2e-11 Eh, 2.03 against 1.77 GB.

## 7. Size scaling (group e, polyglycines, 24 threads)

n = 2 per size (the warm-up and one more run), so the intervals of the fits only reproduce the spread of two runs and say nothing about model error; the local exponents show the curvature.

**gly/hf-ri**

| nbf | atoms | n | total s | iterations | s/iter | local exponent of s/iter from the previous size | peak GB |
|---|---|---|---|---|---|---|---|
| 379 | 38 | 2 | 5.0 | 12 | 0.42 | - | 1.4 |
| 592 | 59 | 2 | 22.6 | 12 | 1.88 | 3.37 | 2.5 |
| 805 | 80 | 2 | 64.2 | 12 | 5.35 | 3.40 | 4.1 |
| 1089 | 108 | 2 | 190.5 | 12 | 15.87 | 3.60 | 7.2 |

fitted exponents against nbf (log-log slope through per-size medians; interval resamples the runs within a size, n = 2 per size):

| quantity | exponent [95 %] | sizes |
|---|---|---|
| total time | 3.43 [3.42, 3.44] | 4 |
| time per iteration | 3.43 [3.43, 3.44] | 4 |
| peak working set | 1.58 [1.58, 1.58] | 4 |
| section ri_btensor | 3.55 [3.54, 3.57] | 4 |
| section ri_k_dgemm | 3.20 [3.19, 3.21] | 4 |
| section ri_k_dsyrk | 4.11 [4.10, 4.12] | 4 |

**gly/pbe-ri**

| nbf | atoms | n | total s | iterations | s/iter | local exponent of s/iter from the previous size | peak GB |
|---|---|---|---|---|---|---|---|
| 379 | 38 | 2 | 4.6 | 13 | 0.35 | - | 2.7 |
| 592 | 59 | 2 | 12.0 | 14 | 0.86 | 1.99 | 5.0 |
| 805 | 80 | 2 | 25.2 | 15 | 1.68 | 2.19 | 7.8 |

fitted exponents against nbf (log-log slope through per-size medians; interval resamples the runs within a size, n = 2 per size):

| quantity | exponent [95 %] | sizes |
|---|---|---|
| total time | 2.25 [2.25, 2.26] | 3 |
| time per iteration | 2.06 [2.06, 2.07] | 3 |
| peak working set | 1.41 [1.41, 1.41] | 3 |
| section ri_btensor | 3.67 [3.64, 3.69] | 3 |
| section grid_build | 2.81 [2.74, 2.87] | 3 |
| section ri_j | 2.29 [2.28, 2.29] | 3 |
| section xc_blocks | 1.49 [1.48, 1.49] | 3 |
| section fock_diag | 2.22 [2.20, 2.24] | 3 |

HF RI-JK grows with about nbf^3.4 per iteration and nbf^1.6 in memory (7.2 GB at 1089 functions); the local exponent rises from 3.4 to 3.6, so it is not a pure power law; `ri_k_dsyrk` fits 4.1 and `ri_btensor` 3.6,
`ri_k_dgemm` 3.2. PBE RI-J grows more slowly (2.06 per iteration, 2.25 total, because the iteration count grows 13 to 15), with `xc_blocks` at 1.49 and `ri_btensor` at 3.67: the B tensor grows fastest.
gly15 (1089 functions) ran for HF only; PBE was run to gly11 (805 functions) by design.

## 8. Not measured

* ECP cases (HI, CH3I, I2): `dusk_bench` never calls `SCF::set_ecp`; needs a change in `bench\bench_scf.cpp` plus an occ run per case.
* gly15 against occ, and any occ timing of group e: the driver left occ out (the estimated occ time exceeded 10 minutes).
* def2-TZVP against occ (DFT or HF): only DUSK ran (sucrose def2-TZVP HF-RI 38.5 [37.1, 43.3] s, PBE-RI 39.4 [37.6, 40.3] s, n = 3). Needs occ arms for these blocks.
* Exact-integral comparison: DUSK's HF direct and stored were timed (sucrose 70 s and 20 s at 24 threads), occ's exact four-centre path exists only through the MP2 trick, which hangs in `exit()`: no occ number. Needs a kill-after-SCF occ arm and a timing from its log.
* occ at 1, 2, 4, 12, 16 threads, occ r2SCAN at 8 threads, occ for open-shell cases, wB97X against occ, sucrose r2SCAN pass 2.
* An idle machine. Background load was 8-11 % (median per run, up to 21 %), no core pinning, Balanced power plan. An idle, pinned run would narrow no interval here but could move the ratios by a few percent, and could change the thread-scaling beyond 8.
* Group d and e have n = 2-3: more rounds are needed for intervals on the SecondOrder, guess and incremental comparisons and for the size exponents; gly15 PBE was not run.
* What is inside occ's SCF time, and whether the two programs count iterations alike (section 3.3).
* BITE's internals (only the sections seen from DUSK are timed).
