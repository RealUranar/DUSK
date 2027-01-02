# Why is DUSK fast?

There is no single trick. Most of the gain comes from one rule: **compute roughly while the result is still wrong, and exactly only once, at the end.** The energy is that of the exact settings, not of the rough ones.

Most of the basic ideas are not ours. Density fitting, exchange on a grid (COSX) and coarse grids first are known from the literature and from other programs, ORCA above all. DUSK combines them more strictly and shares more work between the steps.

## How fast

Whole run with def2-SVP, 8 threads on an Intel i7-13700, against ORCA 7 with its normal settings. 198 atoms: mean of 2 to 3 runs for DUSK, 476 atoms: one run.

| | DUSK | ORCA 7 |
|---|---|---|
| 198 atoms, PBE | 48 s | 93 s |
| 198 atoms, B3LYP | 131 s | 205 s |
| 198 atoms, wB97X | 134 s | 278 s |
| 476 atoms, HF | 1094 s | 1752 s |
| 476 atoms, B3LYP | 1102 s | 1404 s |

Speed alone says little. In the same tests DUSK's energies and electron densities are, for most molecules, closer to a strict ORCA calculation than those of ORCA's normal settings are.

## Less work in each step

1. **Rough first, exact once.** An SCF takes about ten steps. The early ones use small grids and numbers with 7 instead of 16 digits. Shortly before the end DUSK computes once on the final grid. Later steps only add the small change since then.
2. **Keep what does not change.** The part of the exchange that depends only on the structure is stored in compressed form and read again. For 100 atoms, a rough step of the exchange then takes 0.2 instead of 1.1 s, if the memory is large enough.
3. **Only the electrons that are there.** With density fitting, exchange in large molecules comes from the occupied orbitals alone, not from all orbitals. The empty ones are needed once, at the end.
4. **Far away is simple.** Distant parts of a molecule see each other as a few multipoles instead of millions of integrals. For 198 atoms with PBE this part fell from 52 to 18 s.
5. **Both ranges in one pass.** Functionals such as wB97X need short-range and long-range exchange. DUSK computes both together, so they cost little more than B3LYP. Before, 45 atoms took 77 s, now 12 s.
6. **Nothing that the functional does not need.** PBE has no exact exchange, so DUSK skips every preparation for it.

## Fewer steps

7. **It learns from a cheap model.** Near the end DUSK estimates from a simple model in which direction the orbitals have to turn, and corrects the model with every step. Difficult molecules gain most: a distorted iron complex took 6 instead of 32 s.
8. **The expensive method only when needed.** The safe but slow second-order solver starts only when the fast one gets stuck.
9. **A cheap start.** The starting density comes from single atoms and is treated roughly, because it is wrong anyway.

## Better use of the computer

10. **One program, shared memory.** All threads work on the same data. ORCA starts separate processes that have to exchange theirs. What this brings we have not measured on its own; it is one reason why small molecules, which take a second or less, gain so much.
11. **Integrals of its own.** The library BITE was written for these tasks and for the vector units of today's processors. It chooses the fastest version when the program starts.
12. **Data in the order the processor reads it.** Large tables are handled in blocks that fit its fast memory.

## Where DUSK is not faster

- **Below about 100 atoms** density fitting is faster than COSX: for 24 atoms HF/def2-TZVP 3 instead of 7 s. In `dusk_cli`, `aux_basis` alone gives you that.
- **The lead shrinks for very large molecules**, for B3LYP with 476 atoms to a factor of 1.3. There the exchange on the final grid takes most of the time.
- **Too little memory** costs time, because less can be kept. Set `memory_mb` to what you can spare.
- **Not compared:** graphics cards, more than 16 processor cores with ORCA 7, and other programs than ORCA for large molecules.

## Check it yourself

Compare programs only with the same functional, basis set, number of cores and, above all, a similar error. [Coming from ORCA](15-coming-from-orca.md) has the settings that correspond to each other.

Details and all measurements: [performance](../performance.md), [exchange on a grid](../cosx.md).

---
[Contents](README.md)
