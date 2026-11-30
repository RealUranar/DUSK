# TODO

Postponed work with a date and an owner. Longer-term open work is the list in `docs/HANDOVER.md`.

## CI on GitHub (postponed by Lukas on 2026-11-28, planned for Monday 2026-11-30)

State: `.github/workflows/ci.yml` (Windows, Linux, macOS; fast tests; toolchain, BITE and object files cached)
is written and has never run. Its triggers are reduced to the manual one so that nothing fails meanwhile.

1. Create the secret `BITE_DEPLOY_KEY` (BITE is private; needs admin rights on both repositories), in PowerShell:

       ssh-keygen -t ed25519 -N "" -C "dusk-ci" -f $env:TEMP\bite_deploy
       gh repo deploy-key add $env:TEMP\bite_deploy.pub --repo RealUranar/BITE --title dusk-ci
       Get-Content -Raw $env:TEMP\bite_deploy | gh secret set BITE_DEPLOY_KEY --repo RealUranar/DUSK
       Remove-Item $env:TEMP\bite_deploy, $env:TEMP\bite_deploy.pub

2. Put the `push` (main) and `pull_request` triggers back into `ci.yml` (the manual trigger alone only works
   once the file is on `main`) and let the three jobs run on a pull request.
3. Expect fixes on the first runs. Never executed so far: the `toolchain` and `bite` steps of `tools/build.sh`
   from scratch, the whole Windows job (Git Bash inside the Visual Studio environment, ccache with clang-cl),
   everything on macOS. Check the cache sizes against GitHub's 10 GB per repository (static MKL is large).
4. `BITE_REF` in `ci.yml` pins the BITE commit (now `eb8e903`); read BITE's `docs/breaking-changes.md` before
   moving it.

## macOS with Accelerate (wish of Lukas, 2026-11-28; goes with the CI work, macOS is only tested there)

First build on 2026-11-30 on the AKL Mac (M2, Apple clang 21, Accelerate, Homebrew libomp, BITE 0265d29): 0
warnings, 14/14 at 4 threads, no change needed (`docs/HANDOVER.md`, "Building on a fresh machine"). Still
untested: the macOS branch of `tools/build.sh` (micromamba toolchain), which is what the CI job runs.

- Done and tested on Linux and Windows: DUSK no longer uses LAPACKE (Accelerate has none). The three LAPACK
  routines go through the Fortran symbols in `src/core/blas.hpp` (`syevd`, `gelss`, `gesv`, row-major in and
  out), the same code for MKL, OpenBLAS and Accelerate.
- Written, untested: `tools/build.sh` builds BITE with `-DBITE_BLAS=ACCELERATE` on macOS, `CMakeLists.txt`
  accepts it (`DUSK_BLAS_ACCELERATE`, `ACCELERATE_NEW_LAPACK`, the framework), `blas.hpp` includes
  `<Accelerate/Accelerate.h>`, OpenBLAS is out of `tools/env/llvm-osx-arm64.yaml`. OpenMP stays the compiler's.
- Open: the two thread-count setters do nothing with Accelerate, so BLAS calls inside OpenMP regions may
  oversubscribe. Look at it with the first macOS timing.
- Fallback if Accelerate fails: BITE with `BITE_BLAS=NONE` plus conda-forge's OpenBLAS still works in
  `CMakeLists.txt` (14/14 on Linux).

## What NoSpherA2 needs when occ goes (asked by the NoSpherA2 session on 2026-11-30; Lukas: basic versions first, speed later)

NoSpherA2 (branch `dusk-bite`) takes DUSK and BITE as git submodules and removes occ. The CMake side is done
(`docs/HANDOVER.md`, "As a subproject"). Features, in the order they are taken; "basic" means correct on small
molecules, tested, no tuning:

1. MP2 on a DUSK RHF/UHF: energy, unrelaxed and relaxed one-particle density. Brings the MO integral layer the
   next items use. In work since 2026-11-30.
2. CCSD energy and unrelaxed density, then (T); MP3, MP4(SDQ), MP4 densities. After 1.
3. The SCF settings of the XCW input without a DUSK equivalent (damp, shift, diis_damping, diis_shift,
   slow_conv, fast_conv, hessian_df_basis). Needs the meaning of each from the NoSpherA2 side.
4. EEQ charges, CE-model polarisation energy, D4 dispersion. Waits for Lukas: these need parameter tables (EEQ:
   four numbers per element; D4: the reference C6 data). occ is GPL-3, dftd4 LGPL-3, DUSK has no licence yet:
   where the tables may be taken from is his decision. No code is copied from occ; it is the numerical reference.
5. Local (cluster-in-molecule) CCSD: not in the basic round.
6. Optional, later: a reader for occ-style .toml input; exceptions inside OpenMP regions; `set_basis_directory`
   racing with `load_basis` (open work item 7 in the handover).

References for 1 and 2: pyscf on the cluster (`~/source/dusk-pyscf/env`; MP2, CCSD and CCSD(T) densities) and
finite differences of the energy in an electric field for the relaxed density. Tolerances are set before the
numbers are seen.

## DFT grid for heavy elements (from NoSpherA2 PR 256, noted 2026-11-30; nothing measured in DUSK)

Details and source: open work item 12 in `docs/HANDOVER.md`.

1. Measure: energy of grid level 3 against level 5 for an all-electron Fe, Rh or Hg case next to a light
   molecule. `make_grid` (`src/dft/grid.cpp` 236) treats every element from Na on alike. Only if the heavy case
   is clearly worse: try Florian's per-row increments of radial shells and Lebedev orders.
2. Weight cutoff `wt[k] < 1e-15` (`grid.cpp` 291): estimated to drop about 4e-6 Eh of core density for Hg at
   level 5 (4e-7 Rh, 4e-8 Fe; below 1e-9 at level 3). Check the electron count of a heavy atom at level 5 with
   the cutoff on and off; if it shows, divide the cutoff by max(1, Z^3).
3. `dusk-xcw`: NoSpherA2 moves to the static CRT (/MT) on Windows with that PR; a separately built /MD DUSK or
   BITE will not link into it.

## Decision on `nosphera2-solver` (open since 2026-11-29)

Not merged. Its default `soscf = true` costs 17 to 31 % SCF time for PBE and B3LYP (`docs/performance-cluster.md`).
Direction given by Lukas on 2026-11-29: keep it in, with the slower solver behind an optional keyword. To do:
merge into `main` with `soscf = false` as the default (`Options::soscf` exists), adjust the tests that pin the
iteration counts of the new default, 14/14 on the cluster and on Windows. The review is the local file
`docs/review-nosphera2-solver.md` (not committed: it should not reach GitHub without Lukas's word).

## Benchmarks on the cluster (first runs 2026-11-28 and 29: `docs/performance-cluster.md`)

Still open: larger molecules (gly15), the `stored` and `direct` modes, the OpenBLAS build, the comparison with occ
(no NoSpherA2 binary on the cluster), and the 1 to 2 % that `nosphera2-solver` with `soscf` off lost on sucrose
on one node and not on the other. RI-K on BITE's `half_transform_pairs` (open work item 2 in `docs/HANDOVER.md`) was tried on 2026-11-29 against
BITE 808ff6a and needs 4.5 to 5.2 times the SCF time of the present direct path (`docs/performance-cluster.md`, section 4;
local branch `rik-pairs`, not merged). Lukas asked BITE on 2026-11-29 to delete that function: remove the branch. The Q-range `b_tensor_pairs` saves memory only.
The Windows install of BITE is still the old one; DUSK passes 14/14 against 808ff6a on Linux.

Do not delete or change `~/source/dusk-linux/llvm` and `~/source/dusk-linux/env` on AKL007: BITE's Linux build
(`~/source/bite-linux`) uses them too.

The bench programs build on Linux (`~/source/dusk-linux` on AKL007, see `docs/HANDOVER.md`), but the driver
`bench/run_bench.py` is Windows-only (ctypes on kernel32, the path of the occ reference executable).
