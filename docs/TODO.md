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

Now: on macOS BITE is built with `BITE_BLAS=NONE` and DUSK links conda-forge's OpenBLAS (that configuration
passes 14/14 on Linux; macOS itself was never built). Wanted: Apple's Accelerate instead.

- `tools/build.sh`: `-DBITE_BLAS=ACCELERATE` for macOS; drop `openblas` / `libopenblas` from
  `tools/env/llvm-osx-arm64.yaml`. OpenMP stays the compiler's (`BITE_OPENMP=SYSTEM`, llvm-openmp).
- `CMakeLists.txt`: accept `bite_BLAS` = `ACCELERATE` (bite::bite then carries the framework and
  `ACCELERATE_NEW_LAPACK`) and define a macro for `src/core/blas.hpp`.
- `src/core/blas.hpp`: third branch with `<Accelerate/Accelerate.h>`. cblas is there; LAPACKE is not. The four
  LAPACKE calls need the Fortran interface (column-major): `dsyevd` and `dgelss` in `src/core/linalg.cpp`,
  `dgesv` in `src/scf/trah.cpp`, `dsyev` in `tests/smoke.cpp`. The thread-count setters become no-ops.
- The Fortran-interface path can be compiled and tested on Linux against OpenBLAS before the macOS job exists.

## Benchmarks on the cluster (allowed by Lukas, 2026-11-28: Slurm, exclusive node; not started)

The bench programs build on Linux (`~/source/dusk-linux` on AKL007, see `docs/HANDOVER.md`), but the driver
`bench/run_bench.py` is Windows-only (ctypes on kernel32, the path of the occ reference executable).
