# DUSK change log

Newest first. One entry per change that a user of the library or of the NoSpherA2 coupling would notice, with the test that
covers it. Commits and branches in brackets.

## 2026-11-27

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
