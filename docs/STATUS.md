# molscf status (resume point for the coordinating session)

Plan: `C:\Users\Lukas\.claude\plans\pasted-content-id-92e3-i-want-enchanted-pelican.md`
Rules: every integral comes from libgtoint (session "libgtoint", `D:\Claude_Integration`); stop at 85 % weekly usage;
local commits per verified milestone, staged by name, no push.

## Steps

| Step | State | Notes |
|---|---|---|
| 0 Setup (CMake, presets, libgtoint install, libxc, doctest) | in progress | started 2026-11-26 |
| 0 Integral requests to libgtoint | sent 2026-11-26 | AO-on-grid, RI-JK B tensor, non-symmetric K, ECP + pnucp, COSX potentials, 4c gradients |
| 1 Literature review -> `docs/literature.md` | in progress | |
| 2a HF core (adapter, guess, RHF/UHF, CDIIS) | open | needs nothing new from libgtoint |
| 2b RI-J, RI-JK, AutoAux, stored ERI | open | RI-JK waits for libgtoint item 2 |
| 2c DFT | open | waits for libgtoint item 1 (AO on grid) |
| 2d ADIIS/EDIIS, incremental Fock, TRAH, guesses | open | |
| 2e Perturbation layer, C ABI, output | open | |
| 3 Tests vs occ | open | refs via `NoSpherA2_TEST\build\release-windows\bin\NoSpherA2.exe -occ` |
| 4 Speed and memory | open | |
| 5 Second test/fix round | open | |
| 6 XCW port in NoSpherA2_TEST (new local branch) | open | |

## Delivered by libgtoint

- 2026-11-26 item 1 AO-on-grid ready in its working tree (uncommitted): `gtoint/grid.hpp`, `ao_values`
  (out[comp][point][bf], comps 1|x y z|xx xy xz yy yz zz), shell-subset form, `ao_shell_radii`. Free, serial,
  re-entrant functions. NOT yet in `extern\gtoint`: rebuild `build\scf-install` + re-install once the HF-core
  agent has finished (do not swap the library under a running build).

- 2026-11-26 item 3 non-symmetric K ready (uncommitted there): `ExecOptions::nonsymmetric_k` (trailing field,
  so everything must be recompiled after re-install). NOT yet re-installed: do it when the DFT and
  perturbation agents have finished.
- Item 2 form agreed: `DensityFitter::b_tensor_packed(orb)` -> `[packed_pair_index(mu,nu)][Q]`,
  `b_tensor_pairs(orb, shell-pair list, out)`.

libgtoint works in order: AO-on-grid, non-symmetric K, B tensor `[pair(mu>=nu)][Q]`
(blocked over pair ranges), COSX potentials, ECP/pnucp (scope to be confirmed by Lukas there), 4c gradients.
It messages this session per item. Hourly check-in cron 6080d387 (session-only, expires after 7 days).

## Running agents (2026-11-26, each in its own git worktree, commits on its own branch; coordinator merges)

- occ reference energies -> `tests\ref\` + `tools\gen_occ_refs.py` (main checkout, uncommitted until reviewed)
- DFT (opus): `src\dft\`, edits `src\scf\scf.cpp`, minimal omega change to `jk.hpp`
- JK back-ends: DONE, merged (eb9ad42). RI-J error water/def2-SVP -2.93e-5 Eh (jkfit), AutoAux -2.22e-5 Eh.
  RI-K still exact direct K (waits for libgtoint item 2). Finding for Lukas: NoSpherA2's `gen_auto_aux` uses
  `gaussian_int(2l+2)`, which makes a_eff constant; the port uses 2l+3 (radial <r>). Possible NoSpherA2 bug.
- Perturbations/scan/Molden/JSON (sonnet): `src\scf\perturbation.cpp`, `scan.cpp`, `src\io\`

After merging: 2d (ADIIS, dynamic damping, TRAH, small-basis guess) on the merged driver; C ABI last.
Open idea from the literature review: batched Fourier integrals <mu|exp(ih.r)|nu> from libgtoint for step 6.
Note: `extern\gtoint` was re-installed from libgtoint's working tree while its item 3 (non-symmetric K) was
mid-edit; all tests passed afterwards, re-install again when item 3 is announced.

## Log

- 2026-11-26: steps 0, 1, 2a done and committed (95701ee, 41d9bdd). Water RHF/STO-3G -74.9631468000,
  RHF/def2-SVP -75.9609698336 (not yet compared with occ).

- 2026-11-26: plan approved, repo initialised, requests sent.
