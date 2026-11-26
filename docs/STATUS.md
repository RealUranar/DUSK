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

libgtoint works in order: AO-on-grid, non-symmetric K, B tensor `[pair(mu>=nu)][Q]`
(blocked over pair ranges), COSX potentials, ECP/pnucp (scope to be confirmed by Lukas there), 4c gradients.
It messages this session per item. Hourly check-in cron 6080d387 (session-only, expires after 7 days).

## Log

- 2026-11-26: plan approved, repo initialised, requests sent.
