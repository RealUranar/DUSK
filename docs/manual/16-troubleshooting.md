# Troubleshooting

## What for

Something went wrong, and DUSK says so in one line. This page explains the common lines and what to do. Search it with the first words of your message.

## Example to copy

The script [mistakes.py](examples/16-troubleshooting/mistakes.py) makes the most common mistakes on purpose, with the water molecule [water.xyz](examples/16-troubleshooting/water.xyz). To see one of them, in one line: `dusk_cli xyz=water.xyz basis=def2-svp charge=1`.

```sh
python3 mistakes.py
```

## What comes out

[mistakes.out](examples/16-troubleshooting/mistakes.out), long lines shortened: the mistake, then what DUSK answers.

```text
metod=b3lyp
    unknown key 'metod' ...
method=b3lyb
    unknown functional 'b3lyb' in method 'b3lyb'; ...
basis=def2-tvzp
    cannot open basis file: ...
charge=1
    charge and multiplicity do not fit the number of electrons
multiplicity=3
    RHF needs a closed shell, use Reference::Unrestricted (dusk_cli: reference=uhf)
solvent_name=wasser
    unknown solvent 'wasser' (known: ...
method=wb97x-v dispersion=d4
    d4: no D4 parameters for functional 'wb97x-v'
td_roots=10
    'td_roots' needs td=tda or td=rpa
post=mp2 aux_basis=def2-universal-jkfit
    mp2: a reference with RI or COSX needs RI-MP2 (aux_basis); ...
post=ccsd method=pbe
    cc: the reference must be Hartree-Fock
post=df-mp2
    df-* methods need corr_aux= (an auxiliary basis name or autoaux)
method=b2plyp task=opt
    b2plyp: a double hybrid takes no post methods, ... gradient, task=opt, ...
jk=cosx task=opt
    task=opt with jk=cosx needs cosx_overlap_fit=false ...
solvent_name=water task=freq freq_method=analytic
    hessian_analytic: Options::solvent is not differentiated twice; use hessian_fd (dusk_cli: freq_method=fd) ...
max_iterations=2
    NOT CONVERGED: the SCF stopped after 2 iterations, do not use these numbers
task=opt opt_max_steps=2
    NOT CONVERGED: the optimisation stopped before the forces were gone (maximum number of steps reached)
task=freq
    finished, but the structure is not optimised: the frequencies mean little (task=opt+freq)
```

**DUSK stops before it computes anything** if the input is wrong. The message goes to the screen, and into the file `out` as `{"error": "..."}`.

## What to do

**The input**

| message | what to do |
|---|---|
| `unknown key` | A misspelt key. [All keys](keys.md) has the right one |
| `unknown functional` | The line lists the names DUSK knows; `-` and `_` do not matter. Dispersion is a key of its own: not `b3lyp-d4` but `method = b3lyp` and `dispersion = d4` |
| `cannot open basis file`, `no basis for element` | A misspelt basis set, one that DUSK does not have, or one without this element. Any basis set from [basissetexchange.org](https://www.basissetexchange.org) in the Gaussian format works as a file: `basis = my.gbs` |
| `charge and multiplicity do not fit` | An odd number of electrons needs an even multiplicity. Check the charge first |
| `RHF needs a closed shell` | Unpaired electrons need `reference = uhf`, see [page 4](04-radicals-and-metals.md) |
| `no D4 parameters` | The functional contains its dispersion already, as those that end in `-v` do, or nobody has fitted parameters for it. Leave `dispersion` out, or try `d3bj` or `d3zero` |
| `needs td=tda`, `needs task=scan` and the like | The key belongs to a task that you did not ask for |
| `atoms 0 and 1 coincide` | Two atoms at the same place. This message counts from 0 |
| `first line must be the atom count` | The structure file needs the number of atoms, a comment, then the atoms. Lengths are in angstrom |

**Things that do not go together**

| message | what to do |
|---|---|
| `the reference must be Hartree-Fock`, `a reference with RI or COSX` | Correlated methods need `method = hf` and no `aux_basis`, see [page 10](10-correlated-methods.md) |
| `a double hybrid takes no ... task=opt` | Double hybrids have no forces. Optimise with another functional, then compute the energy |
| `jk=cosx needs cosx_overlap_fit=false` | Add it, together with `cosx_grid = 2` |
| `is not differentiated twice`, `is not implemented` with frequencies | No analytic frequencies for this method. Leave `freq_method` out |

**The calculation**

| last line | what to do |
|---|---|
| `NOT CONVERGED: the SCF ...` | Do not use the numbers. The steps on [page 4](04-radicals-and-metals.md#when-it-does-not-converge), from the top |
| `NOT CONVERGED: the optimisation ...` | Look at the last structure, then start again from it, see [page 5](05-geometry-optimisation.md) |
| `NOT FOUND` | No path or transition state. Look at the two structures and the order of their atoms, see [page 8](08-reaction-paths.md) |
| `finished, but the structure is not optimised` | `task = opt+freq` instead of `freq`, with the same method |
| `this is not a minimum` | One or more imaginary frequencies, see [page 6](06-frequencies-and-thermochemistry.md#imaginary-frequencies) |
| no last line at all | The run was killed, often by the system because memory ran out. Set `memory_mb` to less than the computer has: two thirds of it is a good start |

## Which settings matter

| key | |
|---|---|
| `verbosity = 1` | shows every step, and so where it hangs |
| `memory_mb`, `threads` | the memory DUSK may use (8000) and the number of processor cores (all). On a shared computer set both |
| `scratch_dir` | where large temporary files go, if the working folder is small or slow |

## Where it misleads

> [!IMPORTANT]
> **"finished normally" means that the computer has done its work, not that the chemistry is right.** A wrong charge that fits the number of electrons, a typing error in a bond length, the wrong spin state: none of them gives a message.

- **It takes very long?** First `aux_basis = def2-universal-jkfit` if it is missing, then a smaller basis set, then `pbe` instead of `b3lyp`. See [page 2](02-choosing-a-method.md).
- **Another energy than a colleague has?** Compare functional (`b3lyp` or `b3lyp5`), dispersion, basis set, solvent and structure, in this order.
- **In a script** use the exit code: 0 finished, 1 not converged or not found, 2 wrong input.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [the command-line driver](../user-guide.md#13-command-line-driver), [what combines with what](../user-guide.md#what-combines-with-what-2026-12-19)
- Still stuck? [Open an issue](https://github.com/RealUranar/DUSK/issues) with the input file, the structure and the message.

---
Previous: [Coming from ORCA](15-coming-from-orca.md) | [Contents](README.md)
