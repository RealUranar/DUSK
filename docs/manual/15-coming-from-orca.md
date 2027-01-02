# Coming from ORCA

## What for

You know how to do it in ORCA and look for the same thing in DUSK. This page translates keywords, says where the same name means something else, and what DUSK does not have.

## Example to copy

An ORCA input, [orca.inp](examples/15-coming-from-orca/orca.inp):

```text
! B3LYP D4 def2-TZVP RIJK def2/JK TightSCF Opt Freq
%pal nprocs 4 end
%maxcore 2000
* xyzfile 0 1 water.xyz
```

The same for DUSK, with [water.xyz](examples/15-coming-from-orca/water.xyz) and the file [job.inp](examples/15-coming-from-orca/job.inp):

```ini
xyz          = water.xyz               # xyzfile
charge       = 0                       # the 0 after xyzfile
multiplicity = 1                       # the 1 after it
method       = b3lyp5                  # B3LYP as ORCA defines it; b3lyp is that of Gaussian
dispersion   = d4                      # D4
basis        = def2-tzvp               # def2-TZVP
aux_basis    = def2-universal-jkfit    # RIJK def2/JK
convergence  = tight                   # TightSCF
task         = opt+freq                # Opt Freq
freq_method  = analytic                # as Freq; NumFreq is fd
threads      = 4                       # %pal nprocs
memory_mb    = 8000                    # %maxcore times nprocs: here it is the sum for all cores
out          = job.json
```

```sh
dusk_cli job.inp
```

## What comes out

[job.out](examples/15-coming-from-orca/job.out), shortened. The last line replaces "HURRAY" and "ORCA TERMINATED NORMALLY":

```text
  method                b3lyp5 with d4, basis def2-tzvp
...
  total energy          -76.426256 hartree (dispersion -0.000310 included)
...
  lowest frequencies    1616.5, 3781.3, 3886.4 cm^-1
  H and G at 298.15 K   -76.401326 and -76.422751 hartree
  files                 job.json
finished normally: this is a minimum
```

**In one line:**

```sh
dusk_cli xyz=water.xyz method=b3lyp5 dispersion=d4 basis=def2-tzvp aux_basis=def2-universal-jkfit convergence=tight task=opt+freq freq_method=analytic out=line.json
```

## Which settings matter

**Methods**

| ORCA | DUSK |
|---|---|
| `HF`, `PBE`, `r2SCAN`, `PBE0`, `wB97X-V`, `wB97M-V` | `method` with the same name in small letters |
| `B3LYP`; `B3LYP/G` | `b3lyp5`; `b3lyp` |
| `BP86` | `method = gga_x_b88,gga_c_p86vwn`; `bp86` is that of Gaussian |
| `D3BJ`, `D3ZERO`, `D4` | `dispersion = d3bj`, `d3zero`, `d4` |
| `RIJK def2/JK` | `aux_basis = def2-universal-jkfit` |
| `RIJCOSX` | the same and `jk = cosx` |
| `NORI` | leave out `aux_basis` |
| `MP2`, `RI-MP2`, `CCSD(T)` | `method = hf` with `post = mp2`, `df-mp2`, `ccsd(t)`; the inner electrons are left out, as in ORCA. `NoFrozenCore` is `frozen_core = 0` |
| `B2PLYP` | `method = b2plyp` with `dh_aux = autoaux` |
| `%tddft nroots 10 end`; with `tda false` | `td_roots = 10` and `td = tda`; `td = rpa` |
| `CPCM(water)` | `solvent_name = water` |

**Tasks and settings**

| ORCA | DUSK |
|---|---|
| `Opt`, `TightOpt`, `LooseOpt` | `task = opt`, with `opt_convergence = tight` or `loose` |
| `Freq`, `NumFreq` | `task = freq`, with `freq_method = analytic` or `fd` |
| `OptTS`, `NEB-TS` | `task = saddle`, `task = path` with `xyz_end` |
| `%geom Scan D 0 1 2 3 = 0, 180, 13 end end` | `task = scan`, `scan_atoms = 1,2,3,4`, `scan_from = 0`, `scan_to = 180`, `scan_points = 13` |
| `UKS`, `UHF` | `reference = uhf`, also for functionals. ORCA does it by itself above multiplicity 1, DUSK wants to be told |
| `DefGrid1`, `DefGrid2`, `DefGrid3` | `grids = DuskGrid1`, `DuskGrid2`, `DuskGrid3`: the same purpose, other points. Without the key it is `DuskGridClassic` |
| `SlowConv`, `%scf MaxIter 300 end` | `damping = 0.5` with `level_shift = 0.3`, `max_iterations = 300` |
| `%scf STABPerform true end` | `stability_check = true`, faster with `hessian_aux_basis = def2-universal-jkfit` |
| `LargePrint` | `verbosity = 1` or `2` |

**Files**

| ORCA | DUSK |
|---|---|
| `job.out` | the summary on the screen, and everything else in the file `out` |
| `job.xyz`, `job_trj.xyz` | `opt_xyz`, `opt_trajectory` |
| `orca_2mkl job -molden` | `molden` |
| `job.hess` | `freq_hessian = true`, and `freq_molden` for a viewer |

## Where it misleads

> [!IMPORTANT]
> **Atoms count from 1 in DUSK, from 0 in ORCA**, in every key that takes atom numbers.

- **The same name, not quite the same functional.** ORCA's own PBE has rounded constants: its energies are 0.01 (CH4) to 0.18 millihartree (Br2) lower. wB97X differs by 0.003 to 0.06. Most reaction energies do not notice. To compare total
  energies take ORCA's `LibXC(PBE)`: then both agree within a thousandth of a millihartree, and two for Cl2. That needs the same basis set, exact Coulomb integrals in both programs, and `grid = 5`.
- **wB97X for heavy atoms with a core potential:** ORCA's `DefGrid3` is off by 0.5 to 6 millihartree there. The default grid of DUSK is not.
- **ORCA uses RIJCOSX for hybrids unless told otherwise.** That changes the energies, too. Compare with `RIJK` or `NoCOSX`.

**What DUSK does not have:** CASSCF and multireference methods (only [CASCI](11-casci-and-full-ci.md)), DLPNO methods, the "3c" methods, semiempirical methods, SMD, intensities of infrared and Raman bands, NMR and EPR properties,
constraints in an optimisation (a [scan](07-scans.md) holds one coordinate), optimisation with MP2, double hybrids or of an excited state, ghost atoms for the counterpoise correction, and orbitals of an earlier run as a start.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- [All keys](keys.md); [which functionals DUSK knows](../user-guide.md#4-density-functionals); [comparison of DUSK with PySCF and ORCA](../crosscheck.md)
- The [ORCA manual](https://www.faccts.de/docs/orca/6.0/manual/); ORCA: F. Neese and others, [doi:10.1063/5.0004608](https://doi.org/10.1063/5.0004608)

---
Previous: [Densities and orbitals](14-densities-and-orbitals.md) | [Contents](README.md) | Next: [Troubleshooting](16-troubleshooting.md)
