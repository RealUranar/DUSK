# Choosing a method

## What for

A calculation needs a *functional* (how the electrons avoid each other), a *basis set* (how finely the orbitals are described) and a few
technical choices. This page gives a default for all of them and says when to leave it.

> [!TIP]
> **If you have no reason for something else: B3LYP-D4/def2-SVP for structures and vibrations, B3LYP-D4/def2-TZVP for the energies of these
> structures.** All examples of this manual do so unless they say why not. The names mean functional, dispersion correction, basis set.

## Example to copy

How strongly do two water molecules hold each other? Both structures, [dimer.xyz](examples/02-choosing-a-method/dimer.xyz) and [water.xyz](examples/02-choosing-a-method/water.xyz), were optimised as on page 5.
Only their energies are missing. Use this input file, [energy.inp](examples/02-choosing-a-method/energy.inp), for the energy of any optimised structure:

```ini
xyz          = dimer.xyz               # an optimised structure
method       = b3lyp                   # functional
dispersion   = d4                      # adds the dispersion energy that b3lyp lacks
basis        = def2-tzvp               # larger than for the optimisation
aux_basis    = def2-universal-jkfit    # density fitting: faster, the error is negligible
grids        = DuskGrid3               # fine grids, for final energies
out          = dimer.json              # all results
```

Run it for both, then take the difference. The small script [difference.py](examples/scripts/difference.py) does that; files after `minus` are subtracted:

```sh
dusk_cli energy.inp
dusk_cli energy.inp xyz=water.xyz out=water.json
python3 ../scripts/difference.py dimer.json minus water.json water.json
```

![A water dimer](pictures/dimer.svg)

## What comes out

[dimer.out](examples/02-choosing-a-method/dimer.out), shortened:

```text
  method                b3lyp with d4, basis def2-tzvp
  molecule              6 atoms, charge 0, multiplicity 1
  SCF                   converged after 9 iterations
  total energy          -152.935783 hartree (dispersion -0.001617 included)
  dipole moment         1.87 debye
  HOMO and LUMO         -7.98 and -0.11 eV
  files                 dimer.json
finished normally
...
energy          -5.87 kcal/mol
```

The two molecules are bound by 5.9 kcal/mol. How much of that is the method? The script [compare.py](examples/02-choosing-a-method/compare.py) asks ten of them:

```sh
python3 compare.py
```

[compare.out](examples/02-choosing-a-method/compare.out), with functional, dispersion correction and basis set:

```text
b3lyp    d4    def2-svp       -9.0 kcal/mol
b3lyp    d4    def2-tzvp      -5.9 kcal/mol
b3lyp    d4    def2-qzvppd    -4.8 kcal/mol

b3lyp    none  def2-tzvp      -5.3 kcal/mol
pbe      d4    def2-tzvp      -6.4 kcal/mol
r2scan   d4    def2-tzvp      -6.0 kcal/mol
pbe0     d4    def2-tzvp      -6.0 kcal/mol
wb97x-v  none  def2-tzvp      -5.7 kcal/mol
hf       none  def2-tzvp      -3.4 kcal/mol
```

The best calculations known for this pair give 5.0 kcal/mol. The basis set matters more here than the functional: in `def2-svp` each molecule uses the functions
of the other one to improve itself, which looks like binding.

## Which settings matter

**Functional**, `method`. From fast to slow:

| | keys | use it for |
|---|---|---|
| no exact exchange | `pbe`, `r2scan`, each with `dispersion = d4` | large molecules, first looks, many structures. Barriers usually come out too low |
| hybrid | `b3lyp`, `pbe0`, each with `dispersion = d4` | organic and main group chemistry, structures, vibrations |
| range-separated hybrid | `wb97x-v`, `wb97m-v`, without `dispersion` | energies that should be good: reactions, barriers, weak binding, charge transfer |
| double hybrid, coupled cluster | see [page 10](10-correlated-methods.md) | the best energies of small molecules |

*Exact exchange* is a part taken over from Hartree-Fock. It costs time and improves barriers and gaps between orbitals. *Range-separated* means that this part grows with the
distance between two electrons.

**Basis set**, `basis`:

| key | use it for |
|---|---|
| `def2-svp` | structures, vibrations, searches |
| `def2-tzvp` | energies; structures that will be published |
| `def2-qzvpp` | energies close to the limit of a large basis |
| `def2-svpd`, `def2-qzvppd` | with diffuse functions, which reach far out: anions, weak binding, excited states of small molecules |
| `cc-pvdz`, `cc-pvtz`, `cc-pvqz`, `aug-cc-pvtz` | correlated methods, [page 10](10-correlated-methods.md) |

**Technical settings:**

| key | |
|---|---|
| `aux_basis = def2-universal-jkfit` | *density fitting*, also called RI: faster, almost the same energy. Leave it on for all of DFT |
| `jk = cosx` | exchange on a grid. Faster for hybrids from about 60 atoms on, slower below. It changes energies by up to some tenths of a kcal/mol: use it for all structures you compare, or for none. Keep `aux_basis`. To move atoms it needs `cosx_overlap_fit = false` and `cosx_grid = 2` |
| `grids` | The functional is integrated on a *grid* of points. `DuskGrid2` is the normal choice, `DuskGrid3` the one for final energies and densities with hybrids and Hartree-Fock. `DuskGrid1` is for rough work only, and not for densities of ionic molecules. Without this key DUSK takes `DuskGridClassic`, as older versions did: use it to repeat their energies |
| `grid` | the grid of the functional alone, 1 (coarse) to 5 (reference), for tests |

## Where it misleads

> [!WARNING]
> **Compare only what was computed in the same way**: functional, dispersion, basis set, grid, solvent. One different setting changes an energy by more than most reactions do.

- **A good structure is not a good energy.** Structures converge early: `def2-svp` is enough. Energies do not: compute them again in `def2-tzvp`.
- **The right number for the wrong reason.** HF gives 3.4 kcal/mol above, far off; B3LYP without D4 in `def2-tzvp` is closer to 5.0 than with it. Two errors cancel there,
  too much from the basis set, too little from the functional. In the next molecule they may not.
- **The same name can mean two functionals.** `b3lyp` is the form of Gaussian, `b3lyp5` that of ORCA.
- **Dispersion twice.** `wb97x-v` and the others that end in `-v` contain it. `dispersion = d4` would count it twice, so DUSK refuses the input.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [all functionals](../user-guide.md#4-density-functionals), [density fitting](../user-guide.md#5-density-fitting), [exchange on a grid](../cosx.md)
- Which functional is good at what: L. Goerigk and others, [doi:10.1039/C7CP04913G](https://doi.org/10.1039/C7CP04913G)
- PBE: [doi:10.1103/PhysRevLett.77.3865](https://doi.org/10.1103/PhysRevLett.77.3865), PBE0: [doi:10.1063/1.478522](https://doi.org/10.1063/1.478522),
  r2SCAN: [doi:10.1021/acs.jpclett.0c02405](https://doi.org/10.1021/acs.jpclett.0c02405), wB97X-V: [doi:10.1039/c3cp54374a](https://doi.org/10.1039/c3cp54374a),
  wB97M-V: [doi:10.1063/1.4952647](https://doi.org/10.1063/1.4952647)
- The water dimer, 5.0 kcal/mol: P. Jurečka and others, [doi:10.1039/b600027d](https://doi.org/10.1039/b600027d)

---
Previous: [Getting started](01-getting-started.md) | [Contents](README.md) | Next: [DFT and Hartree-Fock](03-dft-and-hartree-fock.md)
