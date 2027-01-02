# Radicals, metal complexes, hard cases

## What for

Radicals, triplets and most metal complexes have unpaired electrons. DUSK then needs to know how many, and separate orbitals for the electrons of
either spin. This page also says what to do when a calculation does not converge, whatever the molecule.

## Example to copy: a radical

The methyl radical, [methyl.xyz](examples/04-radicals-and-metals/methyl.xyz), with the input file [radical.inp](examples/04-radicals-and-metals/radical.inp):

```ini
xyz          = methyl.xyz              # the methyl radical, CH3
multiplicity = 2                       # one unpaired electron plus one
reference    = uhf                     # separate orbitals for the electrons of either spin
task         = opt+freq                # the minimum, then the vibrations there
method       = b3lyp                   # functional
dispersion   = d4                      # adds the dispersion energy that b3lyp lacks
basis        = def2-svp                # enough for a structure
aux_basis    = def2-universal-jkfit    # density fitting: faster, the error is negligible
convergence  = tight                   # accurate energies, so that the forces are accurate
freq_method  = analytic                # faster than finite differences
out          = methyl.json             # all results
```

Two lines are new. `multiplicity` is the number of unpaired electrons plus one. `reference = uhf` goes with every multiplicity above 1, for functionals too; with them the
method is often called UKS.

```sh
dusk_cli radical.inp
```

## What comes out

[radical.out](examples/04-radicals-and-metals/radical.out), shortened:

```text
  total energy          -39.810380 hartree (dispersion -0.000949 included)
...
  S^2                   0.754 (0.750 without spin contamination)
...
finished normally: this is a minimum
```

`S^2` tells whether the state is a pure doublet, triplet and so on. Compare the two numbers: 0.754 is as good as 0.750. A large difference is called *spin contamination*:
states of higher multiplicity are mixed in, and the energy is doubtful.

## A metal complex

[MoCl6]³⁻, [mocl6.xyz](examples/04-radicals-and-metals/mocl6.xyz). Its charge is that of the metal plus that of all ligands: +3 - 6 = -3. The input file is [metal.inp](examples/04-radicals-and-metals/metal.inp):

```ini
xyz          = mocl6.xyz               # the complex [MoCl6]3-
charge       = -3                      # total charge of metal and ligands
multiplicity = 4                       # Mo(III) has three d electrons, all with the same spin
reference    = uhf                     # needed for every multiplicity above 1
solvent_name = water                   # keeps the electrons of a highly charged ion at the ion
task         = opt                     # optimise the structure
method       = b3lyp                   # functional
dispersion   = d4                      # adds the dispersion energy that b3lyp lacks
basis        = def2-svp                # brings the core potential of molybdenum with it
aux_basis    = def2-universal-jkfit    # density fitting: faster, the error is negligible
convergence  = tight                   # accurate energies, so that the forces are accurate
out          = quartet.json            # all results
```

Which multiplicity is right? Compute all that are possible and compare. Here 4 (three unpaired electrons) and 2 (one):

```sh
dusk_cli metal.inp
dusk_cli metal.inp multiplicity=2 out=doublet.json
python3 ../scripts/difference.py doublet.json minus quartet.json
```

![The complex](pictures/mocl6.svg)

[metal.out](examples/04-radicals-and-metals/metal.out), shortened, first the quartet:

```text
  total energy          -2829.414116 hartree (dispersion -0.030377 included)
...
  S^2                   3.763 (3.750 without spin contamination)
...
  total energy          -2829.387932 hartree (dispersion -0.030463 included)
...
  S^2                   1.753 (0.750 without spin contamination)
...
energy          16.43 kcal/mol
```

The quartet is lower by 16 kcal/mol. The number for the doublet is rough: its `S^2` is far from 0.750, so it is a mixture with the quartet.

## Two electrons far apart

In a singlet two electrons can sit at different atoms, as in a bond that breaks. A closed-shell calculation forces them into one orbital. Here it is done both ways for H2 at 2.5 angstrom, [h2.xyz](examples/04-radicals-and-metals/h2.xyz):

```sh
dusk_cli xyz=h2.xyz method=b3lyp basis=def2-svp out=closed.json
dusk_cli xyz=h2.xyz reference=uhf broken_symmetry=45 method=b3lyp basis=def2-svp out=broken.json
python3 ../scripts/difference.py closed.json minus broken.json
```

[singlet.out](examples/04-radicals-and-metals/singlet.out): the closed shell is 31 kcal/mol too high. `broken_symmetry` starts with the two electrons at different atoms and
finds the right state, often called a *broken-symmetry* solution:

```text
  S^2                   0.934 (0.000 without spin contamination)
...
energy          30.86 kcal/mol
```

`reference = uhf` alone is not enough: the start is symmetric and stays so. `stability_check = true` tests the result and goes on to the lower state if there is one.

## Is it the right state?

**Use `stability_check = true` for radicals, metal complexes and stretched bonds.** A calculation can converge and still sit on a saddle point, above a lower state. Among 372 test calculations with four methods this happened in 4, by up to
23 kcal/mol; the check found the lower state in all of them. For ordinary closed-shell molecules it is not worth its time, and as in most programs it is off by default.

The check can take several times as long as the calculation itself. With `jk = cosx`, or without `aux_basis`, add a fitting basis for it, `hessian_aux_basis = def2-universal-jkfit`. It is used only for the check and for second-order steps, so the energy does not change.

For open-shell molecules with up to 21 atoms the whole run then took about twice as long with Hartree-Fock and a quarter longer with B3LYP; without the fitting basis six times and two and a half times. It needs memory: if
`memory_mb` is too small, DUSK does the check without the fitting basis. With `jk = ri` the check is fitted anyway.

## When it does not converge

The last line then reads "NOT CONVERGED". Go through this list from the top:

1. **Look at the input.** A wrong charge, a wrong multiplicity or two atoms on top of each other are the most frequent reasons.
2. **Try another multiplicity.** A state that does not converge is often not the lowest one.
3. **Then the keys below**, in this order. None of them changes the energy of a given state, only the way there.

## Which settings matter

| key | |
|---|---|
| `second_order = on` | slower and safer steps from the start. By default (`auto`) DUSK takes them only when it gets into trouble |
| `level_shift = 0.3`, `damping = 0.5` | both together, against an energy that swings up and down |
| `guess = smallbasis` | other orbitals to start from, for light elements |
| `max_iterations = 300`, `rescues = 2` | more steps, if the energy still falls steadily (see `verbosity = 1`); new starts after a failure |
| `stability_check = true` | once it converges: was the right state found? |
| `hessian_aux_basis = def2-universal-jkfit` | makes this check and second-order steps much faster with `jk = cosx` |
| `reference = rohf` | no spin contamination; experimental, no forces |

## Where it misleads

> [!WARNING]
> **A converged calculation can be in the wrong state.** For metals compare several multiplicities, and let `stability_check = true` test the one you use.

- **The order of spin states depends on the functional.** Exact exchange favours unpaired electrons. Close calls need more than one functional.
- **Charged complexes in the gas phase** can have electrons that want to leave. A solvent, as above, keeps them.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [options of the SCF](../user-guide.md#3-options), [stability](../user-guide.md#near-linear-dependence-and-saddle-points-2026-12-04)
- Broken symmetry: L. Noodleman, [doi:10.1063/1.440939](https://doi.org/10.1063/1.440939); stability: R. Seeger, J. A. Pople, [doi:10.1063/1.434318](https://doi.org/10.1063/1.434318)
- Spin contamination with functionals: J. A. Pople and others, [doi:10.1002/qua.560560414](https://doi.org/10.1002/qua.560560414); how the SCF converges: P. Pulay, [doi:10.1016/0009-2614(80)80396-4](https://doi.org/10.1016/0009-2614%2880%2980396-4)

---
Previous: [DFT and Hartree-Fock](03-dft-and-hartree-fock.md) | [Contents](README.md) | Next: [Geometry optimisation](05-geometry-optimisation.md)
