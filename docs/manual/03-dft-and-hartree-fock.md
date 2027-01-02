# DFT and Hartree-Fock

## What for

What a molecule feels besides its own electrons and nuclei: the dispersion that most functionals lack, a solvent, an electric field or charges around it, and relativity in
heavy atoms. Each is one line in the input file, and each works with every functional and with Hartree-Fock (`method = hf`), if the page does not say otherwise.

Which functional to take: [Choosing a method](02-choosing-a-method.md). Hartree-Fock itself is the first step of the methods on [page 10](10-correlated-methods.md).

## Example to copy: a solvent

Is glycine in water an ordinary acid, or has the proton moved to the nitrogen? The two forms are [zwitterion.xyz](examples/03-dft-and-hartree-fock/zwitterion.xyz) and [neutral.xyz](examples/03-dft-and-hartree-fock/neutral.xyz). The input file [job.inp](examples/03-dft-and-hartree-fock/job.inp) optimises one of them in water:

```ini
xyz          = zwitterion.xyz          # the start
solvent_name = water                   # the molecule sits in a cavity in this solvent
task         = opt                     # optimise the structure, in the solvent
method       = b3lyp                   # functional
dispersion   = d4                      # adds the dispersion energy that b3lyp lacks
basis        = def2-svp                # enough for a structure
aux_basis    = def2-universal-jkfit    # density fitting: faster, the error is negligible
convergence  = tight                   # accurate energies, so that the forces are accurate
opt_xyz      = zwitterion.opt.xyz      # the optimised structure
out          = zwitterion.json         # all results
```

```sh
dusk_cli job.inp
dusk_cli job.inp xyz=neutral.xyz opt_xyz=neutral.opt.xyz out=neutral.json
dusk_cli energy.inp solvent_name=water xyz=zwitterion.opt.xyz out=zwitterion.tz.json
dusk_cli energy.inp solvent_name=water xyz=neutral.opt.xyz out=neutral.tz.json
python3 ../scripts/difference.py zwitterion.tz.json minus neutral.tz.json
```

The third and fourth command compute the energies in a larger basis, with the [energy.inp](examples/03-dft-and-hartree-fock/energy.inp) shown under Dispersion.

## What comes out

[job.out](examples/03-dft-and-hartree-fock/job.out), shortened:

```text
  method                b3lyp with d4, basis def2-svp, solvent water
  molecule              10 atoms, charge 0, multiplicity 1
  optimisation          converged after 9 steps
  total energy          -284.244894 hartree (dispersion -0.009563 included)
  dipole moment         12.44 debye
...
energy          -3.28 kcal/mol
```

In water the form with the proton on the nitrogen is 3.3 kcal/mol lower. Now the same start without the solvent, as one line:

```sh
dusk_cli xyz=zwitterion.xyz task=opt method=b3lyp dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight opt_xyz=gas.xyz out=gas.json
```

[gas.out](examples/03-dft-and-hartree-fock/gas.out):

```text
  dipole moment         5.75 debye
```

The dipole moment is less than half as large, because there is no such form in the gas: during the optimisation the proton jumps back to the oxygen. Always look at the structure.

![Glycine, optimised in water and in the gas](pictures/glycine.svg)

## Dispersion

Molecules attract each other even without charges or dipoles. Most functionals miss this; `dispersion = d4` adds it at almost no cost. Here two methane
molecules, [methane2.xyz](examples/03-dft-and-hartree-fock/methane2.xyz), are compared with a single one, [methane.xyz](examples/03-dft-and-hartree-fock/methane.xyz). The input is [energy.inp](examples/03-dft-and-hartree-fock/energy.inp):

```ini
xyz          = methane2.xyz            # two molecules side by side
method       = b3lyp                   # functional
dispersion   = d4                      # adds the dispersion energy that b3lyp lacks
basis        = def2-tzvp               # larger, for the energy
aux_basis    = def2-universal-jkfit    # density fitting: faster, the error is negligible
out          = two.json                # all results
```

```sh
dusk_cli energy.inp dispersion=none
dusk_cli energy.inp dispersion=none xyz=methane.xyz out=one.json
python3 ../scripts/difference.py two.json minus one.json one.json
dusk_cli energy.inp
dusk_cli energy.inp xyz=methane.xyz out=one.json
python3 ../scripts/difference.py two.json minus one.json one.json
```

[dispersion.out](examples/03-dft-and-hartree-fock/dispersion.out): without D4 they repel each other, with it they are bound. Good calculations give -0.5 kcal/mol.

```text
energy           0.35 kcal/mol
...
energy          -0.45 kcal/mol
```

| functional | `dispersion` |
|---|---|
| `pbe`, `blyp`, `tpss`, `r2scan`, `b3lyp`, `pbe0`, `hf` and most others | `d4`, or `d3bj` if you have to match older work |
| `wb97x-v`, `wb97m-v`, `b97m-v`, `vv10`, `revdsd-pbep86-d4` | none: it is contained already. DUSK refuses a second one |
| `m06-2x` and other Minnesota functionals | contain a part; `d3zero` adds the rest at long distance |

## Heavy elements

From rubidium on, electrons near the nucleus move so fast that relativity matters. The def2 basis sets replace the inner electrons by an *effective core potential*, which has it built in. You
do not have to ask for it. Silver iodide, [agi.xyz](examples/03-dft-and-hartree-fock/agi.xyz), as one line; an input file for a metal complex is on [page 4](04-radicals-and-metals.md):

```sh
dusk_cli xyz=agi.xyz task=opt+freq method=b3lyp dispersion=d4 basis=def2-tzvp aux_basis=def2-universal-jkfit convergence=tight freq_method=analytic opt_xyz=agi.opt.xyz out=agi.json
```

[heavy.out](examples/03-dft-and-hartree-fock/heavy.out):

```text
  total energy          -444.898297 hartree (dispersion -0.003034 included)
...
  lowest frequencies    188.6 cm^-1
```

## Which settings matter

| key | |
|---|---|
| `solvent_name` | `water`, `methanol`, `acetonitrile`, `dmso`, `thf`, `toluene` and some twenty more. Any other: its dielectric constant as `solvent_eps` |
| `ecp` | `auto`, the default, takes the core potential of the basis set |
| `relativity = x2c` | relativity with all electrons instead. It needs a basis set made for it, as a file, and no core potential |
| `field = 0,0,0.01` | electric field along x, y, z in atomic units (0.01 is 5.1 V/nm) |
| `point_charges_file` | charges around the molecule, one `q x y z` per line, in angstrom; a few also directly with `point_charges` |

## Where it misleads

> [!IMPORTANT]
> The solvent model knows the solvent only by its dielectric constant. Hydrogen bonds to single solvent molecules are missing; put the most important ones into the structure.

- **`dispersion` is `none` by default.** A `b3lyp` or `pbe` calculation without this line lacks it.
- **Solvent:** use it for all molecules of a reaction or for none. Frequencies in a solvent have no analytic form: leave out `freq_method`.
- **A field or point charges cannot be combined** with `task = freq` or a path search.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [dispersion D4](../user-guide.md#dispersion-energy-d4), [core potentials](../user-guide.md#6-effective-core-potentials), [solvent](../pcm.md), [X2C](../x2c.md)
- D4: [doi:10.1063/1.5090222](https://doi.org/10.1063/1.5090222); D3: [doi:10.1063/1.3382344](https://doi.org/10.1063/1.3382344), [doi:10.1002/jcc.21759](https://doi.org/10.1002/jcc.21759); VV10: [doi:10.1063/1.3521275](https://doi.org/10.1063/1.3521275)
- The solvent model, C-PCM: V. Barone, M. Cossi, [doi:10.1021/jp9716997](https://doi.org/10.1021/jp9716997); core potentials of silver and iodine:
  D. Andrae and others, [doi:10.1007/BF01114537](https://doi.org/10.1007/BF01114537), K. A. Peterson and others, [doi:10.1063/1.1622924](https://doi.org/10.1063/1.1622924); the methane pair: P. Jurečka and others, [doi:10.1039/b600027d](https://doi.org/10.1039/b600027d)

---
Previous: [Choosing a method](02-choosing-a-method.md) | [Contents](README.md) | Next: [Radicals, metal complexes, hard cases](04-radicals-and-metals.md)
