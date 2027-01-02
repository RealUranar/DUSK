# Frequencies and thermochemistry

## What for

The vibrations of a molecule answer three questions: Is the structure a minimum? Where are its infrared and Raman bands? What are its enthalpy and free energy? The last one
decides whether a reaction runs: an energy alone knows nothing of temperature and entropy.

## Example to copy

On [page 2](02-choosing-a-method.md) two water molecules are bound by 6 kcal/mol. Do they also stay together at room temperature? The dimer, [dimer.xyz](examples/06-frequencies-and-thermochemistry/dimer.xyz),
is compared with a single molecule, [water.xyz](examples/06-frequencies-and-thermochemistry/water.xyz). The input file is [job.inp](examples/06-frequencies-and-thermochemistry/job.inp):

```ini
xyz             = dimer.xyz               # two water molecules
task            = opt+freq                # the minimum first, then the vibrations there
method          = b3lyp                   # functional
dispersion      = d4                      # adds the dispersion energy that b3lyp lacks
basis           = def2-tzvp               # larger than usual: weak binding needs it
aux_basis       = def2-universal-jkfit    # density fitting: faster, the error is negligible
convergence     = tight                   # accurate energies, so that the forces are accurate
opt_convergence = tight                   # an exact minimum, for exact frequencies
grid            = 4                       # finer integration, for the soft vibrations
freq_method     = analytic                # faster than finite differences
freq_qrrho      = true                    # better entropy of soft vibrations
out             = dimer.json              # all results
```

```sh
dusk_cli job.inp
dusk_cli job.inp xyz=water.xyz out=water.json
python3 ../scripts/difference.py dimer.json minus water.json water.json
```

![A water dimer](pictures/dimer.svg)

## What comes out

[job.out](examples/06-frequencies-and-thermochemistry/job.out), shortened:

```text
  imaginary frequencies 0
  lowest frequencies    125.9, 140.4, 150.4 cm^-1
  H and G at 298.15 K   -152.883940 and -152.917057 hartree
  files                 dimer.json
finished normally: this is a minimum
...
energy          -6.17 kcal/mol
enthalpy        -4.49 kcal/mol
free energy      1.61 kcal/mol
```

- **No: the free energy is positive.** At 298 K and 1 atm the pair falls apart. The energy holds it together, the entropy of two free molecules is stronger.
- The *enthalpy* H adds to the energy the vibrations at 0 K (*zero-point energy*), the heat taken up to the given temperature, and RT. The *free energy* G is H - TS, with the entropy S.
- All of it is computed for an ideal gas of this molecule, with each vibration as a spring that never gets softer (*harmonic*).

In the cold they stay together. `freq_temperature` sets the temperature in kelvin:

```sh
dusk_cli job.inp freq_temperature=200 out=dimer200.json
dusk_cli job.inp freq_temperature=200 xyz=water.xyz out=water200.json
python3 ../scripts/difference.py dimer200.json minus water200.json water200.json
```

[cold.out](examples/06-frequencies-and-thermochemistry/cold.out):

```text
enthalpy        -4.64 kcal/mol
free energy     -0.48 kcal/mol
```

The file has all frequencies in cm⁻¹ and the parts of H and G in hartree, the entropy `s` in hartree/K:

```sh
python3 -m json.tool dimer.json
```

[json.out](examples/06-frequencies-and-thermochemistry/json.out), shortened:

```text
        "frequencies": [
            125.9,
...
            3882.2
...
        "thermo": {
            "temperature": 298.15,
            "pressure": 101325,
            "symmetry_number": 1,
...
            "zpe": 0.045750,
...
            "h": -152.883940,
            "s": 0.000111076,
            "g": -152.917057
```

**In one line**, for a structure that is optimised already, with the same method:

```sh
dusk_cli xyz=water.xyz task=opt opt_convergence=tight convergence=tight method=b3lyp basis=def2-svp opt_xyz=water.opt.xyz out=opt.json
dusk_cli xyz=water.opt.xyz task=freq convergence=tight method=b3lyp basis=def2-svp out=freq.json
```

## Imaginary frequencies

An imaginary frequency (printed with a minus sign) belongs to a motion along which the energy falls. The last line of the summary then says "this is not a minimum".
Run it with `freq_molden = modes.molden` and look at the first vibration in a viewer: which atoms move?

| what you see | what to do |
|---|---|
| one, and you were looking for a transition state | right: that is what it must have |
| a large one, above about 100 cm⁻¹, in a minimum | the start was too symmetric. Move one atom by 0.1 angstrom out of the symmetry and optimise again |
| a small one, below about 50 cm⁻¹ | often only noise. Optimise again with `opt_convergence = tight`, `grid = 5` and `freq_cphf_grid = 3`. If it stays, treat it as a large one |

## Which settings matter

| key | |
|---|---|
| `freq_qrrho = true` | Soft vibrations, below about 100 cm⁻¹, are not springs, and their entropy comes out far too large. This treats them more like free rotations (*quasi-RRHO*). Use it for flexible molecules and for molecules that touch. `freq_qrrho_freq0` (100) moves the limit; `freq_qrrho_enthalpy` does the same for H |
| `freq_temperature`, `freq_pressure` | kelvin (298.15) and pascal (101325). For a solution of 1 mol/L at 298 K take `freq_pressure = 2478957` |
| `freq_method` | `analytic` where it works; with a solvent or a VV10 functional such as `wb97m-v` leave the line out |
| `freq_symmetry` | The symmetry number of the rotation is found by itself (2 for water). Set it if a structure is almost symmetric and DUSK misses it |
| `freq_molden = modes.molden` | writes the vibrations into a file in the Molden format; viewers that read it show the atoms moving |
| `freq_hessian = true` | also writes the second derivatives of the energy, for other programs |

## Where it misleads

> [!IMPORTANT]
> **Frequencies only mean something at the minimum of the same method.** Optimise and compute them with the same functional, basis set, grid and solvent. `opt+freq` does
> so by itself. Only the total energy may come from a larger basis afterwards: G = G(small basis) - E(small basis) + E(large basis).

- **Computed frequencies lie above measured ones.** The symmetric stretch of water is 3785 cm⁻¹ here and 3657 in the experiment, because real bonds are not harmonic.
- **A molecule that flips between conformers** has a lower free energy than each of them. DUSK computes one structure at a time.
- **There are no intensities.** DUSK gives the positions of the bands, not their heights.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [Hessian, frequencies, thermochemistry](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19)
- Quasi-RRHO: S. Grimme, [doi:10.1002/chem.201200497](https://doi.org/10.1002/chem.201200497); for the enthalpy: Y.-P. Li and others, [doi:10.1021/jp509921r](https://doi.org/10.1021/jp509921r)

---
Previous: [Geometry optimisation](05-geometry-optimisation.md) | [Contents](README.md) | Next: [Scans](07-scans.md)
