# Geometry optimisation

## What for

DUSK moves the atoms until the energy is as low as it gets nearby: until no force is left on any atom. You need this before you report bond lengths, before you compute frequencies, free energies or spectra, and for every structure whose energies you compare. The result is a *minimum* only if all vibrations have a real
frequency. The example checks that in the same run.

## Example to copy

Ethanol, drawn by hand in [ethanol.xyz](examples/05-geometry-optimisation/ethanol.xyz). Use this input file, [job.inp](examples/05-geometry-optimisation/job.inp), as a template for your own molecule:

```ini
xyz             = ethanol.xyz             # where the search starts
task            = opt+freq                # find the minimum, then compute the vibrations there
method          = b3lyp                   # functional
dispersion      = d4                      # adds the dispersion energy that b3lyp lacks
basis           = def2-svp                # small, good enough for most structures
aux_basis       = def2-universal-jkfit    # density fitting: faster, the error is negligible
convergence     = tight                   # accurate energies, so that the forces are accurate
opt_convergence = tight                   # stop only when the forces are very small
freq_method     = analytic                # faster than finite differences
opt_xyz         = final.xyz               # the optimised structure
opt_trajectory  = steps.xyz               # every structure on the way there
out             = job.json                # all results
```

```sh
dusk_cli job.inp
```

![Ethanol, drawn by hand and optimised](pictures/ethanol.svg)

## What comes out

[job.out](examples/05-geometry-optimisation/job.out), shortened:

```text
  method                b3lyp with d4, basis def2-svp
...
  optimisation          converged after 8 steps
  total energy          -154.929359 hartree (dispersion -0.005846 included)
...
  imaginary frequencies 0
  lowest frequencies    258.5, 297.7, 418.6 cm^-1
  H and G at 298.15 K   -154.844545 and -154.875120 hartree
  files                 job.json, final.xyz, steps.xyz
finished normally: this is a minimum
```

- The last line says it all. If it says "this is not a minimum but a transition state", the structure is the top of a barrier between two minima; `freq_molden = modes.molden` shows which atoms move.
- `final.xyz` has the optimised structure. `steps.xyz` has every structure on the way; most molecule viewers play it as a film.
- `total energy` is the energy that was minimised. `H` is the enthalpy and `G` the free energy. Both contain it. An *imaginary* frequency is printed with a minus sign.

The file has all frequencies, and the parts of H and G, such as `zpe`, the energy of the vibrations at 0 K:

```sh
python3 -m json.tool job.json
```

[json.out](examples/05-geometry-optimisation/json.out), shortened:

```text
        "imaginary": 0,
        "frequencies": [
            258.5,
...
            "zpe": 0.079598,
...
    "total_energy": -154.929359
```

**In one line**, without the files of the structures, and **for programmers** in C++, [optimise.cpp](examples/05-geometry-optimisation/optimise.cpp), and in Python, [optimise.py](examples/05-geometry-optimisation/optimise.py):

```sh
dusk_cli xyz=ethanol.xyz task=opt+freq method=b3lyp dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight opt_convergence=tight freq_method=analytic out=job.json
manual_optimise ethanol.xyz
python3 optimise.py ethanol.xyz
```

The two programs print [programs.out](examples/05-geometry-optimisation/programs.out). The Python one has no D4, which its interface does not offer:

```text
converged, E = -154.929359 hartree
converged: 1, E = -154.92351 hartree
imaginary modes: 0, G = -154.86929 hartree
lowest: 258 cm^-1
```

## Larger molecules

> [!TIP]
> **From about 30 atoms on, start with `task = opt` alone.** The vibrations often cost more than the whole optimisation. Compute them afterwards, once the structure looks right:
> the same input with `xyz = final.xyz` and `task = opt+freq` needs only a few more steps.

With B3LYP a molecule of twice the size takes about seven times as long for every step, with PBE about four times. An optimisation needs 20 to 60 steps. For 60 atoms on four
processor cores expect about a minute per step with B3LYP and a third of that with PBE. So for a first look take `method = pbe` and `opt_convergence = loose`, then go on from there.

## Which settings matter

| key | |
|---|---|
| `task` | `opt`: the structure only. `opt+freq`: also the vibrations |
| `method`, `basis` | Structures need less than energies. Optimise in `def2-svp`, then compute the energy of `final.xyz` in `def2-tzvp`, see [Choosing a method](02-choosing-a-method.md) |
| `opt_convergence` | `normal` is enough for energies, `tight` for frequencies and accurate distances, `loose` for a first look |
| `grid` | accuracy of the numerical integration of the functional, 1 to 5 (3). For reliable low frequencies take `grid = 5` together with `freq_cphf_grid = 3`, which keeps the cost down |
| `freq_method` | leave out the line `analytic` with a solvent or a functional with VV10 (such as `wb97m-v`): only finite differences, `fd`, work there |

## Where it misleads

- **"Optimised" does not mean "minimum".** A symmetric structure feels no force that breaks its symmetry. Ammonia that starts flat, [flat.xyz](examples/05-geometry-optimisation/flat.xyz),
  stays flat. Push one atom out of the plane by hand, [pushed.xyz](examples/05-geometry-optimisation/pushed.xyz), and it finds the pyramid.
- **You get the minimum next to your start, not the lowest one.** Turn the O-H bond of ethanol to the side,
  [gauche.xyz](examples/05-geometry-optimisation/gauche.xyz), and you get another conformer. With this method it is even 0.2 kcal/mol lower.

```sh
dusk_cli job.inp xyz=flat.xyz out=flat.json
dusk_cli job.inp xyz=pushed.xyz out=pushed.json
dusk_cli job.inp xyz=gauche.xyz out=gauche.json
```

The three in this order, [flat.out](examples/05-geometry-optimisation/flat.out):

```text
  total energy          -56.500696 hartree (dispersion -0.000647 included)
...
  lowest frequencies    -830.5, 1514.8, 1514.8 cm^-1
...
finished normally: this is not a minimum but a transition state (one imaginary frequency)
...
  total energy          -56.510161 hartree (dispersion -0.000670 included)
...
finished normally: this is a minimum
...
  total energy          -154.929672 hartree (dispersion -0.005873 included)
```

- **"NOT CONVERGED" after `opt_max_steps` (100) steps:** `final.xyz` then holds the last structure. Look at it. If it makes sense, start again from it.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [geometry optimisation](../user-guide.md#geometry-optimisation-2026-12-18), [frequencies and thermochemistry](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19); how the optimiser works: [geomopt.md](../geomopt.md)
- How the atoms are moved: R. Lindh and others, [doi:10.1016/0009-2614(95)00646-L](https://doi.org/10.1016/0009-2614%2895%2900646-L);
  C. Peng and others, [doi:10.1002/(SICI)1096-987X(19960115)17:1<49::AID-JCC5>3.0.CO;2-0](https://doi.org/10.1002/%28SICI%291096-987X%2819960115%2917%3A1%3C49%3A%3AAID-JCC5%3E3.0.CO%3B2-0)
- When to stop: L.-P. Wang, C. Song, [doi:10.1063/1.4952956](https://doi.org/10.1063/1.4952956); D4: E. Caldeweyher and others, [doi:10.1063/1.5090222](https://doi.org/10.1063/1.5090222);
  density fitting: F. Weigend, [doi:10.1002/jcc.20702](https://doi.org/10.1002/jcc.20702)

---
Previous: [Radicals, metal complexes, hard cases](04-radicals-and-metals.md) | [Contents](README.md) | Next: [Frequencies and thermochemistry](06-frequencies-and-thermochemistry.md)
