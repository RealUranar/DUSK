# Geometry optimisation

## What for

DUSK moves the atoms until the energy is as low as it gets nearby: until no force is left on any atom. You need this
before you report bond lengths, before you compute frequencies, free energies or spectra, and for every structure whose energies you compare. The result is a *minimum* only if all vibrations have a real frequency. The example checks that in the same run.

## Example to copy

Ethanol, drawn by hand in [ethanol.xyz](examples/05-geometry-optimisation/ethanol.xyz). Use this input file,
[job.inp](examples/05-geometry-optimisation/job.inp), as a template for your own molecule:

```ini
xyz             = ethanol.xyz             # where the search starts
task            = opt+freq                # find the minimum, then compute the vibrations there
method          = b3lyp                   # functional
dispersion      = d4                      # adds the dispersion energy that b3lyp lacks
basis           = def2-svp                # small, good enough for most structures
aux_basis       = def2-universal-jkfit    # density fitting: faster, the error is negligible
convergence     = tight                   # accurate energies, so that the forces are accurate
opt_convergence = tight                   # stop only when the forces are very small
freq_method     = analytic                # much faster than finite differences
opt_xyz         = final.xyz               # the optimised structure
opt_trajectory  = steps.xyz               # every structure on the way there
out             = job.json                # all results
```

```sh
dusk_cli job.inp
python3 -m json.tool job.json
```

## What comes out

[job.out](examples/05-geometry-optimisation/job.out), shortened:

```text
    "optimization": {
        "converged": true,
...
        "energy": -154.929359,
...
    "frequencies": {
...
        "imaginary": 0,
        "frequencies": [
            258.5,
...
            3827.2
...
        "thermo": {
...
            "zpe": 0.079598,
...
            "h": -154.844544,
            "s": 0.000102549,
            "g": -154.875119
...
    "energy": -154.923513,
...
    "energy_with_dispersion": -154.929359
```

- `optimization` / `converged`: `true` means that a structure without forces was found. It is in `final.xyz`.
- `imaginary` is the number of imaginary frequencies. **0: this is a minimum.** 1: it is the top of a barrier between two minima.
- `frequencies` are the vibrations in cm⁻¹, an imaginary one with a minus sign.
- `thermo` holds the thermochemistry at 298.15 K and 1 atm, in hartree: `zpe` is the energy of the vibrations at 0 K, `h` the enthalpy and `g` the
  free energy of the molecule. `h` and `g` contain the electronic energy.
- `energy_with_dispersion` is the energy that was minimised. `energy` alone is B3LYP without D4.

`steps.xyz` has every structure on the way, with energy and forces in the comment lines. Most molecule viewers play it as a film.

**In one line**, without the files of the structures, and **for programmers** in C++,
[optimise.cpp](examples/05-geometry-optimisation/optimise.cpp), and in Python, [optimise.py](examples/05-geometry-optimisation/optimise.py):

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

## Which settings matter

| key | |
|---|---|
| `task` | `opt`: the structure only. `opt+freq`: also the vibrations, which often cost more than the optimisation |
| `method`, `basis` | Structures need less than energies. Optimise in `def2-svp` or `def2-tzvp`, then compute the energy of `final.xyz` in a larger basis |
| `dispersion` | `d4` or `d3bj`; matters most where parts of a molecule touch without a bond |
| `opt_convergence` | `normal` is enough for energies, `tight` for frequencies and accurate distances, `loose` for a first look |
| `grid` | accuracy of the numerical integration of the functional, 1 to 5 (3). For reliable low frequencies take `grid = 5` together with `freq_cphf_grid = 3`, which keeps the cost down |

Density fitting (`aux_basis`) and `freq_method = analytic` save time and change almost nothing. VV10 functionals (such as `wb97m-v`) and solvents have no
analytic frequencies: leave that line out.

## Where it misleads

- **"Converged" does not mean "minimum".** A symmetric structure feels no force that breaks its symmetry. Ammonia that starts
  flat, [flat.xyz](examples/05-geometry-optimisation/flat.xyz), stays flat. Push one atom out of the plane by hand,
  [pushed.xyz](examples/05-geometry-optimisation/pushed.xyz), and it finds the pyramid.
- **You get the minimum next to your start, not the lowest one.** Turn the O-H bond of ethanol to the side,
  [gauche.xyz](examples/05-geometry-optimisation/gauche.xyz), and you get another conformer. With this method it is even 0.2 kcal/mol lower.

```sh
dusk_cli job.inp xyz=flat.xyz out=flat.json
python3 -m json.tool flat.json
dusk_cli job.inp xyz=pushed.xyz out=pushed.json
python3 -m json.tool pushed.json
dusk_cli job.inp xyz=gauche.xyz out=gauche.json
python3 -m json.tool gauche.json
```

The energies and the imaginary frequencies of the three, [flat.out](examples/05-geometry-optimisation/flat.out):

```text
        "energy": -56.50070,
...
        "imaginary": 1,
        "frequencies": [
            -830.5,
...
        "energy": -56.51016,
...
        "imaginary": 0,
...
        "energy": -154.92967,
```

- **No convergence after `opt_max_steps` (100) steps, exit code 1:** `final.xyz` then holds the last structure. Look at it. If it makes sense, start again from it.
- **Energies of different structures need the same settings**, the grid included. Do not compare an energy with D4 to one without.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [geometry optimisation](../user-guide.md#geometry-optimisation-2026-12-18),
  [frequencies and thermochemistry](../user-guide.md#hessian-frequencies-thermochemistry-2026-12-19); how the optimiser works: [geomopt.md](../geomopt.md)
- How the atoms are moved: R. Lindh and others, [doi:10.1016/0009-2614(95)00646-L](https://doi.org/10.1016/0009-2614%2895%2900646-L);
  C. Peng and others, [doi:10.1002/(SICI)1096-987X(19960115)17:1<49::AID-JCC5>3.0.CO;2-0](https://doi.org/10.1002/%28SICI%291096-987X%2819960115%2917%3A1%3C49%3A%3AAID-JCC5%3E3.0.CO%3B2-0)
- Convergence criteria: L.-P. Wang, C. Song, [doi:10.1063/1.4952956](https://doi.org/10.1063/1.4952956)
- D4: E. Caldeweyher and others, [doi:10.1063/1.5090222](https://doi.org/10.1063/1.5090222); density fitting: F. Weigend, [doi:10.1002/jcc.20702](https://doi.org/10.1002/jcc.20702)
