# Scans

## What for

A scan changes one bond, one angle or one dihedral step by step and computes the energy at every step. It shows how a molecule turns, how stiff it is, where its conformers are, and roughly how high the barrier between them is. In a *relaxed* scan all other atoms find their best place at every step. In a *rigid* scan they keep their shape.

## Example to copy

How does hydrogen peroxide, [h2o2.xyz](examples/07-scans/h2o2.xyz), turn around its O-O bond? The input file is [job.inp](examples/07-scans/job.inp):

```ini
xyz          = h2o2.xyz                # where the scan starts
task         = scan                    # one coordinate step by step, all others relax
scan_atoms   = 3,1,2,4                 # the dihedral H-O-O-H: numbers of the atoms in the file, from 1
scan_from    = 0                       # degrees
scan_to      = 180
scan_points  = 13                      # both ends included: a step of 15 degrees
method       = b3lyp                   # functional
dispersion   = d4                      # adds the dispersion energy that b3lyp lacks
basis        = def2-svp                # enough for the shape of the curve
aux_basis    = def2-universal-jkfit    # density fitting: faster, the error is negligible
convergence  = tight                   # accurate energies, so that the forces are accurate
scan_xyz     = scan.xyz                # all structures, plays as a film
out          = job.json                # all results
```

The second command is a small script, [scan.py](examples/07-scans/scan.py), that prints the curve in kcal/mol:

```sh
dusk_cli job.inp
python3 scan.py job.json
```

![Hydrogen peroxide with the numbers of its atoms, and the curve](pictures/h2o2-scan.svg)

## What comes out

[job.out](examples/07-scans/job.out), shortened:

```text
  scan                  13 structures from 0 to 180 degrees
  lowest energy         -151.424188 hartree at 120 degrees
  highest energy        8.3 kcal/mol above it at 0 degrees
  files                 job.json, scan.xyz
finished normally: every structure is converged
    0.00     8.29  *********************************
   15.00     7.87  *******************************
   30.00     6.70  ***************************
...
  105.00     0.17  *
  120.00     0.00
...
  180.00     0.54  **
```

- The molecule is neither flat nor straight: its two O-H bonds stand at about 120 degrees to each other.
- At 180 degrees (*trans*) there is a low hill of 0.5 kcal/mol, at 0 degrees (*cis*) a high one of 8.3. A hill below about 1 kcal/mol does not hold a molecule at room temperature.
- `scan.xyz` has all structures and plays as a film. `job.json` has values, energies and structures.
- For an exact minimum optimise the structure nearest to it, for example with `task = opt+freq`, see [page 5](05-geometry-optimisation.md).

## What can be scanned

`scan_atoms` takes the numbers of the atoms in the file, counted from 1:

| | atoms | `scan_from` and `scan_to` in |
|---|---|---|
| a distance | 2, `scan_atoms = 1,2` | angstrom |
| an angle | 3, the vertex in the middle: `scan_atoms = 3,1,2` | degrees |
| a dihedral | 4, the axis in the middle: `scan_atoms = 3,1,2,4` | degrees |

**Ammonia turned inside out.** The four atoms of a dihedral need not be a chain. In [ammonia.xyz](examples/07-scans/ammonia.xyz) the dihedral 2,1,3,4 (H-N-H-H) says how far the nitrogen is out of the plane of the hydrogen atoms: at 180 degrees the molecule is flat. `scan_saddle` goes on from the highest point to the exact transition state:

```sh
dusk_cli job.inp xyz=ammonia.xyz "scan_atoms=2,1,3,4" scan_from=115 scan_to=245 scan_points=11 scan_saddle=true scan_xyz=ammonia.scan.xyz out=ammonia.json
```

[ammonia.out](examples/07-scans/ammonia.out), shortened:

```text
  scan                  11 structures from 115 to 245 degrees
  lowest energy         -56.509967 hartree at ... degrees
  highest energy        5.8 kcal/mol above it at 180 degrees
  barrier from one side 5.9 kcal/mol
  from the other side   5.9 kcal/mol
...
finished normally: transition state found
```

## Relaxed or rigid

Biphenyl, [biphenyl.xyz](examples/07-scans/biphenyl.xyz), is flat at 0 degrees and has its rings perpendicular at 90. Both ways in one line each, with PBE because 22 atoms times seven structures add up:

```sh
dusk_cli xyz=biphenyl.xyz task=scan "scan_atoms=2,1,12,13" scan_from=0 scan_to=90 scan_points=7 method=pbe dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight out=relaxed.json
dusk_cli xyz=biphenyl.xyz task=scan "scan_atoms=2,1,12,13" scan_from=0 scan_to=90 scan_points=7 scan_relax=false method=pbe dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight out=rigid.json
python3 scan.py relaxed.json
python3 scan.py rigid.json
```

First the relaxed curve, then the rigid one, [biphenyl.out](examples/07-scans/biphenyl.out):

```text
    0.00     1.29  *****
   15.00     0.70  ***
   30.00     0.00
   45.00     0.09
   60.00     1.04  ****
   75.00     2.21  *********
   90.00     2.73  ***********
    0.00     1.35  *****
   15.00     0.87  ***
   30.00     0.00
   45.00     0.01
   60.00     0.99  ****
   75.00     2.09  ********
   90.00     2.51  **********
```

![Biphenyl, relaxed and rigid](pictures/biphenyl-scan.svg)

The rigid scan costs a fraction of the time and is good enough here. Where parts of a molecule bump into each other, its hills come out far too high. Between two molecules it is the usual way: they move apart as rigid bodies, and the curve
shows how strongly they hold each other.

## Which settings matter

| key | |
|---|---|
| `scan_points` | number of structures, both ends included (11). For a dihedral a step of 15 degrees or less |
| `scan_relax = false` | rigid: fast, for a first look and for stiff molecules |
| `scan_back = true` | also scans backwards and keeps the lower energy of each step. Use it when the curve has a jump |
| `scan_xyz` | file for all structures |

## Where it misleads

> [!WARNING]
> **The highest point of a scan is not the transition state.** It lies close to it only if the coordinate you chose is the motion of the reaction. Use `scan_saddle = true`, or [page 8](08-reaction-paths.md).

- **Jumps in the curve** mean that another part of the molecule turned over on the way. Look at the film, and try `scan_back = true`.
- **The method decides small differences.** The best calculations for biphenyl give 1.9 kcal/mol at 0 and 2.0 at 90 degrees. PBE gets both hills wrong, one too low and one too high.
- **Stretching a bond until it breaks** needs unpaired electrons, see [page 4](04-radicals-and-metals.md).

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [the keys of a scan](../user-guide.md#13-command-line-driver); how it works: [reaction-path.md](../reaction-path.md)
- Biphenyl: M. P. Johansson, J. Olsen, [doi:10.1021/ct800182e](https://doi.org/10.1021/ct800182e)

---
Previous: [Frequencies and thermochemistry](06-frequencies-and-thermochemistry.md) | [Contents](README.md) | Next: [Reaction paths](08-reaction-paths.md)
