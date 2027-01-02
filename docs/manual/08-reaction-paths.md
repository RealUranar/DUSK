# Reaction paths

## What for

You know the starting material and the product, and want to know how one becomes the other: over which transition state, and how high
the barrier is. DUSK needs the two structures and no guess of the transition state. It optimises both, searches the transition
state between them (and further minima, if there are any on the way), and walks down from it on both sides to see that it really connects the two.

If you know only the starting material, see [Transition states from one structure](09-transition-states.md).

## Example to copy

A hydrogen atom moves from oxygen to carbon: vinyl alcohol becomes acetaldehyde. The two structures are
[start.xyz](examples/08-reaction-paths/start.xyz) and [end.xyz](examples/08-reaction-paths/end.xyz). A rough structure is enough.

> [!IMPORTANT]
> **Both files must list the same atoms in the same order.** Atom 7 is the moving hydrogen in both. If two hydrogen atoms have changed places between the two files,
> DUSK looks for a different reaction.

![Vinyl alcohol, the transition state and acetaldehyde](pictures/path-structures.svg)

Use this input file, [job.inp](examples/08-reaction-paths/job.inp), as a template:

```ini
xyz          = start.xyz               # the starting material
xyz_end      = end.xyz                 # the product, its atoms in the same order
task         = path+freq               # find the path, then the vibrations of what was found
method       = b3lyp                   # functional
dispersion   = d4                      # adds the dispersion energy that b3lyp lacks
basis        = def2-svp                # basis set of the search
aux_basis    = def2-universal-jkfit    # density fitting: faster, the error is negligible
convergence  = tight                   # accurate energies, so that the forces are accurate
freq_method  = analytic                # faster than finite differences
path_workers = 4                       # so many structures at the same time
path_files   = job                     # write job.path.json, job.path.xyz, job.ts.xyz, ...
out          = job.json                # all results
```

```sh
dusk_cli job.inp
```

## What comes out

[job.out](examples/08-reaction-paths/job.out):

```text
  method                b3lyp with d4, basis def2-svp
  molecule              7 atoms, charge 0, multiplicity 1
  barrier               57.2 kcal/mol, free energy 53.1 at 298 K
  reaction energy       -11.1 kcal/mol, free energy -12.2 at 298 K
  imaginary frequencies 1, lowest frequencies -2156.2, 571.7, 636.7 cm^-1
  files                 job.json, job.*
finished normally: the two structures are connected
```

- **The last line** says that a way from start to end was found, and that the transition states on it lead to the minima they should.
- The **barrier** is 57.2 kcal/mol as an energy and 53.1 as a free energy at 298 K. Rates follow from the free energy.
- A transition state has **exactly one imaginary frequency**, here 2156 cm⁻¹ (printed with a minus sign). It is the motion of the reaction.

Files to look at: `job.ts.xyz` (transition states) and `job.path.xyz` (the whole way, plays as a film) open in most molecule viewers;
`job.ts0.freq.molden` has the vibrations. Always look at the imaginary one: do the right atoms move?

All numbers are in `job.path.json`. A small script, [barrier.py](examples/08-reaction-paths/barrier.py), prints them in kcal/mol:

```sh
python3 barrier.py job.path.json
```

[barrier.out](examples/08-reaction-paths/barrier.out). Minimum 0 is the start, minimum 1 the end, both after optimisation:

```text
                E        G   (kcal/mol, relative to minimum 0)
minimum  0     0.0      0.0
minimum  1   -11.1    -12.2
ts       0    57.2     53.1   between 0 and 1, -2156 cm^-1
path: 0.0 1.0 4.5 11.2 22.3 40.4 57.3 36.1 7.7 -6.6 -10.5 -11.0 -11.2
```

![The energy along the path](pictures/path-energy.svg)

`path` is the energy along the way. These points come from a model that DUSK fits to its calculations; the transition state itself is computed.

**In one line**; the same job with another functional; and **for programmers** in C++, [path.cpp](examples/08-reaction-paths/path.cpp), with PBE and
without dispersion (the Python interface has no path search):

```sh
dusk_cli xyz=start.xyz xyz_end=end.xyz task=path+freq method=b3lyp dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight freq_method=analytic path_workers=4 path_files=job out=job.json
dusk_cli job.inp method=pbe path_files=pbe out=pbe.json
manual_path start.xyz end.xyz
```

The barrier of PBE is 7 kcal/mol lower, [pbe.out](examples/08-reaction-paths/pbe.out):

```text
  barrier               49.9 kcal/mol, free energy 45.9 at 298 K
...
connected, 50.0 kcal/mol
```

`task = explore` also looks for other ways between the two structures, and for reactions that lead elsewhere: [page 9](09-transition-states.md).

## Which settings matter

| key | |
|---|---|
| `task` | `path+freq`, or `path` without the vibrations |
| `method` | decides the barrier. Hybrids such as `b3lyp` are usually better here than functionals without exact exchange |
| `path_workers` | structures computed at the same time. The number of processor cores is a good choice for small molecules |
| `path_explore = 3` | starts from three different paths: slower, less likely to miss a lower way |
| `path_optimize_ends = false` | the two structures are minima already and stay as they are |

## Where it misleads

> [!WARNING]
> **The way found is not proven to be the lowest.** Other mechanisms may exist. Use `path_explore` or `task = explore`, and your chemical knowledge.

- **Your end structures are optimised first.** If one falls into another conformer or reacts on the spot, the path belongs to the new structure. Look at it.
- **Bonds that break into radicals** need unpaired electrons: a closed-shell calculation, the default, describes them wrongly. See [page 4](04-radicals-and-metals.md).
- **"NOT FOUND":** no complete way was found. The same line says why. What was found until then is in the files.
- **The barrier is only as good as functional and basis set.** For a number you want to publish, recompute the energies of the structures in
  `job.path.json` with a larger basis, for example `def2-tzvp`.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [the keys of a path search](../user-guide.md#13-command-line-driver); how the search works: [reaction-path.md](../reaction-path.md)
- The model of the energy: O.-P. Koistinen and others, [doi:10.1021/acs.jctc.9b00692](https://doi.org/10.1021/acs.jctc.9b00692)
- The first path: X. Zhu, K. C. Thompson, T. J. Martinez, [doi:10.1063/1.5090303](https://doi.org/10.1063/1.5090303); steps to the transition state:
  J. M. Bofill, [doi:10.1002/jcc.540150102](https://doi.org/10.1002/jcc.540150102)
- How good functionals are for barriers: L. Goerigk and others, [doi:10.1039/C7CP04913G](https://doi.org/10.1039/C7CP04913G)

---
Previous: [Scans](07-scans.md) | [Contents](README.md) | Next: [Transition states from one structure](09-transition-states.md)
