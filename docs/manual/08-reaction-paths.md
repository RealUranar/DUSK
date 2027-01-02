# Reaction paths

## What for

You know the starting material and the product, and want to know how one becomes the other: over which transition state, and how high
the barrier is. DUSK needs the two structures and no guess of the transition state. It optimises both, searches the transition
state between them (and further minima, if there are any on the way), and walks down from it on both sides to see that it really connects the two.

If you know only the starting material, see page 9, Transition states from one structure *(to come)*.

## Example to copy

A hydrogen atom moves from oxygen to carbon: vinyl alcohol becomes acetaldehyde. The two structures are
[start.xyz](examples/08-reaction-paths/start.xyz) and [end.xyz](examples/08-reaction-paths/end.xyz). **Both must list the same atoms in the
same order**: atom 7 is the moving hydrogen in both. A rough structure is enough.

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
freq_method  = analytic                # much faster than finite differences
path_workers = 4                       # so many structures at the same time
path_files   = job                     # write job.path.json, job.path.xyz, job.ts.xyz, ...
out          = job.json                # all results
```

The second command is a small script for the result, [barrier.py](examples/08-reaction-paths/barrier.py). It prints energies in kcal/mol:

```sh
dusk_cli job.inp
python3 barrier.py job.path.json
```

## What comes out

[job.out](examples/08-reaction-paths/job.out):

```text
connected
                E        G   (kcal/mol, relative to minimum 0)
minimum  0     0.0      0.0
minimum  1   -11.1    -12.2
ts       0    57.2     53.1   between 0 and 1, -2156 cm^-1
path: 0.0 1.0 4.5 11.2 22.3 40.4 57.3 36.1 7.7 -6.6 -10.5 -11.0 -11.2
```

- `connected`: a way from start to end was found, and the transition states on it lead to the minima they should.
- Minimum 0 is the start, minimum 1 the end, both after optimisation.
- `ts 0` is the transition state. The **barrier** is 57.2 kcal/mol as an energy (`E`) and 53.1 as a free energy (`G`) at 298 K. Rates follow
  from the free energy.
- A transition state has **exactly one imaginary frequency**, here 2156 cm⁻¹ (printed with a minus sign). It is the motion of the reaction.
- `path` is the energy along the way. These points come from a model that DUSK fits to its calculations; the transition state itself is computed.

Files to look at: `job.ts.xyz` (transition states) and `job.path.xyz` (the whole way, plays as a film) open in most molecule viewers;
`job.ts0.freq.molden` has the vibrations. Always look at the imaginary one: do the right atoms move?

**In one line**; the same job with another functional; and **for programmers** in C++, [path.cpp](examples/08-reaction-paths/path.cpp), with PBE and
without dispersion (the Python interface has no path search):

```sh
dusk_cli xyz=start.xyz xyz_end=end.xyz task=path+freq method=b3lyp dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight freq_method=analytic path_workers=4 path_files=job out=job.json
dusk_cli job.inp method=pbe path_files=pbe out=pbe.json
python3 barrier.py pbe.path.json
manual_path start.xyz end.xyz
```

The barrier of PBE is 7 kcal/mol lower, [pbe.out](examples/08-reaction-paths/pbe.out):

```text
ts       0    49.9     45.9   between 0 and 1, -1971 cm^-1
...
connected, 50.0 kcal/mol
```

## More than one way

`task = explore` also looks for other ways, and for reactions that lead elsewhere. It costs many times more: take a fast functional and a small molecule.
Here hydroxycarbene, [carbene.xyz](examples/08-reaction-paths/carbene.xyz), becomes formaldehyde,
[formaldehyde.xyz](examples/08-reaction-paths/formaldehyde.xyz). The input file is [explore.inp](examples/08-reaction-paths/explore.inp):

```ini
xyz            = carbene.xyz             # from here
xyz_end        = formaldehyde.xyz        # to there
task           = explore                 # the best way, then other ways and what lies beside them
ts_max_barrier = 40                      # kcal/mol above the start; higher ones are not looked for
method         = pbe                     # no exact exchange: fast, for a first look
basis          = def2-svp
aux_basis      = def2-universal-jkfit
convergence    = tight
path_workers   = 4                       # so many structures at the same time
out            = explore.json            # the table below then goes to the screen
```

```sh
dusk_cli explore.inp
```

[explore.out](examples/08-reaction-paths/explore.out), a table of all transition states found:

```text
Minima: 6. Transition states below 40 kcal/mol: 3 (kcal/mol above minimum 0; G at 298 K)
  ts  from   to         E        G  E(from)    E(to)  imaginary/cm-1  what happens
   1     1    3      23.2     18.4    -55.5    -41.4           -1785  forms H3-H4; breaks C1-H3, C1-H4
   0     0    1      26.5     22.9      0.0    -55.5           -1827  forms C1-H4; breaks O2-H4
   4     0    4      31.9     29.1      0.0      5.3           -1548  conformer change
Route 1, barrier 26.5: 0 -(ts 0)- 1
connected; ...
```

One line per transition state: the two minima it joins, its energy and free energy, the energies of the two minima, and the bonds that change. `ts 0` is the
way asked for. `ts 4` turns the O-H bond (another conformer). `ts 1` starts from the *product*: formaldehyde, at -55.5, falls apart into H2 and CO, and the barrier for
that is 23.2 + 55.5 = 78.7 kcal/mol.

## Which settings matter

| key | |
|---|---|
| `task` | `path+freq`, or `path` without the vibrations |
| `method` | decides the barrier. Hybrids such as `b3lyp` are usually better here than functionals without exact exchange |
| `path_workers` | structures computed at the same time. The number of processor cores is a good choice for small molecules |
| `path_explore = 3` | starts from three different paths: slower, less likely to miss a lower way |
| `ts_max_barrier` | `explore` only: where to stop looking, in kcal/mol |

## Where it misleads

- **The way found is not proven to be the lowest.** Other mechanisms may exist. Use `path_explore` or `explore`, and your chemical knowledge.
- **Your end structures are optimised first** (not with `path_optimize_ends = false`). If one falls into another conformer or reacts on the spot, the path belongs to the new structure. Look at it.
- **The order of the atoms decides the reaction.** If two hydrogen atoms have changed places between the two files, DUSK looks for a different reaction.
- **Bonds that break into radicals** need unpaired electrons: a closed-shell calculation, the default, describes them wrongly. See page 4 *(to come)*.
- **`connected` is false, exit code 1:** no complete way was found. `message` says why. What was found until then is in the files.
- **The barrier is only as good as functional and basis set.** For a number you want to publish, recompute the energies of the structures in
  `job.path.json` with a larger basis, for example `def2-tzvp`.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [the keys of a path search](../user-guide.md#13-command-line-driver); how the search works: [reaction-path.md](../reaction-path.md)
- The model of the energy: O.-P. Koistinen and others, [doi:10.1021/acs.jctc.9b00692](https://doi.org/10.1021/acs.jctc.9b00692)
- The first path: X. Zhu, K. C. Thompson, T. J. Martinez, [doi:10.1063/1.5090303](https://doi.org/10.1063/1.5090303); steps to the transition state:
  J. M. Bofill, [doi:10.1002/jcc.540150102](https://doi.org/10.1002/jcc.540150102)
- How good functionals are for barriers: L. Goerigk and others, [doi:10.1039/C7CP04913G](https://doi.org/10.1039/C7CP04913G)
