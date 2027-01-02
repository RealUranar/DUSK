# Transition states from one structure

## What for

What can this molecule do? This page has three ways to find out, from the quickest to the most thorough:

| you have | task | you get |
|---|---|---|
| a guess of the transition state | `saddle` | the exact one, and the two minima it joins |
| only the molecule | `ts` | a list of its reactions, with the barriers |
| one or two structures and time | `explore` | the network of minima and transition states around them |

If you know start and end of one reaction, take [Reaction paths](08-reaction-paths.md). It needs no guess.

## Example to copy: improve a guess

Hydrogen cyanide, HCN, can become HNC if its hydrogen walks around. In [hcn.xyz](examples/09-transition-states/hcn.xyz) it is drawn half way. The input file is
[job.inp](examples/09-transition-states/job.inp):

```ini
xyz          = hcn.xyz                 # a guess of the transition state
task         = saddle+freq             # climb to the exact one, then go down on both sides
method       = b3lyp                   # functional
dispersion   = d4                      # adds the dispersion energy that b3lyp lacks
basis        = def2-svp                # basis set of the search
aux_basis    = def2-universal-jkfit    # density fitting: faster, the error is negligible
convergence  = tight                   # accurate energies, so that the forces are accurate
freq_method  = analytic                # faster than finite differences
path_workers = 4                       # so many structures at the same time
path_files   = job                     # write job.path.json, job.ts.xyz, job.ts0.freq.molden, ...
out          = job.json                # all results
```

```sh
dusk_cli job.inp
```

![HCN, the transition state and HNC](pictures/hcn.svg)

## What comes out

[job.out](examples/09-transition-states/job.out), shortened:

```text
  barrier from one side 47.9 kcal/mol, free energy 43.3 at 298 K
  from the other side   34.2 kcal/mol, free energy 29.9 at 298 K
  imaginary frequencies 1, lowest frequencies -1131.5, 2091.2, 2624.0 cm^-1
  files                 job.json, job.*
finished normally: transition state found
```

DUSK cannot know which side you call the start, so it gives the barrier from both: 47.9 kcal/mol from HCN, 34.2 from HNC. There is exactly one imaginary frequency, as it must be.
`job.ts.xyz` has the transition state, `job.ts0.freq.molden` its vibrations, `job.path.json` the two minima with their structures. **Look at the minima**: they say which reaction this is.

## Which reactions start here?

Formaldehyde, [formaldehyde.xyz](examples/09-transition-states/formaldehyde.xyz), without any guess. As one line:

```sh
dusk_cli xyz=formaldehyde.xyz task=ts+freq ts_max_barrier=90 method=b3lyp dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight freq_method=analytic path_workers=4 path_files=ts out=ts.json
```

[ts.out](examples/09-transition-states/ts.out), shortened:

```text
Transition states out of this minimum below 90 kcal/mol: 2 (electronic energies; half-life at 298 K from the barrier alone)
  no  barrier  reaction  half-life  what happens (kcal/mol)
   1     84.5      10.5  3e+41 years forms H3-H4; breaks C1-H3, C1-H4
   2     87.3      54.0  3e+43 years forms O2-H...; breaks C1-H...
...
finished normally: 2 transition states found
```

The first reaction splits the molecule into H2 and CO, the second moves a hydrogen to the oxygen. The half-lives say that neither happens at room temperature.
Numbers as in H3 are the places of the atoms in the file.

Do you suspect one reaction? Name the distances that change, and DUSK climbs along them. Here atoms 3 and 4, the two hydrogen atoms, come together:

```sh
dusk_cli job.inp xyz=formaldehyde.xyz saddle_from=minimum "saddle_along=3,4" path_files=along out=along.json
```

## The whole neighbourhood

`task = explore` goes on from every minimum it finds. It costs many times more: take a fast functional and a small molecule. Here hydroxycarbene,
[carbene.xyz](examples/09-transition-states/carbene.xyz), becomes formaldehyde. The input file is [explore.inp](examples/09-transition-states/explore.inp):

```ini
xyz            = carbene.xyz             # from here
xyz_end        = formaldehyde.xyz        # to there; without this line: everything around the start
task           = explore                 # the best way, other ways, and what lies beside them
ts_max_barrier = 40                      # kcal/mol above the start; higher ones are not looked for
method         = pbe                     # no exact exchange: fast, for a first look
grids          = DuskGrid2               # the normal grids
basis          = def2-svp
aux_basis      = def2-universal-jkfit
convergence    = tight
path_workers   = 4                       # so many structures at the same time
out            = explore.json            # all results
```

```sh
dusk_cli explore.inp
```

[explore.out](examples/09-transition-states/explore.out), a table of the transition states found, shortened:

```text
Minima: ... Transition states below 40 kcal/mol: ... (kcal/mol above minimum 0; G at 298 K)
  ts  from   to         E        G  E(from)    E(to)  imaginary/cm-1  what happens
   1     1  ...      23.2     18.4    -55.5    -41.4           -1785  forms H3-H4; breaks C1-H3, C1-H4
   0     0    1      26.5     22.9      0.0    -55.5           -1827  forms C1-H4; breaks O2-H4
 ...     0  ...      31.9     29.1      0.0      5.3             ...  conformer change
...
Route 1, barrier 26.5: 0 -(ts 0)- 1
```

![The energies of all minima and transition states](pictures/explore.svg)

One line per transition state: the two minima it joins, its energy and free energy, the energies of the two minima, and the bonds that change. `ts 0` is the way asked for. The last one turns the O-H bond.
`ts 1` starts from the *product*: formaldehyde, at -55.5, falls apart into H2 and CO, and the barrier for that is 23.2 + 55.5 = 78.7 kcal/mol.

## Which settings matter

| key | |
|---|---|
| `ts_max_barrier` | where to stop looking, in kcal/mol (60). Every 1.4 kcal/mol make a reaction ten times slower at room temperature; above about 30 nothing happens there |
| `ts_directions`, `path_explore` | look further: more pairs of atoms (16), more soft motions (2) |
| `ts_trivial = true` | also lists rotations of CH3 and the like, which are left out otherwise |
| `saddle_from`, `saddle_along` | start from a minimum, and along which distances (`"2,7/3,7"`), angles or dihedrals |

## Where it misleads

> [!IMPORTANT]
> **The list is a selection, never a proof.** That a reaction is missing does not mean that it is impossible. Ask for it with `saddle_along`, or with both structures on [page 8](08-reaction-paths.md).

- **A poor guess leads to another reaction.** Then the minima on both sides are not those you expected. Draw the forming and breaking bonds about 30 % longer than normal ones.
- **Reactions with a second molecule** need it in the structure, for example the water that carries a proton.
- **Bonds that break into two radicals** have no transition state in a closed-shell calculation, or a wrong one. See [page 4](04-radicals-and-metals.md).

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [the keys of a search](../user-guide.md#13-command-line-driver); how it works, and what it costs: [reaction-path.md](../reaction-path.md)
- Steps to the transition state: J. M. Bofill, [doi:10.1002/jcc.540150102](https://doi.org/10.1002/jcc.540150102)
- The model of the energy: O.-P. Koistinen and others, [doi:10.1021/acs.jctc.9b00692](https://doi.org/10.1021/acs.jctc.9b00692)

---
Previous: [Reaction paths](08-reaction-paths.md) | [Contents](README.md) | Next: [Correlated methods](10-correlated-methods.md)
