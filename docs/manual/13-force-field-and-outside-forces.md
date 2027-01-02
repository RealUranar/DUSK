# Force field and forces from outside

## What for

Two ways to let something cheaper do the rough work:

- **The force field UFF** is built in. It turns a sketch into a reasonable three-dimensional structure in a fraction of a second, for every element.
- **Another program** can give energies and forces for a reaction search, for example a machine-learned potential. It finds the way; DUSK computes the result with the method you ask for.

## Example to copy: clean up a drawing

2-Propanol, drawn flat on paper with every atom at z = 0, [drawing.xyz](examples/13-force-field-and-outside-forces/drawing.xyz). The input file is [clean.inp](examples/13-force-field-and-outside-forces/clean.inp):

```ini
xyz     = drawing.xyz    # drawn by hand, all atoms in one plane
method  = uff            # a force field: no electrons, no basis set
task    = opt            # let all bonds and angles relax
opt_xyz = clean.xyz      # start here with a real method
out     = uff.json
```

```sh
dusk_cli clean.inp
```

## What comes out

[clean.out](examples/13-force-field-and-outside-forces/clean.out):

```text
  method                uff
  molecule              12 atoms, charge 0, multiplicity 1
  optimisation          converged after 31 steps
  total energy          0.005430 hartree (force field)
  files                 uff.json, clean.xyz
finished normally: the structure is optimised
```

`clean.xyz` has the structure. The energy means nothing: compare it with no other calculation. Is the detour worth it? Here a real optimisation starts once from the cleaned structure and once from the drawing, each in one line:

```sh
dusk_cli xyz=clean.xyz task=opt method=b3lyp dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight opt_xyz=good.xyz out=good.json
dusk_cli xyz=drawing.xyz task=opt method=b3lyp dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight opt_xyz=bad.xyz out=bad.json
```

[compare.out](examples/13-force-field-and-outside-forces/compare.out), shortened:

```text
  optimisation          converged after 6 steps
  total energy          -194.225164 hartree (dispersion -0.010401 included)
...
  optimisation          converged after 26 steps
  total energy          -194.025101 hartree (dispersion -0.010618 included)
...
finished normally: the structure is optimised
```

From the drawing it takes four times as many steps and falls apart into two flat pieces, 125 kcal/mol too high, because symmetry keeps every atom in the plane. The last line cannot know that. UFF pushes the atoms a little out of their places
before it begins, and so leaves the plane.

![The drawing, the structure after UFF, and where the drawing leads without it](pictures/propanol.svg)

## A search with forces from outside

The hydrogen transfer of [page 8](08-reaction-paths.md), from [start.xyz](examples/13-force-field-and-outside-forces/start.xyz) to [end.xyz](examples/13-force-field-and-outside-forces/end.xyz). `path_external` is the command
line of the other program. Here it is `forces_program`, a small example that comes with DUSK and computes with PBE:

```sh
dusk_cli xyz=start.xyz xyz_end=end.xyz task=path+freq path_external="forces_program pbe def2-svp" method=b3lyp dispersion=d4 basis=def2-svp aux_basis=def2-universal-jkfit convergence=tight freq_method=analytic out=path.json
```

[path.out](examples/13-force-field-and-outside-forces/path.out), shortened:

```text
  barrier               57.2 kcal/mol, free energy 53.1 at 298 K
  reaction energy       -11.1 kcal/mol, free energy -12.2 at 298 K
...
finished normally: the two structures are connected
```

This is the barrier of page 8. PBE alone has 50: it only showed the way, and both minima and the transition state were then computed with B3LYP-D4.

**Machine-learned potentials.** The script [dusk_forces.py](../../tools/dusk_forces.py) does the same for models of the MACE family and for every calculator of the Python package ASE. Put it in the place of `forces_program`:

```bash
pip install mace-torch "torch<2.13"                      # once; the model is a file that you download yourself
dusk_cli job.inp path_external="python3 dusk_forces.py --mace MACE-omol-0-extra-large-1024.model"
```

DUSK does not contain such a model. **They have licences of their own**: that of MACE-OMOL-0 allows academic use only. Read it before you start.

**Your own program** reads structures and writes energies and forces, as lines of text in hartree and bohr. The question [question.txt](examples/13-force-field-and-outside-forces/question.txt): number of atoms, charge, multiplicity, then
atomic number and place of each atom:

```text
structure 2 0 1
1 0 0 0
1 0 0 1.6
```

```sh
forces_program hf sto-3g < question.txt
```

The answer, [answer.out](examples/13-force-field-and-outside-forces/answer.out): a greeting, once, then for each question the energy and its derivatives, which are the forces with the opposite sign. [forces_program.cpp](../../examples/forces_program.cpp) has 30 lines:

```text
dusk-forces 1 DUSK hf/sto-3g
energy -1.103141
0 0 -0.099793
0 0 0.099793
```

## Which settings matter

| key | |
|---|---|
| `method = uff` | with `task = opt`. It needs no `basis`, and refuses keys that need electrons |
| `bonds` | which atoms are bonded, and how: `"1-2:1, 2-3:2, 3-4:1.5"`, where 1.5 is aromatic. Needed only if DUSK guesses them wrongly from the distances |
| `path_external` | for `task = path`, `saddle`, `ts` and `explore` |

## Where it misleads

> [!WARNING]
> **What the other program does not see as a reaction is not found.** A potential knows only the chemistry it was trained on. If a search comes back empty, repeat it without `path_external` before you believe it.

- **Charged molecules and radicals** are hard for machine-learned potentials. Compare a few energies with DUSK first.
- **UFF never breaks or forms a bond.** It takes those of the start, so two atoms that lie too close in the drawing are bonded from then on. Look at the result, or give `bonds`.
- **`path_external` runs the command as you wrote it**, with your rights. Do not take one from an input file of unknown origin.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [UFF in DUSK](../geomopt.md#uff-a-force-field-for-rough-structures), [another program for the search](../reaction-path.md)
- UFF: A. K. Rappe and others, [doi:10.1021/ja00051a040](https://doi.org/10.1021/ja00051a040)
- The MACE potentials and their licences: [github.com/ACEsuit/mace-foundations](https://github.com/ACEsuit/mace-foundations)

---
Previous: [Excited states](12-excited-states.md) | [Contents](README.md) | Next: [Densities and orbitals](14-densities-and-orbitals.md)
