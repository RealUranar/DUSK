# Densities and orbitals

## What for

Where are the electrons? This page covers dipole moments, charges of atoms, pictures of orbitals, and the files that other programs need to go on from a DUSK calculation.

## Example to copy

Formamide, [formamide.xyz](examples/14-densities-and-orbitals/formamide.xyz), with the input file [job.inp](examples/14-densities-and-orbitals/job.inp):

```ini
xyz          = formamide.xyz           # an optimised structure
method       = b3lyp                   # functional
basis        = def2-tzvp               # larger than for the optimisation
aux_basis    = def2-universal-jkfit    # density fitting: faster, the error is negligible
eeq          = true                    # also charges that need no wavefunction
molden       = orbitals.molden         # all orbitals, for a viewer
out          = job.json                # all results
```

The second command is a small script, [charges.py](examples/14-densities-and-orbitals/charges.py), that prints the charges:

```sh
dusk_cli job.inp
python3 charges.py job.json
```

## What comes out

[job.out](examples/14-densities-and-orbitals/job.out), shortened:

```text
  dipole moment         3.96 debye
  HOMO and LUMO         -7.38 and 0.25 eV
  files                 job.json, orbitals.molden
finished normally
atom   Z  mulliken       eeq
   1   6      0.19      0.25
   2   8     -0.33     -0.34
   3   7     -0.39     -0.63
   4   1      0.05      0.14
   5   1      0.24      0.30
   6   1      0.24      0.28
```

- **The dipole moment** can be measured (3.7 debye for formamide) and hardly depends on the basis set. In `job.json` it stands with its x, y and z components, in atomic units.
- **Charges of atoms cannot be measured.** `mulliken` shares the electrons out by the basis functions of each atom. `eeq` comes from a simple model of the structure alone, the one that D4 uses.
- **`orbitals.molden`** has all orbitals with their energies, the occupied and the empty ones.

Here the HOMO is a lone pair of the oxygen, and the LUMO the antibonding π orbital of the C=O bond:

![HOMO and LUMO of formamide, 0.4 angstrom above the plane of the molecule](pictures/formamide.svg)

## Charges and the basis set

The same molecule with diffuse functions, as one line:

```sh
dusk_cli xyz=formamide.xyz method=b3lyp basis=aug-cc-pvtz aux_basis=def2-universal-jkfit eeq=true out=diffuse.json
python3 charges.py diffuse.json
```

[diffuse.out](examples/14-densities-and-orbitals/diffuse.out), shortened:

```text
  dipole moment         3.93 debye
...
   1   6      0.02      0.25
   2   8     -0.52     -0.34
   3   7     -0.14     -0.63
   4   1      0.43      0.14
   5   1      0.12      0.30
   6   1      0.09      0.28
```

The dipole moment is the same, so the density is, too. But the nitrogen has lost two thirds of its Mulliken charge, and the hydrogen at the carbon suddenly has +0.43. That is not chemistry: diffuse functions of one atom reach over
its neighbours and take their electrons into the count.

## Files for other programs

| you want | key | what it is |
|---|---|---|
| orbitals in a viewer | `molden = orbitals.molden` | the Molden format, which many viewers and analysis programs read |
| a wavefunction for NoSpherA2 | the same file | start NoSpherA2 with `-wfn orbitals.molden` |
| vibrations in a viewer | `freq_molden = modes.molden` | see [page 6](06-frequencies-and-thermochemistry.md) |
| the density matrix | `density_file = density.txt` | text: a line with name and size, then the matrix, row by row |
| forces | `gradient = true` | the derivatives of the energy, in the JSON, in hartree/bohr |
| anything else | `out = job.json` | every number of the run |

```sh
dusk_cli xyz=formamide.xyz basis=def2-svp density_file=density.txt out=density.json
python3 -c "print(*[line[:90] for line in open('density.txt')][:2], sep='\n')"
```

The first two lines of the file, [density.out](examples/14-densities-and-orbitals/density.out):

```text
# dusk_cli densities: AO basis (bite order), row-major, atomic units; total = alpha + beta
density scf total 57
...
```

DUSK does not write Gaussian's `.fchk`, `.wfn` or cube files. Most programs that want one of these can also start from the Molden file.

## Which settings matter

| key | |
|---|---|
| `molden` | holds the orbitals of the SCF, also if `post` runs a correlated method after it |
| `eeq = true` | charges for a quick look at large molecules; they cost nothing |
| `density_file` | all densities of the run, also those of correlated methods and excited states, each under its name |
| `density = relaxed` | dipole and charges of a correlated method, see [page 10](10-correlated-methods.md) |

## Where it misleads

> [!IMPORTANT]
> **Compare Mulliken charges only within one basis set, and never in one with diffuse functions.** To say where charge moves, compare dipole moments, or use a method that divides space instead of basis functions, as NoSpherA2 does.

- **The dipole moment of an ion** depends on the origin of the coordinates. The summary says so.
- **Orbital energies are not ionisation energies.** With functionals the HOMO lies several electronvolts too high. Differences between similar molecules are more useful.
- **The sign of an orbital** has no meaning. Two viewers, or two runs, may show the colours the other way round.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [output](../user-guide.md#9-output), [charges without a wavefunction](../user-guide.md#atomic-charges-without-an-scf-eeq)
- Mulliken charges: R. S. Mulliken, [doi:10.1063/1.1740588](https://doi.org/10.1063/1.1740588); EEQ: E. Caldeweyher and others, [doi:10.1063/1.5090222](https://doi.org/10.1063/1.5090222)
- The Molden format: G. Schaftenaar, J. H. Noordik, [doi:10.1023/A:1008193805436](https://doi.org/10.1023/A:1008193805436)

---
Previous: [Force field and forces from outside](13-force-field-and-outside-forces.md) | [Contents](README.md) | Next: [Coming from ORCA](15-coming-from-orca.md)
