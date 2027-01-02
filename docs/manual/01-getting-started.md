# Getting started

## What for

This page takes you from nothing to the first energy of a molecule, and shows how to read what DUSK writes.

**Get DUSK** (Linux; needs git, curl and about 8 GB of disk space). The script fetches its own compiler and changes nothing on your system:

```bash
git clone --recursive https://github.com/RealUranar/DUSK.git dusk
cd dusk
tools/build.sh toolchain ~/dusk-tools              # once: compiler and mathematical libraries
tools/build.sh dusk ~/dusk-tools --no-test         # builds DUSK into build/release
export PATH=$PWD/build/release:$PATH               # so that the shell finds dusk_cli
```

**Windows, macOS**, and building DUSK into your own program: [building.md](../building.md). The commands of this manual work in PowerShell as well; where they say `python3`, type `py` on Windows.

## Example to copy

The energy of one water molecule. Make a folder and save two files in it, with any text editor. The structure, [water.xyz](examples/01-getting-started/water.xyz), has the
number of atoms, a comment, and one line per atom with x, y and z in angstrom:

```text
3
water
O      0.000000     0.000000     0.117790
H      0.000000     0.755453    -0.471161
H      0.000000    -0.755453    -0.471161
```

The input file, [job.inp](examples/01-getting-started/job.inp), says what to compute:

```ini
xyz          = water.xyz    # the structure, in angstrom
charge       = 0            # total charge of the molecule
multiplicity = 1            # number of unpaired electrons plus one
method       = b3lyp        # a density functional; hf is Hartree-Fock
basis        = def2-tzvp    # the basis set
out          = job.json     # the results go into this file
```

Run it in the folder of the two files:

```sh
dusk_cli job.inp
```

## What comes out

A summary on the screen, [job.out](examples/01-getting-started/job.out):

```text
  method                b3lyp, basis def2-tzvp
  molecule              3 atoms, charge 0, multiplicity 1
  SCF                   converged after 8 iterations
  total energy          -76.462910 hartree
  dipole moment         2.08 debye
  HOMO and LUMO         -8.63 and 0.39 eV
  files                 job.json
finished normally
```

> [!IMPORTANT]
> **Read the last line first.** Only if it begins with "finished normally" can you use the numbers above it. If it says "NOT CONVERGED", they mean
> nothing: see [page 4](04-radicals-and-metals.md).

- `total energy` is the energy of the molecule. This is the number you came for.
- `SCF`, the self-consistent field: DUSK improves the orbitals step by step until nothing changes any more. Then they are *converged*.
- HOMO and LUMO are the highest occupied and the lowest empty orbital.

Everything else is in `job.json`. To read it:

```sh
python3 -m json.tool job.json
```

[json.out](examples/01-getting-started/json.out), shortened:

```text
        "orbital_energies": {
            "alpha": [
...
                -0.3171,
                0.0144,
...
        "mulliken_charges": [
            -0.627,
            0.313,
...
    "total_energy": -76.462910
```

`orbital_energies` start with the lowest orbital. Water has 10 electrons in 5 orbitals, so the fifth number is the HOMO. `mulliken_charges` has one
charge per atom, in the order of the file; compare them only in the same basis set. The JSON is in atomic units:
1 hartree = 627.51 kcal/mol = 2625.5 kJ/mol = 27.211 eV for energies, 1 bohr = 0.52918 angstrom for lengths, 1 e bohr = 2.5417 debye for dipole moments.

**In one line.** Every key can also stand on the command line, and then wins over the same key in a file. Without `out` there is no summary, and the JSON goes to
the screen. Put a value with commas or brackets in quotation marks.

```sh
dusk_cli xyz=water.xyz charge=0 multiplicity=1 method=b3lyp basis=def2-tzvp
dusk_cli job.inp method=pbe out=pbe.json
```

**For programmers.** The same energy in C++, [energy.cpp](examples/01-getting-started/energy.cpp), and in Python, [energy.py](examples/01-getting-started/energy.py), which needs DUSK as a [shared library](../../examples/python_ctypes/README.md).
`cmake --build build/release --target manual_snippets` builds the C++ programs of this manual.

```sh
manual_energy water.xyz
python3 energy.py
```

Both print the same, [programs.out](examples/01-getting-started/programs.out):

```text
E = -76.462910 hartree, converged: 1
E = -76.462910 hartree, converged: 1
```

## Which settings matter

| key | |
|---|---|
| `xyz`, `basis` | always needed |
| `method` | without it DUSK runs Hartree-Fock |
| `charge`, `multiplicity` | 0 and 1 if left out. Unpaired electrons also need `reference = uhf` |
| `threads` | number of processor cores; without it DUSK takes all |
| `memory_mb` | memory DUSK may use, in megabytes (8000) |
| `verbosity = 1` | shows every SCF step on the screen; use it together with `out` |

## Where it misleads

- **One energy says nothing.** Only differences do, and only between calculations with the same method, basis set and grid.
- **The same name is not always the same method.** `b3lyp` is the form Gaussian uses; ORCA's B3LYP is called `b3lyp5` here.
- **This run does not move the atoms.** It gives the energy of the structure you put in, however poor that is. See [Geometry optimisation](05-geometry-optimisation.md).
- **`energy` in the JSON has no dispersion in it.** Use `total_energy`, which has everything you asked for.
- **A misspelt key is an error.** Nothing is computed, and the file `out` holds `{"error": "..."}`.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- **Where to go from here:** [I want to ...](i-want-to.md) finds the page of your task, [All keys](keys.md) explains every setting
- User guide: [density functionals](../user-guide.md#4-density-functionals)
- B3LYP: A. D. Becke, [doi:10.1063/1.464913](https://doi.org/10.1063/1.464913); P. J. Stephens and others, [doi:10.1021/j100096a001](https://doi.org/10.1021/j100096a001)
- def2 basis sets: F. Weigend, R. Ahlrichs, [doi:10.1039/b508541a](https://doi.org/10.1039/b508541a); Mulliken charges: R. S. Mulliken, [doi:10.1063/1.1740588](https://doi.org/10.1063/1.1740588)

---
[Contents](README.md) | Next: [Choosing a method](02-choosing-a-method.md)
