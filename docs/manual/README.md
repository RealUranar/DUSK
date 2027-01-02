# The DUSK manual

DUSK computes energies, structures, vibrations, reaction paths and spectra of molecules with density functional theory,
Hartree-Fock and correlated methods. This manual is ordered by what you want to do. It is written for chemists: you should
know what a functional and a basis set are, nothing more.

- **New here?** [Getting started](01-getting-started.md) takes you to your first energy.
- **You have a task:** [I want to ...](i-want-to.md) leads from the task to the keys and the page.
- **You have a key:** [All keys](keys.md) has every setting with its default, from A to Z.
- **You are curious:** [Why is DUSK fast?](why-dusk-is-fast.md) explains what it does differently, and where it is not faster.

After the first page each page stands on its own.

| | page | the question it answers |
|---|---|---|
| 1 | [Getting started](01-getting-started.md) | How do I get DUSK, compute an energy and read the result? |
| 2 | [Choosing a method](02-choosing-a-method.md) | Which functional, basis set, grid and density fitting? |
| 3 | [DFT and Hartree-Fock](03-dft-and-hartree-fock.md) | Hybrids, dispersion, solvent, heavy elements |
| 4 | [Radicals, metal complexes, hard cases](04-radicals-and-metals.md) | What if there are unpaired electrons, or it does not converge? |
| 5 | [Geometry optimisation](05-geometry-optimisation.md) | What does the molecule look like, and is it a minimum? |
| 6 | [Frequencies and thermochemistry](06-frequencies-and-thermochemistry.md) | Vibrations, enthalpies, free energies |
| 7 | [Scans](07-scans.md) | How does the energy change along one bond, angle or dihedral? |
| 8 | [Reaction paths](08-reaction-paths.md) | How does A turn into B, and how high is the barrier? |
| 9 | [Transition states from one structure](09-transition-states.md) | Which reactions start from this molecule? |
| 10 | [Correlated methods](10-correlated-methods.md) | MP2, double hybrids, CCSD(T): when, and at what cost? |
| 11 | [CASCI and full CI](11-casci-and-full-ci.md) | What if one determinant is not enough? |
| 12 | [Excited states](12-excited-states.md) | Where does the molecule absorb? |
| 13 | [Force field and forces from outside](13-force-field-and-outside-forces.md) | Clean up a rough structure, search with a cheap potential |
| 14 | [Densities and orbitals](14-densities-and-orbitals.md) | Charges, dipoles, files for other programs |
| 15 | [Coming from ORCA](15-coming-from-orca.md) | Which keyword is which? |
| 16 | [Troubleshooting](16-troubleshooting.md) | What does this message mean? |

## How the pages are built

Every page has the same parts in the same order: what it is for, an example to copy, what comes out, which settings matter,
where it misleads, further reading.

The files of every example are in [examples](examples), one folder per page. Copy `examples` as a whole, run the commands of a page
in its folder, then put in your own molecule. All examples are small: each takes less than two minutes on four processor cores.

- **Input files** have one `key = value` per line. Everything after a `#` is a comment.
- **Output** is shortened. `...` means that something was left out, and numbers are rounded.
- **For programmers** there are short programs in C++ and Python at the end of an example. Skip them if you do not write programs.

The examples are checked: [tools/check_manual.py](../../tools/check_manual.py) runs them as they are printed and compares the numbers.

Every function of the library, and the details of every method, are in the reference, the [user guide](../user-guide.md).
