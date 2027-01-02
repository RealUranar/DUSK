# CASCI and full CI

## What for

Hartree-Fock, and every method that starts from it, puts the electrons into one fixed set of orbitals (one *determinant*). When a bond breaks, two sets are equally good, and all these methods go wrong together. *Full
CI* takes every possible way to put the electrons into the orbitals: the exact answer in a given basis set, for a handful of electrons. *CASCI* does this only for a few orbitals that matter, the *active space*.

**So far this exists in C++ only.** There is no key for it in `dusk_cli`. If you do not write programs, compile the one of this page and use it as it is. For two electrons far apart
`broken_symmetry` on [page 4](04-radicals-and-metals.md) is often good enough.

## Example to copy

How much energy does it take to turn one half of ethylene by 90 degrees? That breaks the double bond: its two electrons end up alone, one at each carbon. The structures are [flat.xyz](examples/11-casci-and-full-ci/flat.xyz) and
[twisted.xyz](examples/11-casci-and-full-ci/twisted.xyz), the program is [cas.cpp](examples/11-casci-and-full-ci/cas.cpp). Build it in the folder of DUSK:

```bash
cmake --build build/release --target manual_snippets        # makes build/release/manual_cas
```

It takes the structure, the basis set, and three numbers: 7 orbitals stay doubly occupied, the next 2 are active, with 2 electrons in them. That is the double bond and its empty counterpart, written CAS(2,2).

```sh
manual_cas flat.xyz def2-tzvp 7 2 2
manual_cas twisted.xyz def2-tzvp 7 2 2
```

![Ethylene, flat and twisted](pictures/ethylene.svg)

## What comes out

Three states for each structure, the lowest first, [ethylene.out](examples/11-casci-and-full-ci/ethylene.out):

```text
S^2 = 0.00  E = -78.080689 hartree  occupations 1.90 0.10
S^2 = 2.00  E = -77.931950 hartree  occupations 1.00 1.00
S^2 = 0.00  E = -77.689672 hartree  occupations 1.00 1.00
S^2 = 2.00  E = -77.975066 hartree  occupations 1.00 1.00
S^2 = 0.00  E = -77.971552 hartree  occupations 1.00 1.00
S^2 = 0.00  E = -77.778934 hartree  occupations 1.00 1.00
```

- `S^2` is 0 for a singlet and 2 for a triplet.
- **The occupations** tell whether you needed this page. Flat: 1.90 and 0.10, almost one pair of electrons. Twisted: 1.00 and 1.00, two single electrons. Values between about 0.1 and 1.9 mean that one determinant is
  not enough.
- The barrier is the difference of the two singlets: -77.971552 + 78.080689 hartree = **68.5 kcal/mol**. The experiment gives 65.
- In the twisted molecule singlet and triplet are almost equal, as for any two electrons that hardly see each other.

CCSD(T) is the best method of [page 10](10-correlated-methods.md), but it starts from one determinant:

```sh
dusk_cli xyz=flat.xyz method=hf "post=ccsd(t)" basis=def2-tzvp frozen_core=2 out=flat.json
dusk_cli xyz=twisted.xyz method=hf "post=ccsd(t)" basis=def2-tzvp frozen_core=2 out=twisted.json
python3 ../scripts/difference.py twisted.json minus flat.json
```

[ccsdt.out](examples/11-casci-and-full-ci/ccsdt.out): it cannot repair an error of 40 kcal/mol, and nothing in its output looks wrong:

```text
hf             108.65 kcal/mol
ccsd(t)         81.72 kcal/mol
```

## Full CI

Without the three numbers the program takes all electrons and all orbitals. That is possible for the hydrogen molecule at 2.5 angstrom, [h2.xyz](examples/11-casci-and-full-ci/h2.xyz):

```sh
manual_cas h2.xyz def2-tzvp
```

[h2.out](examples/11-casci-and-full-ci/h2.out). This is exact for the basis set, the value to test other methods against:

```text
S^2 = 0.00  E = -1.004207 hartree  occupations 1.31 0.69 0.00 0.00 0.00 0.00
S^2 = 2.00  E = -0.997061 hartree  occupations 1.00 1.00 0.00 0.00 0.00 0.00
```

## Which settings matter

The fields of `dusk::CIOptions`:

| field | |
|---|---|
| `active_orbitals`, `active_electrons` | the active space. All orbitals of the bonds that break, occupied and empty: 2 and 2 for one bond, 6 and 6 for the triple bond of N2. The time grows enormously: 12 and 12 in a small basis take a minute, and every further pair of electrons and orbitals gives 14 times as many possibilities |
| `frozen_core` | orbitals that stay doubly occupied. Twice this number plus the active electrons must be all electrons |
| `spin` | electrons up minus electrons down. 0 finds singlets and triplets together, 2 only triplets and higher |
| `multiplicity` | keep only the states of this multiplicity |
| `nroots` | number of states |

## Where it misleads

> [!IMPORTANT]
> **CASCI does not improve the orbitals**, it uses those it gets. DUSK has no CASSCF, which would. With the closed-shell orbitals of Hartree-Fock the barrier above comes out 16 kcal/mol higher. The program therefore takes
> the orbitals of the triplet (`Reference::RestrictedOpen`), in which each of the two electrons has its own.

- **The active orbitals are simply the next ones in energy.** Look at them first (`write_molden`, page 14): are they the ones you mean?
- **Most of the correlation is missing.** CASCI is for the shape of a curve and for states that are close together, not for total energies.
- **`RestrictedOpen` is marked experimental** in DUSK. Compare with the triplet of `reference = uhf`.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [CASCI and full CI](../user-guide.md#casci-and-full-ci-issue-42), also for density matrices and natural orbitals
- How full CI is computed: P. J. Knowles, N. C. Handy, [doi:10.1016/0009-2614(84)85513-X](https://doi.org/10.1016/0009-2614%2884%2985513-X)
- Active spaces, and the method that also improves the orbitals: B. O. Roos and others, [doi:10.1016/0301-0104(80)80045-0](https://doi.org/10.1016/0301-0104%2880%2980045-0)
- The barrier of ethylene: J. E. Douglas and others, [doi:10.1063/1.1741959](https://doi.org/10.1063/1.1741959)

---
Previous: [Correlated methods](10-correlated-methods.md) | [Contents](README.md) | Next: [Excited states](12-excited-states.md)
