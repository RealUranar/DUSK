# Correlated methods

## What for

Density functionals guess how electrons avoid each other. Correlated methods compute it, and can be improved step by step: MP2, CCSD, CCSD(T). You need them when a number has to be right to
1 kcal/mol or better, or to find out which functional to trust. The price is time: they are for small molecules. *Double hybrids* stand in between, a functional with a part of MP2.

## Example to copy

[Page 2](02-choosing-a-method.md) got between 3.4 and 9 kcal/mol for the bond between two water molecules, depending on the method. Which is right? The structures are [dimer.xyz](examples/10-correlated-methods/dimer.xyz) and
[water.xyz](examples/10-correlated-methods/water.xyz), the input file is [job.inp](examples/10-correlated-methods/job.inp):

```ini
xyz         = dimer.xyz            # an optimised structure
method      = hf                   # the start of every correlated method is Hartree-Fock
post        = mp2, ccsd, ccsd(t)   # all three in one run; the last one gives the total energy
basis       = def2-svpd            # small, with diffuse functions
frozen_core = 2                    # inner orbitals of this molecule: one for each of its two oxygen atoms
out         = dimer.json           # all results
```

```sh
dusk_cli job.inp
dusk_cli job.inp xyz=water.xyz frozen_core=1 out=water.json
python3 ../scripts/difference.py dimer.json minus water.json water.json
```

## What comes out

[job.out](examples/10-correlated-methods/job.out), shortened:

```text
  method                hf + mp2 + ccsd + ccsd(t), basis def2-svpd
...
  total energy          -152.412766 hartree (ccsd(t))
...
finished normally
...
hf              -3.24 kcal/mol
mp2             -5.30 kcal/mol
ccsd            -4.99 kcal/mol
ccsd(t)         -5.37 kcal/mol
```

MP2 already brings most of what Hartree-Fock lacks. CCSD(T), the last line, is the method others are measured against. But the basis set is small, and correlated methods
need larger ones than functionals do.

## A large basis at a small price

CCSD(T) in a large basis is slow, MP2 is not. So compute MP2 in the large basis and add the difference between CCSD(T) and MP2 from the small one. The input file for the first
part is [large.inp](examples/10-correlated-methods/large.inp):

```ini
xyz         = dimer.xyz            # an optimised structure
method      = hf                   # the start, as above
post        = df-mp2               # MP2 with density fitting: much faster, almost the same energy
corr_aux    = autoaux              # its auxiliary basis, made to fit the basis set
basis       = aug-cc-pvtz          # large, with diffuse functions
frozen_core = 2                    # inner orbitals of this molecule: one for each of its two oxygen atoms
out         = dimer.large.json     # all results
```

```sh
dusk_cli large.inp
dusk_cli large.inp xyz=water.xyz frozen_core=1 out=water.large.json
python3 ../scripts/difference.py dimer.large.json minus water.large.json water.large.json
```

[large.out](examples/10-correlated-methods/large.out):

```text
hf              -2.75 kcal/mol
df-mp2          -4.82 kcal/mol
```

Together: -4.82 + (-5.37 + 5.30) = **-4.89 kcal/mol**. CCSD(T) in the large basis itself gives -4.87 and takes some 25 times as long. The best value known is -5.0.

**A double hybrid in one line** gives -4.79 and is almost as fast as a functional. It needs its own auxiliary basis, `dh_aux`:

```sh
dusk_cli xyz=dimer.xyz method=b2plyp dispersion=d4 basis=aug-cc-pvtz aux_basis=def2-universal-jkfit dh_aux=autoaux out=dimer.double.json
dusk_cli xyz=water.xyz method=b2plyp dispersion=d4 basis=aug-cc-pvtz aux_basis=def2-universal-jkfit dh_aux=autoaux out=water.double.json
python3 ../scripts/difference.py dimer.double.json minus water.double.json water.double.json
```

[double.out](examples/10-correlated-methods/double.out), shortened:

```text
  method                b2plyp with d4, basis aug-cc-pvtz
...
energy          -4.79 kcal/mol
```

## Dipole moments

The summary shows the dipole moment of Hartree-Fock. `density = relaxed` adds those of the correlated methods. A small script, [dipole.py](examples/10-correlated-methods/dipole.py), prints them:

```sh
dusk_cli xyz=water.xyz method=hf "post=mp2,ccsd,ccsd(t)" density=relaxed basis=aug-cc-pvtz frozen_core=1 out=dipole.json
python3 dipole.py dipole.json
```

[dipole.out](examples/10-correlated-methods/dipole.out), in debye. Hartree-Fock has 2.01, the experiment 1.85:

```text
{'mp2': 1.88, 'ccsd': 1.89, 'ccsd(t)': 1.86}
```

## Which settings matter

| `post`, `method` | twice the molecule takes | use it for |
|---|---|---|
| `df-mp2`, `mp2` | 32 times as long | weak binding, large basis sets. `df-mp2` needs `corr_aux` and is the faster one |
| `ccsd` | 64 times | rarely alone |
| `ccsd(t)` | 128 times | the reference: up to about ten atoms in a large basis, more in a small one |
| `method = b2plyp`, `revdsd-pbep86-d4` | 32 times | energies better than those of hybrids. No forces: optimise with another functional |

- **Basis sets:** `cc-pvtz`, `cc-pvqz`; with diffuse functions `aug-cc-pvtz`, `def2-svpd`, `def2-qzvppd`. `def2-svp` is too small.
- **`frozen_core`** leaves the inner electrons out, as these basis sets expect. Without it they are included, except in double hybrids, which find the number by themselves.

## Where it misleads

> [!WARNING]
> **`frozen_core` counts the orbitals of the whole molecule**: none for H, one for C, N, O and F, five for P, S and Cl. The water dimer has 2, a single molecule 1. The same number for both is wrong by
> 80 kcal/mol here, and nothing warns you.

- **Leave out `aux_basis`.** MP2 and coupled cluster need Hartree-Fock with exact integrals; DUSK refuses the other. Double hybrids are the exception.
- **They start from one determinant.** Where that is wrong, as in breaking bonds and some metal complexes, CCSD(T) is wrong too. See [page 11](11-casci-and-full-ci.md).
- **Weak binding in a small basis** comes out too strong, as on page 2. Check with a larger one.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [correlated methods](../user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt), [double hybrids](../double-hybrids.md)
- MP2: [doi:10.1103/PhysRev.46.618](https://doi.org/10.1103/PhysRev.46.618), with density fitting: [doi:10.1016/0009-2614(93)87156-W](https://doi.org/10.1016/0009-2614%2893%2987156-W); CCSD: [doi:10.1063/1.443164](https://doi.org/10.1063/1.443164);
  (T): [doi:10.1016/S0009-2614(89)87395-6](https://doi.org/10.1016/S0009-2614%2889%2987395-6); B2PLYP: [doi:10.1063/1.2148954](https://doi.org/10.1063/1.2148954)
- Basis sets: [doi:10.1063/1.456153](https://doi.org/10.1063/1.456153); the limit of a large one: [doi:10.1063/1.473863](https://doi.org/10.1063/1.473863); the water dimer: [doi:10.1039/b600027d](https://doi.org/10.1039/b600027d)

---
Previous: [Transition states from one structure](09-transition-states.md) | [Contents](README.md) | Next: [CASCI and full CI](11-casci-and-full-ci.md)
