# Excited states

## What for

Where does a molecule absorb light, and how strongly? Time-dependent density functional theory (*TDDFT*) gives the energies of the excited states at a fixed structure, and how strong each absorption is. That is the
spectrum in the ultraviolet and the visible.

## Example to copy

Acrolein, [acrolein.xyz](examples/12-excited-states/acrolein.xyz), optimised as on [page 5](05-geometry-optimisation.md). The input file is [job.inp](examples/12-excited-states/job.inp):

```ini
xyz          = acrolein.xyz            # an optimised structure
td           = tda                     # excited states by time-dependent DFT, in the Tamm-Dancoff approximation
td_roots     = 6                       # the six lowest
method       = pbe0                    # a hybrid; the functional matters most
basis        = def2-tzvp               # for states inside the molecule
aux_basis    = def2-universal-jkfit    # density fitting: faster, the error is negligible
out          = job.json                # all results
```

The second command is a small script, [spectrum.py](examples/12-excited-states/spectrum.py), that prints all states:

```sh
dusk_cli job.inp
python3 spectrum.py job.json
```

## What comes out

[job.out](examples/12-excited-states/job.out), shortened:

```text
  excitation energies   3.66, 6.77, 6.85 eV
  files                 job.json
finished normally
state     eV     nm  strength
    1   3.66    338     0.000
    2   6.77    183     0.509
    3   6.85    181     0.000
    4   7.42    167     0.001
...
```

- The energies are in electronvolts; 1240 divided by the energy is the wavelength in nanometres.
- `strength` is the *oscillator strength*: 0 means that the light passes, 1 is a strong band. Here the first state is dark and the second bright.
- The *Tamm-Dancoff approximation*, `td = tda`, is the fast and sturdy form of TDDFT. The full one is `td = rpa`. As one line:

```sh
dusk_cli xyz=acrolein.xyz td=rpa td_roots=6 method=pbe0 basis=def2-tzvp aux_basis=def2-universal-jkfit out=rpa.json
python3 spectrum.py rpa.json
```

[rpa.out](examples/12-excited-states/rpa.out), the first two states:

```text
    1   3.63    341     0.000
    2   6.35    195     0.392
```

![The spectrum of acrolein, with bands 0.4 eV wide](pictures/acrolein.svg)

Very accurate calculations give 3.8 and 6.7 eV, the experiment has its bands at 3.7 and 6.4 eV. An error of 0.2 to 0.4 eV is normal for TDDFT.

## Triplets

Light hardly excites a closed-shell molecule to a triplet, but many photoreactions go through the lowest one:

```sh
dusk_cli job.inp td_spin=triplet out=triplet.json
python3 spectrum.py triplet.json
```

[triplet.out](examples/12-excited-states/triplet.out), the first two states. Their strength is always 0:

```text
    1   3.08    403     0.000
    2   3.63    342     0.000
```

## Which settings matter

| key | |
|---|---|
| `method` | Take a hybrid such as `pbe0`. `pbe` comes out too low, here 3.2 eV for the first state, and `hf` (the method is then called *CIS*) too high, 4.7. For charge that moves a long way take `wb97x-v` |
| `td` | `tda` for a first look, for triplets and for large molecules; `rpa` for intensities |
| `td_roots` | number of states (5). A dark state counts too: ask for more if the band you look for is missing |
| `basis` | `def2-svp` for a first look, `def2-tzvp` for results. States high up in small molecules reach far out and need diffuse functions: `def2-svpd`, `def2-qzvppd` |
| `td_spin = triplet` | the triplet states of a closed-shell molecule. With `reference = uhf` all states come together |
| `td_density = relaxed` | also how dipole moment and charges change in each state |

## Where it misleads

> [!WARNING]
> **Charge that jumps from one end of a molecule to the other** comes out far too low in energy with `pbe` and still too low with `b3lyp` or `pbe0`. Dark states appear at the red end of the spectrum that do not exist.
> Repeat the calculation with `wb97x-v`: states that move up by an electronvolt were of this kind.

- **The structure stays as it is.** You get the absorption, not the light that an excited molecule gives off later: for that the excited state would have to be optimised, which DUSK cannot do.
- **Measured bands are broad** and lie near, not exactly at, these energies. Compare the order and the distances of the bands first.
- **In a solvent** (`solvent_name`) DUSK lets the solvent follow the excitation completely. In reality only its electrons are fast enough. Bright states come out too low in polar solvents.
- **DUSK does not print which orbitals take part** in an excitation. The C++ interface has the coefficients.
- **Excitations of two electrons at once** are missing in TDDFT altogether.

In NoSpherA2 and in the GUI: (added later)

## Further reading

- User guide: [excited states](../user-guide.md#15-excited-states-tda-rpa-cis-tdhf-tddft-issue-41)
- TDDFT: R. Bauernschmitt, R. Ahlrichs, [doi:10.1016/0009-2614(96)00440-X](https://doi.org/10.1016/0009-2614%2896%2900440-X); Tamm-Dancoff: S. Hirata, M. Head-Gordon, [doi:10.1016/S0009-2614(99)01149-5](https://doi.org/10.1016/S0009-2614%2899%2901149-5);
  CIS: J. B. Foresman and others, [doi:10.1021/j100180a030](https://doi.org/10.1021/j100180a030)
- Charge transfer: A. Dreuw, M. Head-Gordon, [doi:10.1021/ja039556n](https://doi.org/10.1021/ja039556n)
- Accurate values for acrolein and many other molecules: P.-F. Loos and others, [doi:10.1021/acs.jctc.9b01216](https://doi.org/10.1021/acs.jctc.9b01216)

---
Previous: [CASCI and full CI](11-casci-and-full-ci.md) | [Contents](README.md) | Next: [Force field and forces from outside](13-force-field-and-outside-forces.md)
