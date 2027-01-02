#!/usr/bin/env python3
"""Writes docs/manual/keys.md, the list of all keys of dusk_cli, from examples/dusk_cli.cpp.

    python3 tools/manual_keys.py            # after a change of the keys
    python3 tools/manual_keys.py --check    # ctest manual-keys-up-to-date: is the page that of the source?

Values and defaults come from the source. What a key does and where it is explained is the table KEYS below: a key that
is in one and not in the other is an error, and so is a key of a page that exists and does not mention it.
"""
import glob
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANUAL = os.path.join(ROOT, "docs", "manual")

PAGES = {1: "Getting started", 2: "Choosing a method", 3: "DFT and Hartree-Fock", 4: "Radicals, metal complexes, hard cases",
         5: "Geometry optimisation", 6: "Frequencies and thermochemistry", 7: "Scans", 8: "Reaction paths",
         9: "Transition states from one structure", 10: "Correlated methods", 11: "CASCI and full CI", 12: "Excited states",
         13: "Force field and forces from outside", 14: "Densities and orbitals"}
# keys for experts: described in the reference only
REFERENCE = {"driver": "user-guide.md#13-command-line-driver", "options": "user-guide.md#3-options", "fitting": "user-guide.md#5-density-fitting",
             "correlation": "user-guide.md#8-correlated-methods-mp2-mp3-mp4-ccsd-ccsdt", "cosx": "cosx.md", "solvent": "pcm.md", "symmetry": "symmetry.md",
             "search": "reaction-path.md", "frequencies": "user-guide.md#hessian-frequencies-thermochemistry-2026-12-19", "x2c": "x2c.md"}

# what the source cannot say about a default; {} is the one of the source
DEFAULTS = {"xyz": "needed", "basis": "needed", "basis_dir": "that of DUSK", "d3_functional": "`method`", "d4_functional": "`method`", "scratch_dir": "working folder",
            "threads": "all cores", "grid": "{}", "grids": "`DuskGridClassic`", "grid_pruning": "`on`; `DuskGrid1` and `2`: `light`", "radial_points": "from `grid`",
            "nl_grid": "two below `grid`", "opt_coordinates": "`redundant`", "solvent_eps": "from `solvent_name`",
            "freq_cphf_grid": "`grid`", "freq_cphf_batch": "from `memory_mb`", "xc_coarse_level": "off", "xc_grid_final": "off", "ri_occ_k_from": "never",
            "out": "screen", "bonds": "from the distances", "scan_atoms": "needed", "scan_from": "needed", "scan_to": "needed", "xyz_end": "needed for `path`"}

# key | page or reference | what it does
KEYS = """
aux_basis | 2 | auxiliary basis for density fitting: faster, with a negligible error. Good choice: `def2-universal-jkfit`
basis | 1 | the basis set: a name such as `def2-svp`, or a file
basis_dir | driver | folder with the basis set files
bonds | 13 | force field only: the bonds, as `"1-2:1, 2-3:1.5"` (atoms from 1, then the order of the bond)
broken_symmetry | 4 | mixes HOMO and LUMO of the start by this angle in degrees, to find an open-shell singlet
cc_conv_energy | correlation | coupled cluster: largest change of the energy at the end, in hartree
cc_conv_residual | correlation | coupled cluster: how exactly the equations are solved
cc_max_iter | correlation | coupled cluster: the largest number of steps
cc_spin_adapted | correlation | `false`: the slow general equations, only as a check
charge | 1 | total charge of the molecule
conv_commutator | options | SCF convergence: largest element of FDS - SDF
conv_density_max | options | SCF convergence: largest change of an element of the density matrix
conv_density_rms | options | SCF convergence: mean change of the density matrix
conv_energy | options | SCF convergence: change of the energy in hartree
conv_gradient | options | SCF convergence: largest element of the Fock matrix between an occupied and an empty orbital
convergence | 4 | how exactly the SCF is solved. `normal` is enough for energies, `tight` is better when the atoms move
corr_aux | 10 | auxiliary basis of the methods that begin with `df-` (needed) or `l`
cosx_grid | cosx | `jk = cosx`: grid of the exchange, 1 (coarse) to 5. Take 2 or more when the atoms move
cosx_overlap_fit | 2 | `jk = cosx`: corrects the error of the grid. Has to be `false` when the atoms move or frequencies are wanted
cosx_schedule | cosx | `jk = cosx`: begins on a coarser grid. Saves time, same result
d3_atm | driver | D3: adds the term of three atoms
d3_functional | driver | D3: take the parameters of this functional
d4_functional | driver | D4: take the parameters of this functional
damping | 4 | mixes in this part of the old density (0 to below 1), against an SCF that swings
density | 10 | dipole and charges from a correlated method. `relaxed` is the one to take for a dipole moment
density_file | 14 | writes the density matrices as text
dh_aux | 10 | auxiliary basis of the MP2 part of a double hybrid
diis_size | options | SCF: how many earlier steps are used for the next one
dispersion | 3 | adds the dispersion energy most functionals lack. Good choice: `d4`. Not for functionals that contain it
domain_threshold | correlation | local methods: atoms with less than this part of an orbital are left out
ecp | 3 | core potential of heavy atoms. `auto`: the one that belongs to the basis set
eeq | 14 | also prints charges that need no wavefunction (those D4 uses)
explore_depth | search | `task = explore`: so many reaction steps away from the start
field | 3 | electric field `x,y,z` in atomic units
freq_cphf_batch | frequencies | analytic frequencies: displacements treated together
freq_cphf_block | frequencies | analytic frequencies: all equations at once. `false`: one after the other, slower
freq_cphf_grid | frequencies | analytic frequencies: a coarser grid for the slowest part, 1 to 5
freq_cphf_max_iterations | frequencies | analytic frequencies: the largest number of steps
freq_cphf_tolerance | frequencies | analytic frequencies: how exactly the equations are solved
freq_hessian | 6 | also writes the second derivatives of the energy into the result
freq_method | 5 | `analytic` is usually faster; `fd` (finite differences) works for every method that has forces
freq_molden | 6 | writes the vibrations into this file, for viewers that show which atoms move
freq_pressure | 6 | pressure in pascal
freq_qrrho | 6 | better entropy of soft vibrations (quasi-RRHO, Grimme). Good choice for flexible molecules: `true`
freq_qrrho_bav | frequencies | quasi-RRHO: mean moment of inertia in kg m², or `molecule`
freq_qrrho_enthalpy | 6 | the same idea for the enthalpy
freq_qrrho_freq0 | 6 | quasi-RRHO: vibrations below this many cm⁻¹ count as soft
freq_step | frequencies | finite differences: how far the atoms are moved, in bohr
freq_symmetry | 6 | symmetry number of the rotation; `auto` finds it from the structure
freq_symmetry_tolerance | frequencies | how exact the symmetry has to be for that, in bohr
freq_temperature | 6 | temperature in kelvin
frozen_core | 10 | inner orbitals that are left out of the correlation. `auto` counts them for every element; a number is that of the whole molecule, `0` includes all electrons
gradient | 14 | also computes the forces on the atoms (the gradient)
grid | 2 | the grid of the functional alone, 1 (coarse) to 5 (best). `grids` sets all grids with one name
grid_pruning | options | fewer grid points near the nuclei and far out. `off` and `core` are more exact and slower
grid_response | driver | forces include the change of the grid with the atoms
grids | 2 | the integration grids: `DuskGrid1`, `DuskGrid2` (good choice), `DuskGrid3`, or `DuskGridClassic`. Use the same for everything you compare
guess | 4 | the first orbitals: from atoms (`sad`), from bare nuclei (`core`), from a calculation in a small basis (`smallbasis`)
guess_basis | options | the small basis of `guess = smallbasis`
guess_rank_cut | fitting | density fitting: how much of the first density is used. No effect on the result
hessian_aux_basis | 4 | auxiliary basis for the stability check and the second-order steps with `jk = cosx` or without `aux_basis`: much faster, the energy does not change
integral_threshold | options | integrals below this are left out
jk | 2 | how Coulomb and exchange are computed. `auto` takes density fitting (`ri`) with `aux_basis`, else the exact integrals. `cosx`: exchange on a grid, for large molecules with hybrids
level_shift | 4 | moves the empty orbitals up by this many hartree, against an SCF that swings
light_speed | x2c | speed of light in atomic units, for `relativity = x2c`
linear_dependence | options | combinations of basis functions that are more alike than this are removed
lno_threshold | correlation | local methods: smaller is more exact and slower
localization | correlation | local methods: how the orbitals are localised (Pipek-Mezey or Boys)
max_iterations | 4 | the largest number of SCF steps
memory_mb | 1 | memory DUSK may use, in megabytes
method | 2 | a functional such as `b3lyp`, or `hf` (Hartree-Fock), or `uff` (a force field)
molden | 14 | writes the orbitals into this file, for viewers
multiplicity | 1 | number of unpaired electrons plus one. Above 1 it needs `reference = uhf`
nl_grid | driver | functionals with VV10: grid of that part, 1 to 5
opt_convergence | 5 | when an optimisation stops. `tight` before frequencies
opt_coordinates | driver | moves bonds and angles (`redundant`), or x, y and z
opt_dmax | driver | optimisation: largest movement of an atom at the end, in bohr
opt_drms | driver | optimisation: mean movement of the atoms at the end, in bohr
opt_energy | driver | optimisation: change of the energy at the end, in hartree
opt_gmax | driver | optimisation: largest force at the end, in hartree/bohr
opt_grms | driver | optimisation: mean force at the end, in hartree/bohr
opt_max_steps | 5 | the largest number of steps
opt_trajectory | 5 | writes every structure on the way into this file
opt_trust | driver | how far the first step may go
opt_xyz | 5 | writes the optimised structure into this file
out | 1 | writes the results into this file
pair_threshold | correlation | local methods: pairs of orbitals with less energy than this (hartree) are treated by MP2
path_detour | search | how far the further starting paths go astray, in bohr
path_error | search | how sure the search has to be of the energy along the path, in hartree
path_explore | 8 | number of starting paths. More: slower, less likely to miss a lower way
path_external | 13 | command line of another program that gives energies and forces for the search
path_files | 8 | writes the results into files that begin with this name
path_images | search | number of structures along the path
path_max_evaluations | search | the search stops after so many calculations
path_max_minima | search | the search stops after so many minima
path_optimize_ends | 8 | `false`: the two structures are minima already
path_points | search | writes every computed structure with energy and forces into this file
path_relax | search | every structure along the path is computed and optimised, instead of taken from the model
path_rough | search | functionals: search on a coarse grid, then refine. `false`: all on the final grid
path_saddles | search | writes the transition states into this file
path_seed | search | another number gives other random starting paths
path_start | search | file with your own starting path, three or more structures
path_workers | 8 | structures computed at the same time. Good choice for small molecules: the number of cores
path_xyz | search | writes the structures along the path into this file
point_charges | 3 | charges around the molecule, as `q,x,y,z;q,x,y,z`
point_charges_file | 3 | the same from a file, one charge per line
post | 10 | correlated methods, separated by commas: `mp2`, `ccsd`, `"ccsd(t)"`, `df-mp2` and more
radial_points | options | grid: points from the nucleus outwards
reference | 4 | `rhf`: all electrons paired. `uhf`: unpaired electrons. `rohf` is experimental
relativity | 3 | `x2c`: relativistic effects without a core potential, needs an all-electron basis
rescues | 4 | starts an SCF again that got lost, at most so many times
ri_mixed_precision | fitting | density fitting: first steps in single precision. Faster with hybrids, same result
ri_occ_k_from | fitting | density fitting: a faster exchange from this many basis functions on
ri_rsh_one_tensor | fitting | density fitting of range-separated hybrids with half the memory, less exact for small ions
ri_single_precision | fitting | density fitting: half the memory, an error of about 1e-6 hartree
saddle_along | 9 | the bonds, angles or dihedrals that change, as `2,7/3,7`
saddle_from | 9 | whether `xyz` is a guess of the transition state or a minimum
scan_atoms | 7 | 2, 3 or 4 atoms: the bond, angle or dihedral to change
scan_back | 7 | also scans backwards and keeps the lower energies
scan_from | 7 | first value, in angstrom or degrees
scan_points | 7 | number of structures, both ends included
scan_relax | 7 | `false`: the other atoms stay where they are
scan_saddle | 7 | goes on from the highest point to the transition state
scan_to | 7 | last value
scan_xyz | 7 | writes the structures into this file
scratch_dir | driver | folder for temporary files, best on a fast local disk
second_order | 4 | slower and safer SCF steps: when needed (`auto`), from the start (`on`), never (`off`)
solvent_eps | 3 | solvent by its dielectric constant
solvent_model | solvent | variant of the solvent model
solvent_name | 3 | solvent by its name, such as `water`
solvent_points | solvent | grid points on the sphere of every atom
solvent_probe_radius | solvent | makes every sphere larger by this, in angstrom
solvent_radii_scale | solvent | factor on the radii of the atoms
soscf | options | other SCF steps near the end
spill_write_seconds | options | longest time for writing integrals to the disk, in seconds. 0: no limit
stability_check | 4 | tests whether the SCF found a real minimum, and goes on downhill if not
symmetry | symmetry | `auto` uses the symmetry of the molecule to save time. It moves the atoms slightly
symmetry_tolerance | symmetry | how exact the symmetry has to be, in bohr
task | task | what to do with the structure
td | 12 | excited states: `tda`, or `rpa` for full TDDFT
td_density | 12 | change of dipole and charges on excitation
td_residual | driver | excited states: how exactly the equations are solved
td_roots | 12 | number of excited states
td_solver | driver | excited states: how the equations are solved
td_spin | 12 | `triplet`: excited triplet states of a closed-shell molecule
threads | 1 | number of processor cores
triples_invariant | correlation | density of CCSD(T): `false` takes an older formula
ts_directions | 9 | so many pairs of atoms are pushed together
ts_max_barrier | 9 | higher barriers are not looked for, in kcal/mol
ts_trivial | 9 | also lists rotations of CH3 and the like
units | driver | unit of the structure file
verbosity | 1 | 1 shows every step on the screen, 2 also the times. Use it together with `out`
xc_coarse_level | options | functionals: begin the SCF on this coarser grid
xc_grid_final | options | when to take the final grid
xc_grid_switch | options | when to leave the coarser grid
xyz | 1 | the structure file
xyz_end | 8 | the structure at the other end of a reaction path, its atoms in the same order
"""

HEAD = """# All keys

Every setting of `dusk_cli`, with what it does, its default and the page that explains it. You need very few of them: start with the
first table. To look for something, search this page in the browser (Ctrl+F); to start from a task, see [I want to ...](i-want-to.md).

*This page is written by [tools/manual_keys.py](../../tools/manual_keys.py) from the source code of DUSK. Do not edit it by hand.*

## The keys most inputs need

| key | a good choice |
|---|---|
| `xyz`, `charge`, `multiplicity` | your molecule. With unpaired electrons also `reference = uhf` |
| `task` | nothing for an energy, `opt+freq` for a structure, `path+freq` for a reaction; more in [I want to ...](i-want-to.md) |
| `method` | `b3lyp` together with `dispersion = d4` |
| `basis` | `def2-svp` for structures, `def2-tzvp` for energies |
| `aux_basis` | `def2-universal-jkfit`: density fitting, faster |
| `grids` | `DuskGrid2` |
| `out` | a file for the results |

Leave everything else alone until a page of this manual tells you otherwise. The defaults are meant to work.

## Keys by their first word

| begins with | belongs to |
|---|---|
| `opt_` | geometry optimisation |
| `freq_` | frequencies and thermochemistry |
| `scan_` | scans |
| `path_`, `saddle_`, `ts_` | reaction paths and transition states |
| `td_` | excited states |
| `cc_` | coupled cluster |
| `conv_` | convergence of the SCF |
| `solvent_`, `cosx_`, `ri_` | solvent, exchange on a grid, density fitting |

A key of a task that you did not ask for is an error: `scan_points` needs `task = scan`, `td_roots` needs `td`.

## All @COUNT@ keys

Write `true` or `false` for yes or no. *Reference* in the last column: a key for experts, described in the technical documentation.

| key | values | default | what it does | page |
|---|---|---|---|---|
@TABLE@
"""


def keys_of_source():
    """{key: (values, default)} from every K.s(...), K.d(...), ... of dusk_cli.cpp."""
    text = open(os.path.join(ROOT, "examples", "dusk_cli.cpp"), encoding="utf-8").read()
    headers = "\n".join(open(f, encoding="utf-8").read() for f in sorted(glob.glob(os.path.join(ROOT, "include", "dusk", "*.hpp"))))
    headers = re.sub(r"//.*", "", headers)
    members = {m.group(1): m.group(2) for m in re.finditer(r"(?ms)^struct (\w+) \{\n(.*?)^\};", headers)}

    def value(expression):
        """A literal, a constant, or the initialiser of a member such as o.solvent.eps."""
        expression = expression.strip()
        if re.fullmatch(r'true|false|".+"', expression):
            return "`%s`" % expression.strip('"')
        if re.fullmatch(r'[-+\d.e]+|"?"?', expression):
            return re.sub(r"\.0$", "", expression.strip('"'))
        constant = "." not in expression and re.search(r"\b%s = ([^;]+);" % re.escape(expression), headers)
        if constant:
            return value(constant.group(1))
        path = expression.replace("(int)", "").split(".")
        struct = re.search(r"dusk::(\w+) %s\b" % path[0], text).group(1)
        for name in path[1:-1]:
            struct = re.search(r"\b(\w+) %s\b" % name, members[struct]).group(1)
        return value(re.search(r"\b%s = ([^;,]+)[;,]" % path[-1], members[struct]).group(1))

    found = {}
    for kind, key, rest in re.findall(r'K\.(s|d|i|b|choice|list)\("(\w+)"((?:[^()]|\([^()]*\))*)\)', text):
        rest = rest.lstrip(", ")
        default, _, choices = rest.partition(", {")
        if kind == "choice":
            values = " ".join("`%s`" % c for c in re.findall(r'"([^"]+)"', choices))
        else:
            values = {"s": "text", "d": "number", "i": "whole number", "b": "`true` `false`", "list": "numbers"}[kind]
        word = re.search(r'K\.s\("%s", [^)]*\)\) [!=]= "(\w+)"' % key, text)
        if word:  # a word or a number
            values = "`%s` or number" % word.group(1)
        if key not in found:
            found[key] = (values, default if key in DEFAULTS and "{}" not in DEFAULTS[key] else value(default))
    # other defaults of a task: if (!K.has("path_explore")) po.explore = 2;
    special = re.findall(r'if \((want_explore && )?!K\.has\("(\w+)"\)\) [\w.]+ = (\d+);', text)
    for explore, key, number in special:
        tasks = "explore" if explore else "ts" if ("want_explore && ", key) in [s[:2] for s in special] else "ts` or `explore"
        found[key] = (found[key][0], "%s; %s with `task = %s`" % (found[key][1], number, tasks))
    return found


def table():
    source, rows, problems, seen = keys_of_source(), {}, [], set()
    for line in KEYS.strip().splitlines():
        key, page, text = (x.strip() for x in line.split("|", 2))
        seen.add(key)
        if key not in source:
            problems.append("'%s' is not a key of dusk_cli any more" % key)
            continue
        values, default = source[key]
        default = DEFAULTS.get(key, default or "none").replace("{}", default)
        if page.isdigit():
            file = glob.glob(os.path.join(MANUAL, "%02d-*.md" % int(page)))
            where = "[%s](%s)" % (page, os.path.basename(file[0])) if file else page
            if file and not re.search(r"`%s\b|\b%s\s*=" % (key, key), open(file[0], encoding="utf-8").read()):
                problems.append("'%s' is not explained on %s" % (key, os.path.basename(file[0])))
        else:
            where = "[reference](../%s)" % REFERENCE[page] if page != "task" else "[tasks](i-want-to.md)"
        rows[key] = ("| `%s` | %s | %s | %s | %s |" % (key, values, default, text, where))
    problems += ["'%s' has no line in KEYS" % k for k in sorted(set(source) - seen)]
    for page in sorted(glob.glob(os.path.join(MANUAL, "*.md"))):  # every `key = value` of the manual
        for key in re.findall(r"`(\w+) = [^`]+`", open(page, encoding="utf-8").read()):
            if key not in source and key != "key":
                problems.append("%s: '%s' is not a key" % (os.path.basename(page), key))
    return [rows[k] for k in sorted(rows)], problems


def main():
    rows, problems = table()
    page = HEAD.replace("@TABLE@", "\n".join(rows)).replace("@COUNT@", str(len(rows)))
    target = os.path.join(MANUAL, "keys.md")
    if "--check" in sys.argv:
        if not os.path.exists(target) or open(target, encoding="utf-8").read() != page:
            problems.append("docs/manual/keys.md is not that of the source: run python3 tools/manual_keys.py")
    elif not problems:
        open(target, "w", encoding="utf-8", newline="\n").write(page)
    for p in problems:
        print("manual_keys: " + p)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
