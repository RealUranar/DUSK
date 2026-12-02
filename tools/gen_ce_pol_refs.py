#!/usr/bin/env python3
"""Reference for the CE polarisation energy (tests "ce: ..."): writes tests/ref/ce_pol_ref.json.

    python tools/gen_ce_pol_refs.py [output.json]        (pyscf 2.x; Linux)

Per monomer: RHF/def2-SVP (spherical) in pyscf. The electric field of a monomer at a point C is formed here by hand,
    F(C) = sum_A Z_A (C - R_A)/|C - R_A|^3  +  2 sum_mn D_mn (grad mu | 1/|r - C| | nu)        (int1e_iprinv)
and every component is checked in this script against a central difference of the potential
    phi(C) = sum_A Z_A/|C - R_A| - sum_mn D_mn (mu | 1/|r - C| | nu)                             (int1e_rinv)
The energy is -1/2 sum_i alpha_i |F(R_i)|^2 over the atoms of one monomer in the field of the other, with the
polarisabilities typed in below (bohr^3; sources: data/ce/README.md). Geometries are given in bohr so that no
conversion constant enters. Nothing here uses DUSK or BITE.
"""
import json
import sys

import numpy as np
import pyscf
from pyscf import gto, scf

BASIS = "def2-svp"
SYM = {1: "H", 8: "O", 9: "F", 11: "Na", 17: "Cl", 7: "N"}
ALPHA = {(1, 0): 4.5, (7, 0): 7.26, (8, 0): 5.24, (11, 1): 0.986, (9, -1): 7.25}

# bohr
WATER_A = [[8, 0.0, 0.0, 0.0], [1, 1.80, 0.0, 0.0], [1, -0.45, 1.75, 0.0]]
WATER_B = [[8, 5.50, 0.0, 0.0], [1, 6.10, 0.90, 1.45], [1, 6.10, 0.90, -1.45]]
NA = [[11, -2.63, -3.40, 0.30]]
FL = [[9, 4.80, 0.20, -0.10]]
AMMONIA = [[7, -5.30, 0.40, 0.20], [1, -5.95, 2.10, -0.50], [1, -6.10, -0.95, -0.95], [1, -5.90, 0.25, 1.95]]
POINTS = [[3.0, 0.5, -0.4], [-2.0, 1.0, 2.5], [0.3, -4.0, 0.7], [10.0, -8.0, 6.0], [0.9, 0.9, 0.9]]


def monomer(atoms, charge):
    mol = gto.M(atom=[(SYM[a[0]], a[1:]) for a in atoms], unit="Bohr", basis=BASIS, charge=charge, spin=0,
                cart=False, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-13
    mf.conv_tol_grad = 1e-9
    e = mf.kernel()
    assert mf.converged
    return mol, mf.make_rdm1(), e


def potential(mol, D, C):
    C = np.asarray(C, float)
    phi = sum(z / np.linalg.norm(C - r) for z, r in zip(mol.atom_charges(), mol.atom_coords()))
    with mol.with_rinv_origin(C):
        phi -= np.einsum("ij,ij->", mol.intor("int1e_rinv"), D)
    return phi


def field(mol, D, C):
    C = np.asarray(C, float)
    F = np.zeros(3)
    for z, r in zip(mol.atom_charges(), mol.atom_coords()):
        d = C - r
        F += z * d / np.linalg.norm(d) ** 3
    with mol.with_rinv_origin(C):
        F += 2.0 * np.einsum("xij,ij->x", mol.intor("int1e_iprinv", comp=3), D)
    h = 1e-4
    for x in range(3):
        dC = np.zeros(3)
        dC[x] = h
        fd = -(potential(mol, D, C + dC) - potential(mol, D, C - dC)) / (2 * h)
        assert abs(fd - F[x]) < 1e-6 * max(1.0, abs(F[x])), (C, x, fd, F[x])
    return F


def pair(name, atoms_a, charge_a, atoms_b, charge_b):
    out = {"id": name}
    mons = []
    for atoms, charge in ((atoms_a, charge_a), (atoms_b, charge_b)):
        mol, D, e = monomer(atoms, charge)
        ion = charge if len(atoms) == 1 else 0
        mons.append((atoms, charge, mol, D, e, [ALPHA[(a[0], ion)] for a in atoms]))
    total = 0.0
    for key, me, other in (("a", mons[0], mons[1]), ("b", mons[1], mons[0])):
        atoms, charge, _, _, e, alpha = me
        F = [field(other[2], other[3], a[1:]) for a in atoms]
        e_pol = -0.5 * sum(al * float(f @ f) for al, f in zip(alpha, F))
        total += e_pol
        out[key] = {"charge": charge, "atoms": atoms, "alpha": alpha, "e_hf": e,
                    "field": [[float(v) for v in f] for f in F], "e_pol": e_pol}
    out["e_pol"] = total
    return out


def main():
    target = sys.argv[1] if len(sys.argv) > 1 else "tests/ref/ce_pol_ref.json"
    mol, D, e = monomer(WATER_A, 0)
    ref = {
        "program": "pyscf " + pyscf.__version__,
        "method": "RHF/" + BASIS + ", spherical, conv_tol 1e-13; bohr, atomic units",
        "field_points": {"atoms": WATER_A, "charge": 0, "e_hf": e, "points": POINTS,
                         "field": [[float(v) for v in field(mol, D, p)] for p in POINTS]},
        "pairs": [
            pair("water_dimer", WATER_A, 0, WATER_B, 0),
            pair("sodium_cation_water", NA, 1, WATER_A, 0),
            pair("water_fluoride", WATER_A, 0, FL, -1),
            pair("ammonia_water", AMMONIA, 0, WATER_A, 0),
        ],
    }
    with open(target, "w") as f:
        json.dump(ref, f, indent=1)
        f.write("\n")
    for p in ref["pairs"]:
        print("%-22s E_pol = %.12e Eh (a %.6e, b %.6e)" % (p["id"], p["e_pol"], p["a"]["e_pol"], p["b"]["e_pol"]))


if __name__ == "__main__":
    main()
