"""Generate the EEQ reference charges for tests/test_eeq.cpp -> tests/ref/eeq_ref.json.

Reference program (numerical reference only, none of its code is used by DUSK):
dftd4-python 4.3.1 (conda-forge; dftd4 4.3.1 computes the EEQ charges of its D4 model with
grimme-lab/multicharge, eeq2019 parameters), DispersionModel.get_properties()["partial charges"].
Run inside the reference environment:   ~/dusk-work/ref-env/bin/python -I tools/gen_eeq_refs.py
Geometries: tests/ref/geom/*.xyz where a file exists, otherwise the standard (not optimised) values below,
in angstrom.  Both programs get the SAME coordinates: bohr = angstrom * 1.8897261246257702 (DUSK's
bite::bohr_per_angstrom), written to the JSON in bohr, so no conversion differs between the two codes.
The tolerance the C++ test applies (1e-6 e per charge) was fixed before any number was produced.
"""
import dftd4
import json
import math
from pathlib import Path

import numpy as np
from dftd4.interface import DispersionModel

BOHR_PER_ANGSTROM = 1.8897261246257702
ROOT = Path(__file__).resolve().parent.parent
GEOM = ROOT / "tests" / "ref" / "geom"
SYM = {"H": 1, "Li": 3, "C": 6, "N": 7, "O": 8, "F": 9, "Na": 11, "S": 16, "Cl": 17, "Br": 35, "Rb": 37, "I": 53}


def read_xyz(name):
    lines = (GEOM / name).read_text().splitlines()
    n = int(lines[0])
    z, xyz = [], []
    for ln in lines[2:2 + n]:
        t = ln.split()
        z.append(SYM[t[0]])
        xyz.append([float(v) for v in t[1:4]])
    return z, xyz


def tetra(centre, lig, r):
    h = r / math.sqrt(3.0)
    return [centre] + [lig] * 4, [[0, 0, 0], [h, h, h], [h, -h, -h], [-h, h, -h], [-h, -h, h]]


def c3v_ammonia(r, hnh_deg):
    c2 = (2 * math.cos(math.radians(hnh_deg)) + 1) / 3
    a = math.acos(math.sqrt(c2))
    rho, zz = r * math.sin(a), r * math.cos(a)
    xyz = [[0, 0, 0]] + [[rho * math.cos(math.radians(p)), rho * math.sin(math.radians(p)), -zz] for p in (0, 120, 240)]
    return [7, 1, 1, 1], xyz


def bent(centre, lig, r, ang_deg):
    h = math.radians(ang_deg) / 2
    return [centre, lig, lig], [[0, 0, 0], [r * math.sin(h), 0, r * math.cos(h)], [-r * math.sin(h), 0, r * math.cos(h)]]


def diatomic(za, zb, r):
    return [za, zb], [[0, 0, 0], [0, 0, r]]


CASES = []  # (name, Z, xyz angstrom, charge)


def add(name, zx, charge=0):
    CASES.append((name, zx[0], zx[1], charge))


add("water", read_xyz("water.xyz"))
add("methane", tetra(6, 1, 1.087))
add("ammonia", c3v_ammonia(1.012, 106.7))
add("hf", diatomic(1, 9, 0.917))
add("ch3f", read_xyz("ch3f.xyz"))
add("nh4_cation", tetra(7, 1, 1.025), +1)
add("oh_anion", diatomic(8, 1, 0.96), -1)
add("nh3_cation", read_xyz("nh3_cation.xyz"), +1)
add("lih", diatomic(3, 1, 1.595))
add("nacl", diatomic(11, 17, 2.361))
add("hbr", diatomic(1, 35, 1.414))
add("h2s", bent(16, 1, 1.336, 92.1))
add("rbcl", read_xyz("rbcl.xyz"))
add("iodobenzene", read_xyz("iodobenzene.xyz"))
add("alanine", read_xyz("alanine.xyz"))

program = ("dftd4-python %s (conda-forge), DispersionModel.get_properties()['partial charges'], "
           "EEQ via multicharge eeq2019" % dftd4.__version__)
cases = []
for name, z, xyz, charge in CASES:
    pos = np.array(xyz, dtype=float) * BOHR_PER_ANGSTROM
    p = DispersionModel(np.array(z), pos, charge=float(charge)).get_properties()
    q = [float(v) for v in p["partial charges"]]
    assert abs(sum(q) - charge) < 1e-10, (name, sum(q))
    cases.append({"name": name, "charge": charge, "Z": z, "xyz_bohr": [[float(v) for v in r] for r in pos],
                  "q": q, "d4_cn": [float(v) for v in p["coordination numbers"]]})
    print(name, ["%.6f" % v for v in q])

path = ROOT / "tests" / "ref" / "eeq_ref.json"
with open(path, "w") as f:
    f.write('{\n  "program": %s,\n  "units": "coordinates in bohr, charges in e",\n  "cases": [\n' % json.dumps(program))
    f.write(",\n".join("    " + json.dumps(c) for c in cases))
    f.write("\n  ]\n}\n")
print("wrote", path)
