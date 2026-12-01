"""Generate the D4 reference numbers for tests/test_d4.cpp -> tests/ref/d4_ref.json.

Reference program (numerical reference only, none of its code is used by DUSK):
dftd4-python 4.3.1 (conda-forge): DispersionModel(...).get_dispersion(DampingParam(...), grad=False)["energy"],
get_properties() for the pairwise C6 ("c6 coefficients", the charge-scaled ones of the two-body term), the coordination
numbers and the EEQ charges.
Run inside the reference environment:   ~/dusk-work/ref-env/bin/python -I tools/gen_d4_refs.py
Geometries: the 15 molecules of tests/ref/eeq_ref.json (same bohr coordinates, so both programs get identical input)
plus the water dimer (S22 geometry, angstrom, converted with DUSK's bohr_per_angstrom) and its two monomers.
Runs per molecule: functionals pbe and b3lyp (by method name, i.e. also testing DUSK's parameter table); two-body only
(s9 = 0, explicit published parameters) for water, ch3f and alanine; six more functionals (pbe0 tpss r2scan wb97x hf blyp)
on water, alanine and iodobenzene.
Tolerances applied by the C++ test (fixed before any number was produced): total energy 1e-9 Eh, every pairwise C6
1e-6 relative.
"""
import json
from pathlib import Path

import numpy as np
import dftd4
from dftd4.interface import DampingParam, DispersionModel

BOHR_PER_ANGSTROM = 1.8897261246257702
ROOT = Path(__file__).resolve().parent.parent
EEQ = json.loads((ROOT / "tests" / "ref" / "eeq_ref.json").read_text())

# published bj-eeq-atm values (Caldeweyher et al. 2019), explicit use for the two-body-only runs
EXPLICIT = {
    "pbe": dict(s6=1.0, s8=0.95948085, a1=0.38574991, a2=4.80688534),
    "b3lyp": dict(s6=1.0, s8=2.02929367, a1=0.40868035, a2=4.53807137),
}
DFTD4_NAME = {"wb97x": "wb97x-2008"}  # dftd4-python 4.3.1: plain "wb97x" is the 2013 (wB97X-V based) set
TWO_BODY = ("water", "ch3f", "alanine")
MORE = ("water", "alanine", "iodobenzene")
MORE_FUNCS = ("pbe0", "tpss", "r2scan", "wb97x", "wb97x-2008", "hf", "blyp")

DIMER = [(8, -1.551007, -0.114520, 0.000000), (1, -1.934259, 0.762503, 0.000000), (1, -0.599677, 0.040712, 0.000000),
         (8, 1.350625, 0.111469, 0.000000), (1, 1.680398, -0.373741, -0.758561), (1, 1.680398, -0.373741, 0.758561)]


def mol(name, z, xyz_bohr, charge):
    return {"name": name, "charge": charge, "Z": z, "xyz_bohr": xyz_bohr}


def energy(m, **param):
    model = DispersionModel(np.array(m["Z"]), np.array(m["xyz_bohr"]), charge=float(m["charge"]))
    return float(model.get_dispersion(DampingParam(**param), grad=False)["energy"])


molecules = [mol(c["name"], c["Z"], c["xyz_bohr"], c["charge"]) for c in EEQ["cases"]]
dimer = lambda sel: [(z, [x * BOHR_PER_ANGSTROM, y * BOHR_PER_ANGSTROM, w * BOHR_PER_ANGSTROM]) for z, x, y, w in sel]
for name, sel in (("water_dimer", DIMER), ("water_dimer_A", DIMER[:3]), ("water_dimer_B", DIMER[3:])):
    d = dimer(sel)
    molecules.append(mol(name, [a for a, _ in d], [b for _, b in d], 0))

out = []
for m in molecules:
    model = DispersionModel(np.array(m["Z"]), np.array(m["xyz_bohr"]), charge=float(m["charge"]))
    p = model.get_properties()
    n = len(m["Z"])
    c6 = np.array(p["c6 coefficients"]).reshape(n, n)
    runs = []

    def add(method, s9_mode, func):
        runs.append({"functional": method, "two_body_only": s9_mode, "energy": func})

    for method in ("pbe", "b3lyp"):
        e_name = energy(m, method=method)
        add(method, False, e_name)
        # explicit parameters must reproduce the by-name run (guards the numbers written above)
        assert abs(energy(m, **EXPLICIT[method]) - e_name) < 1e-10, (m["name"], method)
        if m["name"] in TWO_BODY:
            add(method, True, energy(m, s9=0.0, **EXPLICIT[method]))
    if m["name"] in MORE:
        for method in MORE_FUNCS:
            # by name; DUSK's "wb97x" is the 2008 functional, which dftd4-python 4.3.1 calls "wb97x-2008"
            add(method, False, energy(m, method=DFTD4_NAME.get(method, method)))
    out.append({**m, "q": [float(v) for v in p["partial charges"]], "cn": [float(v) for v in p["coordination numbers"]],
                "c6": [float(v) for v in c6.ravel()], "runs": runs})
    print(m["name"], ["%s%s %.12f" % (r["functional"], "/2b" if r["two_body_only"] else "", r["energy"]) for r in runs][:4])

program = ("dftd4-python %s (conda-forge), DispersionModel.get_dispersion(DampingParam(method=...)), get_properties()"
           % dftd4.__version__)
path = ROOT / "tests" / "ref" / "d4_ref.json"
with open(path, "w") as f:
    f.write('{\n  "program": %s,\n  "units": "coordinates in bohr, energies in Eh, C6 in Eh bohr^6",\n  "cases": [\n'
            % json.dumps(program))
    f.write(",\n".join("    " + json.dumps(c) for c in out))
    f.write("\n  ]\n}\n")
print("wrote", path)
