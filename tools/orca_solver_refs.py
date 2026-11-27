"""ORCA references for the ROHF and stability-analysis cases of tests/test_solver.cpp: def2-SVP, exact integrals
(NoRI NoCOSX), VeryTightSCF, coordinates in bohr converted with bite's constant (the same numbers DUSK uses).
    python -I tools\\orca_solver_refs.py      -> tests/ref/orca_solver.json
ROHF: ORCA's own ROHF (no stability analysis exists for it there). UHF singlets: STABPerform with
STABRestartUHFifUnstable from the spin-symmetric guess, i.e. ORCA's own instability following."""
import json
import math
import re
import subprocess
import sys
from pathlib import Path

ORCA = Path(r"C:\ORCA_6.1.0\orca.exe")
ROOT = Path(__file__).resolve().parent.parent
WORK = ROOT / "build" / "orca_solver"
OUT = ROOT / "tests" / "ref" / "orca_solver.json"
BOHR = 1.8897261246257702  # bite::bohr_per_angstrom
SYM = {1: "H", 6: "C", 8: "O"}


def stretched_water():
    r, a = 2.0, 104.5 / 2 * math.pi / 180
    return [(8, (0, 0, 0)), (1, (0, r * math.sin(a), -r * math.cos(a))), (1, (0, -r * math.sin(a), -r * math.cos(a)))]


CASES = [
    # name, method, atoms (angstrom, as in the tests), multiplicity, stability
    ("methyl_rohf", "ROHF", [(6, (0, 0, 0)), (1, (1.079, 0, 0)), (1, (-0.5395, 0.934441, 0)), (1, (-0.5395, -0.934441, 0))], 2, False),
    ("o2_rohf", "ROHF", [(8, (0, 0, 0)), (8, (0, 0, 1.208))], 3, False),
    ("o2_uhf", "UHF", [(8, (0, 0, 0)), (8, (0, 0, 1.208))], 3, False),
    ("h2_stretched_uhf", "UHF", [(1, (0, 0, 0)), (1, (0, 0, 2.5))], 1, True),
    ("water_stretched_uhf", "UHF", stretched_water(), 1, True),
]


def run(name, method, atoms, mult, stab):
    d = WORK / name
    d.mkdir(parents=True, exist_ok=True)
    lines = [f"{SYM[z]} {x * BOHR:.15f} {y * BOHR:.15f} {w * BOHR:.15f}" for z, (x, y, w) in atoms]
    inp = f"! {method} def2-SVP NoRI NoCOSX VeryTightSCF Bohrs\n"
    if stab:
        inp += "%scf\n  STABPerform true\n  STABRestartUHFifUnstable true\nend\n"
    inp += f"* xyz 0 {mult}\n" + "\n".join(lines) + "\n*\n"
    (d / "w.inp").write_text(inp)
    with open(d / "w.out", "w") as so:
        subprocess.run([str(ORCA), "w.inp"], cwd=d, stdout=so, stderr=subprocess.STDOUT, timeout=1800)
    out = (d / "w.out").read_text(errors="replace")
    r = {"name": name, "method": method, "multiplicity": mult, "stability": stab, "input": inp}
    m = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", out)
    r["energy"] = float(m[-1]) if m else None
    m = re.findall(r"Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)", out)
    r["s_squared"] = float(m[-1]) if m else None
    r["unstable_found"] = "UNSTABLE" in out.upper() and stab
    r["terminated_normally"] = "ORCA TERMINATED NORMALLY" in out
    return r


def main():
    res = [run(*c) for c in CASES]
    OUT.write_text(json.dumps({"orca": "6.1.0", "basis": "def2-SVP", "cases": res}, indent=1))
    for r in res:
        print(f"{r['name']:22s} {r['energy']} <S^2> {r['s_squared']} normal={r['terminated_normally']}")
    return 0 if all(r["terminated_normally"] and r["energy"] is not None for r in res) else 1


if __name__ == "__main__":
    sys.exit(main())
