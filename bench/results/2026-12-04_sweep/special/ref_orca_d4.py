"""ORCA 6.1.1 D4 references: for each d4_* case of cases.json, an ORCA single point (NoIter) in bohr, and the
'Dispersion correction' line. Run on the head node:  nice python -I ref_orca_d4.py <workdir> <orca binary> [ids]
Writes ref/<id>.json {"d4": ...} and keeps orca/<id>/."""
import json
import re
import subprocess
import sys
from pathlib import Path

A2B = 1.8897261246257702
KW = {"pbe": "PBE", "b3lyp": "B3LYP", "pbe0": "PBE0", "tpss": "TPSS", "r2scan": "r2SCAN", "hf": "HF"}


def main():
    wd, orca = Path(sys.argv[1]), sys.argv[2]
    only = sys.argv[3:]
    for c in json.loads((wd / "cases.json").read_text()):
        if c["q"] != ["d4"] or (only and c["id"] not in only):
            continue
        d = wd / "orca" / c["id"]
        d.mkdir(parents=True, exist_ok=True)
        bas = "def2-SVP" if c["basis"] == "def2-svp" else "STO-3G"
        xyz = "".join(f"{s} {x * A2B:.12f} {y * A2B:.12f} {z * A2B:.12f}\n" for s, x, y, z in c["atoms"])
        (d / "inp.inp").write_text(f"! {KW[c['method']]} D4 {bas} Bohrs NoIter PrintBasis\n%pal nprocs 1 end\n"
                                   f"* xyz {c['charge']} {c['multiplicity']}\n{xyz}*\n")
        with open(d / "inp.out", "w") as f:
            subprocess.call([orca, "inp.inp"], cwd=d, stdout=f, stderr=subprocess.STDOUT)
        txt = (d / "inp.out").read_text(errors="replace")
        m = re.findall(r"Dispersion correction\s+(-?\d+\.\d+)", txt)
        f = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", txt)
        # NoIter: the final energy is the dispersion term alone (12 decimals); use it only if it matches the 9-decimal line
        if m and f and abs(float(f[-1]) - float(m[-1])) < 2e-9:
            r = {"d4": float(f[-1]), "d4_line": float(m[-1])}
        else:
            r = {"d4": float(m[-1])} if m else {"error": "no 'Dispersion correction' line"}
        (wd / "ref" / f"{c['id']}.json").write_text(json.dumps(r))
        print(c["id"], r, flush=True)


if __name__ == "__main__":
    main()
