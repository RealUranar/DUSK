"""Energy differences between builds / switches (docs\\performance-rijk.md, "results did not move").

  python -I bench\\energy_ab.py --arm base=<dir> --arm new=<dir>[,ENV=VAL...] [--conv default|tight] [--threads 8]

Runs molscf_bench once per (case, arm) and prints E(arm) - E(first arm) and the iteration counts.
"""
import argparse
import os
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
G = ROOT / "bench" / "geom"
CASES = [  # label, xyz, basis, method, env
    ("water RHF", G / "water.xyz", "def2-svp", "hf", {}),
    ("alanine RHF", G / "alanine.xyz", "def2-svp", "hf", {}),
    ("sucrose RHF", G / "sucrose.xyz", "def2-svp", "hf", {}),
    ("methyl UHF", ROOT / "tests" / "ref" / "geom" / "ch3.xyz", "def2-svp", "hf", {"BENCH_UHF": "1", "BENCH_MULT": "2"}),
    ("water B3LYP", G / "water.xyz", "def2-svp", "b3lyp", {}),
]


def parse_arm(s):
    label, rest = s.split("=", 1)
    parts = rest.split(",")
    return label, Path(parts[0]).resolve(), dict(p.split("=", 1) for p in parts[1:])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--arm", action="append", default=[])
    p.add_argument("--conv", default="default")
    p.add_argument("--threads", default="8")
    p.add_argument("--memory", default="100000")
    p.add_argument("--only", default="")
    a = p.parse_args()
    arms = [parse_arm(x) for x in a.arm]
    hdr = None
    print(f"conv {a.conv}, threads {a.threads}; dE = E(arm) - E({arms[0][0]}) in Eh")
    for label, xyz, basis, method, cenv in CASES:
        if a.only and a.only not in label:
            continue
        res = []
        for name, d, env in arms:
            exe = d / "molscf_bench.exe"
            hdr = subprocess.run([str(exe), "--header"], capture_output=True, text=True).stdout.strip().split(",")
            e = dict(os.environ, **cenv, **env)
            out = subprocess.run([str(exe), str(xyz), basis, method, "ri", "def2-universal-jkfit", a.threads, "3", "1", a.conv,
                                  a.memory], capture_output=True, text=True, env=e).stdout
            line = [l for l in out.splitlines() if l.count(",") > 10]
            if not line:
                res.append((name, None, None, None))
                continue
            row = dict(zip(hdr, line[-1].split(",")))
            res.append((name, float(row["energy"]), row["iterations"], row["converged"]))
        e0 = res[0][1]
        cells = []
        for name, e, it, conv in res:
            if e is None:
                cells.append(f"{name}: FAILED")
            else:
                cells.append(f"{name}: dE {e - e0:+.2e} (it {it}{'' if conv == '1' else ' NOT CONVERGED'})")
        print(f"{label:12s} E0 {e0:.12f}  " + "  ".join(cells), flush=True)


if __name__ == "__main__":
    main()
