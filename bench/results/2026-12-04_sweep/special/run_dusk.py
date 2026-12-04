"""Run every case of cases.json with dusk_cli (cwd runs/), 3 at a time; gly15 last, alone. Writes runs/<id>.json, .log, .rc;
then the example programs (field_scan, c_api_demo, c_tour) into runs/examples.txt. Result line: runs/_done.txt"""
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs"
BIN = Path(r"D:\Claude_SCF\.claude\worktrees\wf_e1fcca6e-9da-1\build\win-clang-release")
CLI = BIN / "dusk_cli.exe"


def run(cid):
    t = time.time()
    with open(RUNS / f"{cid}.log", "w") as log:
        rc = subprocess.call([str(CLI), f"{cid}.inp", f"out={cid}.json"], cwd=RUNS, stdout=log, stderr=subprocess.STDOUT)
    (RUNS / f"{cid}.rc").write_text(f"{rc} {time.time() - t:.1f}\n")
    return cid, rc


def main():
    only = sys.argv[1:]
    ids = [c["id"] for c in json.loads((HERE / "cases.json").read_text())]
    if only:
        ids = [i for i in ids if any(o in i for o in only)]
    small = [i for i in ids if not i.startswith("g15_")]
    with ThreadPoolExecutor(3) as ex:
        res = list(ex.map(run, small))
    res += [run(i) for i in ids if i.startswith("g15_")]
    if not only:
        out = []
        for args in (["field_scan.exe", str(HERE / "geom" / "water.xyz"), "def2-svp", "0.02", "4"], ["c_api_demo.exe"], ["c_tour.exe"]):
            p = subprocess.run([str(BIN / args[0])] + args[1:], cwd=RUNS, capture_output=True, text=True)
            out.append(f"### {' '.join(args)} rc={p.returncode}\n{p.stdout}{p.stderr}")
        (RUNS / "examples.txt").write_text("\n".join(out))
    (RUNS / "_done.txt").write_text(" ".join(f"{c}:{r}" for c, r in res) + "\n")


if __name__ == "__main__":
    main()
