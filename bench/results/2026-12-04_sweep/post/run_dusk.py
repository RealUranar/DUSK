"""Run every case of cases.json with dusk_cli at memory_mb 8000 (default), 200, 50, 5, 0.5 -> runs/<id>_m<mem>.{inp,json,err}.
Usage: python run_dusk.py [ids...]   (4 runs at a time, 8 threads each; each run its own scratch_dir)."""
import json
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
WT = Path("D:/Claude_SCF/.claude/worktrees/wf_e1fcca6e-9da-1")
CLI = WT / "build/win-clang-release/dusk_cli.exe"
MEMS = ["8000", "200", "50", "5", "0.5"]


def job(c, mem):
    tag = f"{c['id']}_m{mem}"
    run = HERE / "runs"
    scratch = run / "scratch" / tag
    scratch.mkdir(parents=True, exist_ok=True)
    keys = dict(xyz=(HERE / "geom" / f"{c['mol']}.xyz").as_posix(), basis=c["basis"], basis_dir=(WT / "data/basis").as_posix(),
                multiplicity=c["mult"], reference=c["ref"], post=",".join(c["post"]).replace("(t)", "_t"), frozen_core=c["nfc"],
                convergence="tight", conv_energy="1e-11", conv_commutator="1e-9", threads=8, memory_mb=mem,
                scratch_dir=scratch.as_posix())
    if c["aux"]:
        keys["corr_aux"] = c["aux"]
    if c["lno"] is not None:
        keys["lno_threshold"] = c["lno"]
    if c["loc"]:
        keys["localization"] = c["loc"]
    (run / f"{tag}.inp").write_text("".join(f"{k} = {v}\n" for k, v in keys.items()))
    t0 = time.time()
    p = subprocess.run([str(CLI), str(run / f"{tag}.inp"), f"out={(run / f'{tag}.json').as_posix()}"], capture_output=True, text=True)
    (run / f"{tag}.err").write_text(f"exit {p.returncode} seconds {time.time() - t0:.1f}\n{p.stderr[-3000:]}")
    return f"{tag} exit {p.returncode} {time.time() - t0:.1f}s"


def main(ids):
    cases = [c for c in json.load(open(HERE / "cases.json")) if not ids or c["id"] in ids]
    jobs = [(c, m) for m in MEMS for c in cases]
    with ThreadPoolExecutor(4) as ex:
        for r in ex.map(lambda a: job(*a), jobs):
            print(r, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
