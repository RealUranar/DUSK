"""Runs DUSK for every case of cases.py: the analytic gradient (out/<id>.json) and, where asked, the energies of the
central finite differences at h = 1e-3 and 5e-4 bohr (fd/<id>/<atom>_<xyz>_<sign><h>.json). Inputs are kept in in/.
Usage: python run_dusk.py [workers] [case id filter]"""
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import cases

HERE = Path(__file__).resolve().parent
TREE = Path("D:/Claude_SCF/.claude/worktrees/wf_e1fcca6e-9da-1")
EXE = TREE / "build/win-clang-release/dusk_cli.exe"
STEPS = (1e-3, 5e-4)
CONV = "convergence = tight\nconv_energy = 1e-11\nconv_commutator = 1e-9\nconv_gradient = 1e-8\nconv_density_rms = 1e-10\nconv_density_max = 1e-9\n"


def input_file(c):
    s = f"# {c['id']}\nunits = bohr\nbasis = {c['basis']}\nbasis_dir = {(TREE / 'data/basis').as_posix()}\n"
    s += f"multiplicity = {c['mult']}\nmethod = {c['method']}\nreference = {c['ref']}\n"
    if c["ri"]:
        s += "aux_basis = def2-universal-jkfit\n"
    if c["method"] != "hf":
        s += f"grid = {c['grid']}\ngrid_response = {str(c['gr']).lower()}\n"
    s += CONV + "threads = 8\n"
    p = HERE / "in" / f"{c['id']}.inp"
    p.write_text(s)
    return p


def read_xyz(p):
    lines = Path(p).read_text().splitlines()
    return [(t[0], [float(x) for x in t[1:4]]) for t in (s.split() for s in lines[2:2 + int(lines[0])])]


def write_xyz(p, atoms):
    Path(p).write_text(f"{len(atoms)}\nbohr\n" + "\n".join(f"{s} {x[0]:.12f} {x[1]:.12f} {x[2]:.12f}" for s, x in atoms) + "\n")


def run(args, out):
    if Path(out).exists():
        return
    r = subprocess.run([str(EXE), *map(str, args), f"out={out}"], capture_output=True, text=True)
    if r.returncode != 0:
        Path(str(out) + ".err").write_text(f"exit {r.returncode}\n{r.stdout}\n{r.stderr}")


def jobs(c):
    inp = input_file(c)
    xyz = HERE / "geom" / f"{c['mol']}.xyz"
    yield [inp, f"xyz={xyz}", "gradient=true"], HERE / "out" / f"{c['id']}.json"
    if not c["fd"]:
        return
    atoms = read_xyz(xyz)
    coords = [(a, k) for a in range(len(atoms)) for k in range(3)] if c["fd"] == "all" else c["fd"]
    d = HERE / "fd" / c["id"]
    d.mkdir(parents=True, exist_ok=True)
    for a, k in coords:
        for h in STEPS:
            for sgn in (+1, -1):
                tag = f"{a}_{'xyz'[k]}_{'p' if sgn > 0 else 'm'}{h:g}"
                disp = [(s, list(x)) for s, x in atoms]
                disp[a][1][k] += sgn * h
                write_xyz(d / f"{tag}.xyz", disp)
                yield [inp, f"xyz={d / f'{tag}.xyz'}"], d / f"{tag}.json"


if __name__ == "__main__":
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    filt = sys.argv[2] if len(sys.argv) > 2 else ""
    for sub in ("in", "out", "fd"):
        (HERE / sub).mkdir(exist_ok=True)
    todo = [j for c in cases.CASES if filt in c["id"] for j in jobs(c)]
    print(len(todo), "runs", flush=True)
    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(lambda j: run(*j), todo))
    print("DONE", flush=True)
