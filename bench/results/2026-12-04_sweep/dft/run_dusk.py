"""Run every DUSK case of cases.py (inputs/<id>.inp -> out/<id>.json); python run_dusk.py [parallel runs] [threads per run]"""
import os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
import cases as C

CLI = r"D:\Claude_SCF\.claude\worktrees\wf_e1fcca6e-9da-1\build\win-clang-release\dusk_cli.exe"
HERE = os.path.dirname(os.path.abspath(__file__))
par, threads = (int(sys.argv[1]) if len(sys.argv) > 1 else 3), (int(sys.argv[2]) if len(sys.argv) > 2 else 8)
os.makedirs(os.path.join(HERE, "inputs"), exist_ok=True)
os.makedirs(os.path.join(HERE, "out"), exist_ok=True)


def inp(cid, mol, xc, grid):
    xyz, charge, mult, ref = C.MOL[mol]
    lines = [f"xyz = {os.path.join(HERE, xyz)}", "basis = def2-svp", f"charge = {charge}", f"multiplicity = {mult}",
             f"reference = {ref}", f"method = {'hf' if xc == 'hf' else C.XC[xc][0]}", "convergence = tight",
             "max_iterations = 200", f"threads = {threads}"]
    if xc != "hf" and grid == "conv":
        lines += ["grid = 5", "radial_points = 300", "nl_grid = 3"]
    if mol in ("water", "alanine") and xc in C.D4_SET and grid == "conv":
        lines += ["dispersion = d4"]
    return "\n".join(lines) + "\n"


def run(c):
    cid = c[0]
    jf = os.path.join(HERE, "out", cid + ".json")
    if os.path.exists(jf):
        return cid, "skip", 0
    p = os.path.join(HERE, "inputs", cid + ".inp")
    open(p, "w").write(inp(*c))
    t = time.time()
    r = subprocess.run([CLI, p, f"out={jf}"], capture_output=True, text=True)
    return cid, r.returncode, time.time() - t


todo = C.cases() + C.default_grid_cases()
todo.sort(key=lambda c: (c[1] != "alanine", c[0]))  # long ones first
with ThreadPoolExecutor(par) as ex:
    for cid, rc, dt in ex.map(run, todo):
        print(cid, rc, round(dt, 1), flush=True)
