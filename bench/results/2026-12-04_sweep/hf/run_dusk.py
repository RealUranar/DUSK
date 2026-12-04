"""Write a dusk_cli input per run and run them (3 at a time, 8 threads each). Usage: python run_dusk.py [filter]"""
import json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

here = os.path.dirname(os.path.abspath(__file__))
EXE = r"D:\Claude_SCF\.claude\worktrees\wf_e1fcca6e-9da-1\build\win-clang-release\dusk_cli.exe"
GEN = {"6-31gs", "def2-qzvp", "aug-cc-pvdz"}
flt = sys.argv[1] if len(sys.argv) > 1 else ""

runs = []
for c in json.load(open(os.path.join(here, "cases.json"))):
    if flt not in c["id"]:
        continue
    base = {"xyz": f"geom/{c['geom']}.xyz", "basis": f"gbs_gen/{c['basis']}.gbs" if c["basis"] in GEN else c["basis"],
            "charge": c["charge"], "multiplicity": c["mult"], "reference": c["ref"], "threads": 8}
    if c["jk"] == "ri":
        base.update(jk="ri", aux_basis="def2-universal-jkfit")
    elif c["jk"] != "auto":
        base["jk"] = c["jk"]
    if "lindep" in c:
        base["linear_dependence"] = c["lindep"]
    runs.append((c["id"], dict(base, convergence="tight")))
    if c["id"][0] in "re":
        runs.append((c["id"] + "__normal", dict(base)))
    if c["ref"] != "rhf":
        runs.append((c["id"] + "__stab", dict(base, convergence="tight", stability_check="true")))
    if c.get("broken"):
        runs.append((c["id"] + "__bs45", dict(base, convergence="tight", stability_check="true", broken_symmetry=45)))
        runs.append((c["id"] + "__bs45nostab", dict(base, convergence="tight", broken_symmetry=45)))

os.makedirs(os.path.join(here, "runs"), exist_ok=True)

def run(item):
    name, kv = item
    inp = os.path.join("runs", name + ".inp")
    with open(os.path.join(here, inp), "w") as f:
        f.write("".join(f"{k} = {v}\n" for k, v in kv.items()))
    t = time.time()
    p = subprocess.run([EXE, inp, f"out=runs/{name}.json"], cwd=here, capture_output=True, text=True)
    with open(os.path.join(here, "runs", name + ".log"), "w") as f:
        f.write(f"rc={p.returncode} seconds={time.time() - t:.1f}\n{p.stdout}\n{p.stderr}")
    return name, p.returncode, time.time() - t

with ThreadPoolExecutor(3) as ex:
    for name, rc, dt in ex.map(run, sorted(runs, key=lambda r: ("alanine" not in r[0], "benzene" not in r[0]))):
        print(f"{name} rc={rc} {dt:.1f}s", flush=True)
