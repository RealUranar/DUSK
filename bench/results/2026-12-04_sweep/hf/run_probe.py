"""DUSK runs of cases_probe.json (inputs/JSON in runs_probe/). Usage: python run_probe.py"""
import json, os, subprocess

here = os.path.dirname(os.path.abspath(__file__))
EXE = r"D:\Claude_SCF\.claude\worktrees\wf_e1fcca6e-9da-1\build\win-clang-release\dusk_cli.exe"
os.makedirs(os.path.join(here, "runs_probe"), exist_ok=True)
for c in json.load(open(os.path.join(here, os.environ.get("CASES", "cases_probe.json")))):
    kv = dict(xyz=f"geom/{c['geom']}.xyz", basis=f"dusk_basis/{c['basis']}.gbs", charge=c["charge"], multiplicity=c["mult"],
              convergence="tight", conv_commutator="1e-11", conv_gradient="1e-11", threads=8)
    open(os.path.join(here, "runs_probe", c["id"] + ".inp"), "w").write("".join(f"{k} = {v}\n" for k, v in kv.items()))
    p = subprocess.run([EXE, f"runs_probe/{c['id']}.inp", f"out=runs_probe/{c['id']}.json"], cwd=here, capture_output=True, text=True)
    d = json.load(open(os.path.join(here, "runs_probe", c["id"] + ".json")))
    s = d.get("scf", {})
    print(c["id"], p.returncode, d.get("error", ""), s.get("energy"), s.get("components", {}).get("one_electron"), d.get("nuclear_charges"), flush=True)
