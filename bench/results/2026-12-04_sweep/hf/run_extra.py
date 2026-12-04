"""Follow-up DUSK runs (inputs and JSON in runs_extra/). Usage: python run_extra.py"""
import json, os, subprocess

here = os.path.dirname(os.path.abspath(__file__))
EXE = r"D:\Claude_SCF\.claude\worktrees\wf_e1fcca6e-9da-1\build\win-clang-release\dusk_cli.exe"
os.makedirs(os.path.join(here, "runs_extra"), exist_ok=True)
os.makedirs(os.path.join(here, "geom_bohr"), exist_ok=True)
cases = {c["id"]: c for c in json.load(open(os.path.join(here, "cases.json")))}
inp = lambda cid: dict(l.split(" = ") for l in open(os.path.join(here, "runs", cid + ".inp")).read().splitlines())
TIGHT = dict(conv_energy="1e-13", conv_commutator="1e-11", conv_gradient="1e-11", conv_density_rms="1e-12", conv_density_max="1e-11")
BOHR = 0.52917721092  # pyscf's value
runs = []
runs.append(("r_n2str_cc-pvdz__stab", dict(inp("r_n2str_cc-pvdz"), stability_check="true")))
runs.append(("u_n2str_cc-pvdz__bs45_molden", dict(inp("u_n2str_cc-pvdz__bs45"), molden="runs_extra/u_n2str_bs45.molden")))
for cid in ["r_nh4p_def2-svp", "e_agh_def2-tzvp", "e_xef2_def2-svp", "e_xef2_def2-tzvp", "i_agh_def2-tzvp", "i_xef2_def2-svp",
            "i_nh4p_cc-pvdz", "r_h2o_def2-tzvp"]:
    runs.append((cid + "__tight", dict(inp(cid), **TIGHT)))
for cid in ["r_alanine_cc-pvdz", "r_benzene_def2-svp", "e_xef2_def2-svp", "e_i2_def2-svp"]:
    g = cases[cid]["geom"]
    rows = open(os.path.join(here, "geom", g + ".xyz")).read().splitlines()
    with open(os.path.join(here, "geom_bohr", g + ".xyz"), "w") as f:
        f.write(rows[0] + "\n" + rows[1] + " (bohr, pyscf constant 0.52917721092)\n")
        for r in rows[2:]:
            if r.strip():
                t = r.split()
                f.write(t[0] + " " + " ".join(f"{float(x) / BOHR:.12f}" for x in t[1:4]) + "\n")
    runs.append((cid + "__bohr", dict(inp(cid), xyz=f"geom_bohr/{g}.xyz", units="bohr")))
for name, kv in runs:
    kv["threads"] = "8"
    with open(os.path.join(here, "runs_extra", name + ".inp"), "w") as f:
        f.write("".join(f"{k} = {v}\n" for k, v in kv.items()))
    p = subprocess.run([EXE, f"runs_extra/{name}.inp", f"out=runs_extra/{name}.json"], cwd=here, capture_output=True, text=True)
    d = json.load(open(os.path.join(here, "runs_extra", name + ".json")))
    s = d.get("scf", {})
    print(name, p.returncode, d.get("error", ""), s.get("energy"), s.get("components", {}).get("nuclear"),
          s.get("lowest_hessian_eigenvalue"), s.get("criteria", {}).get("commutator"), flush=True)
