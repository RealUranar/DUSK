"""Merge the three-way numbers: dusk (written by the test `ecp: three-way ...` when DUSK_THREEWAY_OUT is set), ORCA
(tests/ref/orca_ecp.json, tools/orca_ecp.py) and occ (exact entries of tests/ref/occ_ecp.json) into tests/ref/ecp_threeway.json.

    set DUSK_THREEWAY_OUT=build\\threeway_dusk.txt ; build\\win-clang-release\\tests\\dusk_tests.exe -tc="ecp: three*"
    python -I tools\\make_threeway.py

I2: occ's RHF is in the second closed-shell state, so occ is compared with dusk's value for that state (column
dusk_state_of_occ) while ORCA is compared with the ground state. ECP matrix times are dusk's wall times inside the SCF
set-up (default OpenMP threads, this machine).
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REF = ROOT / "tests" / "ref"
mol = {}
for line in (ROOT / "build" / "threeway_dusk.txt").read_text().split():
    pass
rows = [l.split() for l in (ROOT / "build" / "threeway_dusk.txt").read_text().splitlines() if l.strip()]
orca = {r["name"]: r for r in json.loads((REF / "orca_ecp.json").read_text())}
occ = {(e["name"]): e for e in json.loads((REF / "occ_ecp.json").read_text()) if e["method"] == "hf" and e["df_basis"] is None}
out = []
for name, e, it, t, e_state in rows:
    e, t = float(e), float(t)
    row = {"molecule": name, "dusk": e, "dusk_iterations": int(it), "ecp_matrix_wall_s": t,
           "orca": orca[name]["energy"], "orca_iterations": orca[name]["iterations"],
           "orca_nuclear_repulsion": orca[name]["nuclear_repulsion"]}
    row["dusk_minus_orca"] = e - row["orca"]
    if name in occ:
        row["occ"] = occ[name]["energy"]
        row["occ_iterations"] = occ[name]["iterations"]
        ref_m = float(e_state) if e_state != "nan" else e
        if e_state != "nan":
            row["dusk_state_of_occ"] = ref_m
            row["note"] = "occ RHF converged to the second closed-shell state; dusk compared on that state"
        row["dusk_minus_occ"] = ref_m - row["occ"]
        row["occ_minus_orca"] = row["occ"] - row["orca"] if e_state == "nan" else None
    out.append(row)
(REF / "ecp_threeway.json").write_text(json.dumps(out, indent=1) + "\n")
for r in out:
    print(f"{r['molecule']:7s} dusk-ORCA {r['dusk_minus_orca']:+.2e}  dusk-occ {r.get('dusk_minus_occ', float('nan')):+.2e}  "
          f"occ-ORCA {r.get('occ_minus_orca') if r.get('occ_minus_orca') is not None else float('nan'):+.2e}  ecp {r['ecp_matrix_wall_s']:.2f} s")
