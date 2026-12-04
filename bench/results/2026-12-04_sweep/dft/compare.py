"""Compare DUSK (out/*.json) with pyscf (ref/pyscf_*.json) and ORCA (ref/orca_*.json); writes results.md and prints a summary."""
import json, os
import cases as C

HERE = os.path.dirname(os.path.abspath(__file__))


def load(p):
    p = os.path.join(HERE, p)
    return json.load(open(p)) if os.path.exists(p) else None


rows, info = [], []


def add(case, q, d, r, tol, src):
    if d is None or r is None:
        rows.append((case, q, d, r, None, tol, src, "MISSING"))
        return
    diff = d - r
    rows.append((case, q, d, r, diff, tol, src, "pass" if abs(diff) <= tol else "FAIL"))


for cid, mol, xc, _ in C.cases():
    d, p = load(f"out/{cid}.json"), load(f"ref/pyscf_{cid}.json")
    ds = d["scf"] if d else None
    conv_ok = (ds or {}).get("converged") and (p or {}).get("converged")
    tag = "" if conv_ok or not (d and p) else " (not converged)"
    add(cid + tag, "E_total", ds and ds["energy"], p and p["energy"], 1e-8 if xc == "hf" else 1e-6, "pyscf")
    if mol == "water":
        add(cid, "eps_HOMO", ds and ds["orbital_energies"]["alpha"][d["nalpha"] - 1], p and p["homo"], 1e-6, "pyscf")
    if mol == "oh":
        add(cid, "<S^2>", ds and ds["s_squared"], p and p["s2"], 1e-6, "pyscf")
    if mol == "alanine":
        dd = max(abs(a - b) for a, b in zip(ds["dipole"], p["dipole"])) if ds and p else None
        add(cid, "dipole max abs dev. (au)", dd, 0.0 if dd is not None else None, 1e-5, "pyscf")
    if p and "hyb" in p:
        info.append(f"| {cid} | {p['xc_string']} | omega {p['hyb'][0]:.3f}, alpha {p['hyb'][1]:.3f}, hyb {p['hyb'][2]:.3f} | nlc {p['nlc']} |")

for cid, mol, xc, _ in C.default_grid_cases():
    d, p = load(f"out/{cid}.json"), load(f"ref/pyscf_{cid[:-3]}.json")
    add(cid, "E_total default grid", d and d["scf"]["energy"], p and p["energy"], 5e-5 if mol == "water" else 1e-4, "pyscf conv. grid")

for cid, mol, xc, d4 in C.orca_cases():
    o = load(f"ref/orca_{cid}.json")
    d = load(f"out/{cid[:-3] if d4 else cid}.json")
    name = f"{cid} (ORCA {C.XC[xc][2]})"
    if d4:
        add(name, "D4 energy", d and d.get("dispersion", {}).get("energy"), o and o.get("d4"), 1e-7, "ORCA")
        if mol == "alanine":
            add(name, "E_total (no disp.)", d and d["scf"]["energy"], o and o.get("energy") is not None and o["energy"] - o.get("d4", 0), 5e-5, "ORCA")
    else:
        add(name, "E_total", d and d["scf"]["energy"], o and o.get("energy"), 5e-5, "ORCA")


def f(x):
    return "-" if x is None else f"{x:.10f}" if abs(x) >= 1e-3 or x == 0 else f"{x:.3e}"


npass = sum(r[7] == "pass" for r in rows)
fails = [r for r in rows if r[7] != "pass"]
L = ["# DFT energy sweep: DUSK vs pyscf 2.15.1 / ORCA 6.1.1", "",
     f"{len(rows)} comparisons, {npass} pass, {len(fails)} outside tolerance or missing. Tolerances: tolerances.md (fixed before the runs).",
     "Default-grid rows are a grid-error assessment (DUSK grid=3 vs pyscf converged grid), not a correctness check.", "",
     "| case | quantity | DUSK | reference | difference | tolerance | ref | pass |", "|---|---|---|---|---|---|---|---|"]
L += [f"| {c} | {q} | {f(d)} | {f(r)} | {f(df)} | {t:.0e} | {s} | {ok} |" for c, q, d, r, df, t, s, ok in rows]
L += ["", "## Notes", "",
      "* Setup: DUSK grid=5 radial_points=300 nl_grid=3, convergence=tight (inputs/*.inp, out/*.json); pyscf (300,1454) unpruned, "
      "VV10 (75,302), pyscf's own def2-svp (not DUSK's .gbs), geometry in bohr with DUSK's constant (ref/pyscf_*.json); "
      "ORCA DefGrid3 + AngularGrid 7 + IntAcc 8, NoRI NoCOSX, SCNL for VV10, libxc's PBE mu/beta for PBE/PBE0/revPBE (ref/orca_*.json). "
      "Cluster scripts and raw outputs: /home/lukas/agent-work/dusk/2026-12-04_sweep_dft/.",
      "* Setup mismatches ruled out on the reference side: ORCA's BP86 has a PW92 local part (no libxc id; differs from "
      "libxc gga_c_p86 by 1.6e-3 and gga_c_p86vwn by 2.8e-3 Eh), so BP86 is checked against pyscf only, in both libxc variants; "
      "ORCA's default PBE constants are rounded (1.4e-5 Eh on water, 6.6e-5 on alanine), fixed with XMuePBE/CBetaPBE; "
      "pyscf oh_r2scan did not reach conv_tol_grad 1e-7 (energy already within 6e-10 of DUSK), rerun with 3e-7; "
      "the head node's /tmp and the /home quota filled during the run, the affected pyscf/ORCA cases were rerun.",
      "* Definitions: DUSK `svwn`/`lda` = lda_x + lda_c_vwn_3 (Gaussian's SVWN; identical to VWN5 closed-shell, differs open-shell: "
      "checked on OH), `svwn5` = VWN5, `b3lyp` = VWN_RPA (= ORCA B3LYP/G), `b3lyp5` = VWN5 (= ORCA B3LYP), `pbe0` = PBEh. "
      "Range-separation parameters as libxc 7.1.2 reads them are in the table below; DUSK's libxc is 6.2.2, and the energies agree to "
      "<=1.5e-7 Eh, so no parameter changed between the versions for these functionals.",
      "* SCAN grid (DUSK vs pyscf converged, water): grid 3 -4.4e-4, grid 3 + radial 200 -8.5e-6, grid 4 -2.3e-5, grid 5 -2.2e-5, "
      "grid 5 + radial 200 -3.4e-7, grid 5 + radial 300 +6.6e-7 Eh (scan_grid/*.json). The radial grid is the error; "
      "the known 2.3e-5 is DUSK's level-5 radial grid (150 points), not a definition difference.",
      "* D3: DUSK has no D3 (dispersion=none|d4). dftd4-python is not installed in the pyscf env; D4 was checked against ORCA's D4."]
L += ["", "## Functional parameters as pyscf/libxc 7 reads them (information)", "", "| case | xc | omega, alpha (full HF), beta-part | VV10 |", "|---|---|---|---|"] + info
open(os.path.join(HERE, "results.md"), "w").write("\n".join(L) + "\n")
print(f"{len(rows)} comparisons, {npass} pass")
for r in fails:
    print("  ", r[0], r[1], f(r[2]), f(r[3]), f(r[4]), r[7])
