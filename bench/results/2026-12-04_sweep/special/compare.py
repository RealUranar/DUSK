"""Compare DUSK (runs/, ce/ce_out.txt, runs/examples.txt) with the references (ref/) -> results.md; prints the summary."""
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
ECP_GEOM = {"hi", "agh", "auh", "ch3i", "i_atom"}
rows = []  # case, quantity, dusk, ref, diff, tol, ok


def add(case, qty, d, r, tol, rel=False):
    if d is None or r is None:
        rows.append((case, qty, d, r, None, tol, False))
        return
    diff = d - r
    ok = abs(diff) <= (tol * abs(r) if rel else tol)
    rows.append((case, qty, d, r, diff, f"{tol:g}{' rel' if rel else ''}", ok))


def load(p):
    try:
        return json.loads(p.read_text())
    except Exception:
        return None


def main():
    cases = json.loads((HERE / "cases.json").read_text())
    for c in cases:
        cid, q = c["id"], c["q"]
        d = load(HERE / "runs" / f"{cid}.json")
        rc = (HERE / "runs" / f"{cid}.rc").read_text().split()[0] if (HERE / "runs" / f"{cid}.rc").exists() else None
        r = load(HERE / "ref" / f"{cid}.json")
        if q == ["error"]:
            ok = rc == "2" and d is not None and "error" in d and "scf" not in d
            rows.append((cid, "exit 2 + error, no numbers", f"rc={rc}", "rc=2", None, "exact", ok))
            continue
        if d is None or "error" in d or r is None or "error" in r:
            rows.append((cid, "run", (d or {}).get("error", "missing") if d else "missing",
                         (r or {}).get("error", "missing")[-120:] if r else "missing", None, "-", False))
            continue
        if q == ["d4"]:
            add(cid, "D4 energy", d["dispersion"]["energy"], r["d4"], 1e-7)
            continue
        s = d["scf"]
        dft, ecp = c["method"] != "hf", c["geom"] in ECP_GEOM
        if not s["converged"] or not r.get("converged", True):
            rows.append((cid, "converged", s["converged"], r.get("converged"), None, "-", False))
        if "energy" in q:
            tol = {"g15_hf_ri": 1e-6, "g15_pbe_ri": 2e-5}.get(cid, 5e-6 if dft else 1e-7 if ecp else 1e-8)
            add(cid, "energy", s["energy"], r["energy"], tol)
        if "dipole" in q:
            for k, ax in enumerate("xyz"):
                add(cid, f"dipole {ax}", s["dipole"][k], r["dipole"][k], 1e-5 if dft else 1e-6)
        if "s2" in q:
            tol = 1e-8 if c["reference"] == "rohf" else 1e-5 if dft else 1e-6
            add(cid, "<S^2>", s["s_squared"], r["s2"], tol)
        if "hess" in q:
            add(cid, "lowest Hessian eigenvalue", s["lowest_hessian_eigenvalue"], r["hess"], 1e-4)
        if "gradient" in q:
            g, gr = d["gradient"], r["gradient"]
            dif = [a - b for ga, gb in zip(g, gr) for a, b in zip(ga, gb)]
            k = max(range(len(dif)), key=lambda i: abs(dif[i]))
            flat = [v for row in g for v in row]
            flr = [v for row in gr for v in row]
            add(cid, f"gradient (max |diff|, component {k})", flat[k], flr[k], 1e-6)
        if "nmo" in q:
            rows.append((cid, "nmo", d["nmo"], r["nmo"], d["nmo"] - r["nmo"], "exact", d["nmo"] == r["nmo"]))
        if "smin" in q:
            add(cid, "smallest kept S eigenvalue", s["smallest_overlap_eigenvalue"], r["smin"], 1e-10, rel=True)
    # example programs and CE
    x = load(HERE / "ref" / "extras.json") or {}
    ex = (HERE / "runs" / "examples.txt").read_text() if (HERE / "runs" / "examples.txt").exists() else ""
    for fz, e in re.findall(r"F_z =\s*(\S+)\s+E =\s*(\S+)", ex):
        add("field_scan.exe water", f"E at F_z={float(fz):.3f}", float(e), x.get(f"scan_{float(fz):.3f}"), 1e-7)
    m = re.search(r"RHF/def2-SVP\s+E = (\S+)", ex)
    add("c_api_demo.exe", "RHF energy", float(m[1]) if m else None, x.get("capi_rhf_energy"), 1e-7)
    m = re.search(r"dE/dz\(O\) = (\S+)", ex)
    add("c_api_demo.exe", "dE/dz(O)", float(m[1]) if m else None, x.get("capi_rhf_dEdz_O"), 1e-5)
    m = re.search(r"with callback\s+E = (\S+)\s+\(perturbation term (\S+)\)", ex)
    add("c_api_demo.exe", "energy with callback", float(m[1]) if m else None, x.get("capi_cb_energy"), 1e-7)
    add("c_api_demo.exe", "callback term E_p", float(m[2]) if m else None, x.get("capi_cb_term"), 1e-8)
    m = re.search(r"### c_tour.exe.*?\nE = (\S+)", ex, re.S)
    add("c_tour.exe (PBE, grid 3)", "energy", float(m[1]) if m else None, x.get("ctour_pbe_energy"), 1e-5)
    ce = {}
    if (HERE / "ce" / "ce_out.txt").exists():
        for ln in (HERE / "ce" / "ce_out.txt").read_text().splitlines():
            t = ln.split()
            if t and t[0].startswith(("wd_", "wna_")):
                ce[t[0]] = [float(v) for v in t[1:]]
    for tag in ("wd", "wna"):
        for k in ("energy", "energy_a", "energy_b"):
            add(f"ce_check {tag}", f"E_pol {k}", ce.get(f"{tag}_{k}", [None])[0], x.get(f"{tag}_{k}"), 1e-8)
        for k, ax in enumerate("xyz"):
            dv = ce.get(f"{tag}_fieldA_0_0_5")
            rv = x.get(f"{tag}_fieldA_0_0_5")
            add(f"ce_check {tag}", f"field of A at (0,0,5) {ax}", dv[k] if dv else None, rv[k] if rv else None, 1e-7)
    # DUSK-vs-DUSK consistency (not a verification)
    cons = []
    for a, b in (("so_w_b3lyp_on", "so_w_b3lyp_off"), ("so_w_b3lyp_soscf", "so_w_b3lyp_off"), ("so_ch3_on", "so_ch3_off"),
                 ("so_no_on", "so_no_off"), ("st_h2_bs", "st_h2_mix")):
        da, db = load(HERE / "runs" / f"{a}.json"), load(HERE / "runs" / f"{b}.json")
        if da and db and "scf" in da and "scf" in db:
            cons.append((a, b, da["scf"]["energy"] - db["scf"]["energy"]))

    def f(v):
        return f"{v:.10g}" if isinstance(v, float) else str(v)
    npass = sum(r[6] for r in rows)
    lines = ["# Special sweep: DUSK vs references", "",
             f"{len(rows)} comparisons, {npass} pass, {len(rows) - npass} outside tolerance. Tolerances: tolerances.md (fixed before the runs).",
             "References: pyscf 2.15.1 (ref/<id>.json, ref/extras.json), ORCA 6.1.1 for D4. DUSK: runs/<id>.json, runs/examples.txt, ce/ce_out.txt.", "",
             "| case | quantity | DUSK | reference | difference | tolerance | pass |", "|---|---|---|---|---|---|---|"]
    for cid, qty, d, r, diff, tol, ok in rows:
        lines.append(f"| {cid} | {qty} | {f(d)} | {f(r)} | {'' if diff is None else f'{diff:.2e}' if isinstance(diff, float) else diff} | {tol} | {'yes' if ok else '**NO**'} |")
    lines += ["", "## DUSK-vs-DUSK consistency (reported only; not a verification)", "", "| run A | run B | E_A - E_B |", "|---|---|---|"]
    lines += [f"| {a} | {b} | {e:.2e} |" for a, b, e in cons]
    tail = HERE / "notes_tail.md"
    (HERE / "results.md").write_text("\n".join(lines) + "\n" + (tail.read_text() if tail.exists() else ""))
    print(f"{len(rows)} comparisons, {npass} pass")
    for row in rows:
        if not row[6]:
            print("FAIL", row)
    for c in cons:
        print("cons", c)


if __name__ == "__main__":
    main()
