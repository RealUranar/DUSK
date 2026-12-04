"""Compare DUSK (json/) with pyscf (refs/pyscf_ref.json) and ORCA (refs/orca_ref.json); writes results.md and results.json."""
import json
from pathlib import Path

from cases import FD_RUNS, FD_STEPS, RUN, RUNS

HERE = Path(__file__).resolve().parent
PY = json.loads((HERE / "refs" / "pyscf_ref.json").read_text())
OR = {k: v for f in ("orca_ref_a.json", "orca_ref_b.json") for k, v in json.loads((HERE / "refs" / f).read_text()).items()}
ROWS = []


def dj(name):
    p = HERE / "json" / f"{name}.json"
    return json.loads(p.read_text()) if p.exists() else {"error": "missing"}


def add(cat, case, qty, d, r, tol, src):
    """cat: verify | internal | setup | info. Vectors: max abs component difference."""
    if d is None or r is None:
        ROWS.append(dict(cat=cat, case=case, qty=qty, dusk=d, ref=r, diff=None, tol=tol, ok=False, src=src))
        return
    dv, rv = (d, r) if isinstance(d, list) else ([d], [r])
    diff = max(abs(a - b) for a, b in zip(dv, rv)) if len(dv) == len(rv) else float("inf")
    ROWS.append(dict(cat=cat, case=case, qty=qty, dusk=d, ref=r, diff=diff, tol=tol, ok=(tol is None or diff <= tol), src=src))


def dens(js, p, kind):
    try:
        x = js["post"][p]["densities"][kind]
        return x["dipole"], x["mulliken_charges"]
    except (KeyError, TypeError):
        return None, None


def pyscf_rows():
    for rid, mol, basis, ref, method, post, fc, dk, inv in RUNS:
        js, py = dj(rid), PY.get(rid, {"error": "missing"})
        tag = f"{rid} ({ref} {method}/{basis}{f', fc={fc}' if post else ''})"
        if "error" in js or "error" in py:
            add("verify", tag, f"run failed: dusk={js.get('error')} pyscf={py.get('error')}", None, None, None, "pyscf")
            continue
        add("setup", tag, "E_SCF", js["scf"]["energy"], py["e_scf"], 1e-8, "pyscf")
        tol = 1e-6 if method == "hf" else 2e-5
        add("verify", tag, "SCF dipole", js["scf"]["dipole"], py["scf"]["dipole"], tol, "pyscf make_rdm1")
        add("verify", tag, "SCF Mulliken", js["scf"]["mulliken_charges"], py["scf"]["mulliken"], tol, "pyscf make_rdm1")
        for p in [p for p in post.split(",") if p in ("mp2", "ccsd", "ccsd(t)")]:
            add("setup", tag, f"{p} E_total", js["post"][p]["e_total"], py["post"][p], 1e-8, "pyscf")
            if dk in ("unrelaxed", "both"):
                d, q = dens(js, p, "unrelaxed")
                u = py["unrelaxed"][p]
                src = "pyscf make_rdm1" + ("" if p != "ccsd(t)" else f" (T) for_grad={inv}")
                add("verify", tag, f"{p} unrelaxed dipole", d, u["dipole"], 1e-6, src)
                add("verify", tag, f"{p} unrelaxed Mulliken", q, u["mulliken"], 1e-6, src)
            if dk in ("relaxed", "both"):
                d, q = dens(js, p, "relaxed")
                rr = py["relaxed"][p]
                add("verify", tag, f"{p} relaxed dipole", d, rr["dipole"], 2e-6, "pyscf energy FD (Richardson)")
                add("verify", tag, f"{p} relaxed Mulliken", q, rr["mulliken"], 2e-6, "pyscf energy FD (Richardson)")


# ORCA case -> (DUSK run, DUSK post key, [(DUSK density kind, ORCA dipole selector, ORCA density key)])
ORCA_MAP = {
    "h2o_mp2rel_fc0": ("h2o_cc_fc0", "mp2", [("relaxed", "Relaxed density", "pmp2re"), ("unrelaxed", "Unrelaxed density", "pmp2ur")]),
    "h2o_mp2rel_fc1": ("h2o_cc_fc1", "mp2", [("relaxed", "Relaxed density", "pmp2re"), ("unrelaxed", "Unrelaxed density", "pmp2ur")]),
    "h2o_mp3_fc0": ("h2o_mpn_fc0", "mp3", [("unrelaxed", "AUTOCI", "autocipur")]),
    "h2o_mp4sdq_fc0": ("h2o_mpn_fc0", "mp4sdq", [("unrelaxed", "AUTOCI", "autocipur")]),
    "h2o_mp4_fc0": ("h2o_mpn_fc0", "mp4", [("unrelaxed", "AUTOCI", "autocipur")]),
    "h2o_mp3_fc1": ("h2o_mpn_fc1", "mp3", [("unrelaxed", "AUTOCI", "autocipur")]),
    "h2o_ccsd_fc0": ("h2o_cc_fc0", "ccsd", [("unrelaxed", "AUTOCI", "autocipur")]),
    "h2o_ccsdt_fc0": ("h2o_cc_fc0", "ccsd(t)", [("unrelaxed", "AUTOCI", "autocipur")]),
    "nh2_mp2rel_fc1": ("nh2_cc_fc1", "mp2", [("relaxed", "Relaxed density", "pmp2re"), ("unrelaxed", "Unrelaxed density", "pmp2ur")]),
    "nh2_mp3_fc0": ("nh2_mpn_fc0", "mp3", [("unrelaxed", "AUTOCI", "autocipur")]),
    "nh2_mp4sdq_fc0": ("nh2_mpn_fc0", "mp4sdq", [("unrelaxed", "AUTOCI", "autocipur")]),
    "nh2_mp4_fc0": ("nh2_mpn_fc0", "mp4", [("unrelaxed", "AUTOCI", "autocipur")]),
    "nh2_ccsdt_fc1": ("nh2_cc_fc1", "ccsd(t)", [("unrelaxed", "AUTOCI", "autocipur")]),
}


def orca_dipole(o, sel):
    for b in o.get("dipoles", []):
        if (sel == "AUTOCI" and "AUTOCI" in b["method"].upper()) or (sel != "AUTOCI" and b["method"] == "MP2" and b["level"] == sel):
            return b["dipole"]
    return None


def orca_rows():
    for cid, (rid, p, items) in ORCA_MAP.items():
        o, js = OR.get(cid, {"error": "missing"}), dj(rid)
        tag = f"{rid} vs ORCA {cid}"
        if "error" in o or "error" in js:
            add("verify", tag, f"run failed: orca={o.get('error')} dusk={js.get('error')}", None, None, None, "ORCA")
            continue
        add("info", tag, f"{p} E_total (ORCA built-in def2-SVP)", js["post"][p]["e_total"], o["final_energy"], None, "ORCA")
        for kind, sel, key in items:
            d, q = dens(js, p, kind)
            om = o.get("mulliken", {}).get(key)
            add("verify", tag, f"{p} {kind} dipole", d, orca_dipole(o, sel), 2e-6, f"ORCA {o['method']} '{sel}'")
            add("verify", tag, f"{p} {kind} Mulliken", q, om["charges"] if om else None, 2e-6, f"ORCA orca_2json {key}")


def internal_rows():
    h1, h2 = sorted(FD_STEPS)
    for rid in FD_RUNS:
        _, mol, basis, ref, method, post, fc, dk, inv = RUN[rid]
        base = dj(rid)
        meths = ["scf"] if not post else [p for p in post.split(",")] + (["scf"] if rid != "h2o_cc_fc0" else [])
        for p in meths:
            def e(c, s, h):
                js = dj(f"fd_{rid}_{'xyz'[c]}{'+' if s > 0 else '-'}{h:g}")
                if "error" in js:
                    return float("nan")
                return js["scf"]["energy"] if p == "scf" else js["post"][p]["e_total"]
            cd = {h: [-(e(c, 1, h) - e(c, -1, h)) / (2 * h) for c in range(3)] for h in (h1, h2)}
            rich = [(4 * a - b) / 3 for a, b in zip(cd[h1], cd[h2])]
            d = base["scf"]["dipole"] if p == "scf" else dens(base, p, "relaxed")[0]
            tag = f"{rid} ({ref}, fc={fc})" if post else f"{rid} ({ref})"
            add("internal", tag, f"{'HF SCF' if p == 'scf' else p + ' relaxed'} dipole vs -dE/dF Richardson", d, rich, 2e-6, "DUSK field=")
            add("info", tag, f"{p} dipole vs -dE/dF central h={h1:g}", d, cd[h1], None, "DUSK field=")
            add("info", tag, f"{p} dipole vs -dE/dF central h={h2:g}", d, cd[h2], None, "DUSK field=")


def fmt(v):
    if v is None:
        return "-"
    if isinstance(v, list):
        return "[" + ", ".join(f"{x:.8f}" for x in v) + "]"
    return f"{v:.10f}"


def main():
    pyscf_rows()
    orca_rows()
    internal_rows()
    (HERE / "results.json").write_text(json.dumps(ROWS, indent=1))
    ver = [r for r in ROWS if r["cat"] == "verify"]
    bad = [r for r in ROWS if r["cat"] in ("verify", "internal", "setup") and not r["ok"]]
    out = ["# Densities and properties sweep: DUSK vs pyscf 2.15.1 / ORCA 6.1.1 (2026-12-04)", "",
           f"DUSK: dusk_cli of worktree wf_e1fcca6e-9da-1. Tolerances: tolerances.md (fixed before the runs).", "",
           f"* verification comparisons (against pyscf or ORCA): {len(ver)}, outside tolerance: {sum(not r['ok'] for r in ver)}",
           f"* DUSK-internal field finite differences (not verification): {sum(r['cat'] == 'internal' for r in ROWS)}, "
           f"outside: {sum(r['cat'] == 'internal' and not r['ok'] for r in ROWS)}",
           f"* setup checks (energies vs pyscf, 1e-8 Eh): {sum(r['cat'] == 'setup' for r in ROWS)}, outside: {sum(r['cat'] == 'setup' and not r['ok'] for r in ROWS)}",
           "", "Vectors: the difference is the largest absolute component difference (dipole a.u., Mulliken e).", "",
           "## Notes", "",
           "* Density definitions. pyscf: SCF `make_rdm1`; MP2/CCSD unrelaxed `make_rdm1(ao_repr=True)`; CCSD(T) unrelaxed "
           "`ccsd_t_lambda_slow` / `uccsd_t_lambda` + `_gamma1_intermediates(for_grad=True)` (orbital-invariant (T), DUSK default) or "
           "`for_grad=False` (DUSK `triples_invariant=false`, case h2o_cct_canon); relaxed = energy derivative with the operator "
           "(r_k about the origin, or the Mulliken operator (P_A S + S P_A)/2) in the SCF hcore, full SCF + MP2/CCSD/CCSD(T) re-run, "
           "steps 1e-3/2e-3, Richardson. ORCA: `%mp2 density relaxed` (pmp2re / pmp2ur) and AutoCI `density unrelaxed` (autocipur).",
           "* The two (T) definitions differ by 1.7e-4 a.u. in the unrelaxed dipole of h2o (both matched pyscf to <1e-9), so the "
           "comparison distinguishes them; the relaxed dipoles of the two agree to 2e-11, as the user guide says.",
           "* Reference-side setup corrections (made after the first ORCA pass, tolerances unchanged): ORCA's default Z-vector "
           "tolerance (3e-5) moved its relaxed MP2 dipole by 1.3e-5 a.u., and its default VeryTightSCF stopped the NH2 UHF SCF at a "
           "max density change of 2.8e-6 (SCF dipole off by 7.4e-6). Rerun with `%method Z_Tol 1e-10` and `%scf ConvCheckMode 0, "
           "TolE 1e-12, TolRMSP 1e-10, TolMaxP 1e-9, TolErr 1e-9, TolG 1e-8`: then 2e-9 to 7e-9. The first pass is kept on the cluster "
           "(orca_ref_defaultconv.json). ORCA AutoCI CCSD/CCSD(T) are converged less tightly (energies 2e-8 Eh from DUSK and pyscf, "
           "densities up to 6e-7); pyscf agrees with DUSK to 1e-10 there.",
           "* ORCA dipoles are neutral molecules only (ORCA's origin is not the coordinate origin); charged cases (h2op, ohm) are "
           "checked against pyscf only, with the dipole about the origin.", ""]
    if bad:
        out += ["## Outside tolerance", "", "| case | quantity | difference | tolerance | reference |", "|---|---|---|---|---|"]
        for r in bad:
            diff = "-" if r["diff"] is None else f"{r['diff']:.2e}"
            tol = "-" if r["tol"] is None else f"{r['tol']:.0e}"
            out.append(f"| {r['case']} | {r['qty']} | {diff} | {tol} | {r['src']} |")
        out.append("")
    for cat, title in (("verify", "Verification against pyscf / ORCA"), ("internal", "DUSK-internal: relaxed dipole vs field finite difference"),
                       ("setup", "Setup checks (energies)"), ("info", "Information only (not asserted)")):
        out += [f"## {title}", "", "| case | quantity | DUSK | reference | difference | tolerance | pass | reference source |", "|---|---|---|---|---|---|---|---|"]
        for r in (x for x in ROWS if x["cat"] == cat):
            diff = "-" if r["diff"] is None else f"{r['diff']:.2e}"
            tol = "-" if r["tol"] is None else f"{r['tol']:.0e}"
            ok = "-" if r["tol"] is None else ("yes" if r["ok"] else "**NO**")
            out.append(f"| {r['case']} | {r['qty']} | {fmt(r['dusk'])} | {fmt(r['ref'])} | {diff} | {tol} | {ok} | {r['src']} |")
        out.append("")
    (HERE / "results.md").write_text("\n".join(out))
    print("\n".join(out[:8]))
    for r in bad:
        print("BAD", r["cat"], r["case"], r["qty"], r["diff"], r["tol"])


if __name__ == "__main__":
    main()
