"""Compare DUSK (runs/<id>_m<mem>.json) with pyscf / ORCA (ref/out/<id>.{pyscf,orca}.json) -> results.md, results.json.
Tolerances: tolerances.md (fixed before any number was seen)."""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMS = ["8000", "200", "50", "5", "0.5"]
cases = json.load(open(HERE / "cases.json"))


def load(p):
    try:
        return json.load(open(p))
    except Exception:
        return None


rows, memrows, internal, missing = [], [], [], []


def flat(d, pre=""):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out.update(flat(v, pre + k + "."))
        elif isinstance(v, (int, float)) and not isinstance(v, bool) and k not in ("iterations", "iterations_lambda", "fock_builds"):
            out[pre + k] = v
    return out


for c in cases:
    cid = c["id"]
    runs = {m: load(HERE / "runs" / f"{cid}_m{m}.json") for m in MEMS}
    py = load(HERE / "ref" / "out" / f"{cid}.pyscf.json")
    orca = load(HERE / "ref" / "out" / f"{cid}.orca.json")
    d0 = runs["8000"]
    if not d0 or "error" in d0:
        missing.append(f"{cid}: DUSK run missing or error: {d0 and d0.get('error')}")
        continue
    if py is None:
        missing.append(f"{cid}: pyscf reference missing")
    if c["kind"] == "mpn" and orca is None:
        missing.append(f"{cid}: ORCA reference missing")

    def get(d, path):
        for k in path.split("/"):
            if d is None or k not in d:
                return None
            d = d[k]
        return d

    def add(q, dpath, ref, refname, tol, note=""):
        v = get(d0, dpath)
        if v is None or ref is None:
            missing.append(f"{cid} {q}: DUSK {v} ref {ref}")
            return
        worst = 0.0  # largest |DUSK - ref| over all memory levels
        for m in MEMS:
            vm = get(runs[m], dpath) if runs[m] else None
            if vm is not None:
                worst = max(worst, abs(vm - ref))
        rows.append(dict(case=cid, desc=f"{c['mol']} {c['ref'].upper()} {c['basis']} fc{c['nfc']}" + (f" aux={c['aux']}" if c['aux'] else "")
                         + (f" lno={c['lno']:g}" if c['lno'] is not None else "") + (f" {c['loc']}" if c['loc'] else ""),
                         quantity=q, dusk=v, ref=ref, refname=refname, diff=v - ref, worst_mem=worst, tol=tol,
                         ok=abs(v - ref) <= tol and worst <= tol, note=note))

    P = lambda k: py.get(k) if py else None
    add("E_HF", "scf/energy", P("e_hf"), "pyscf", 1e-8)
    if c["kind"] in ("conv", "mpn"):
        add("MP2 E_corr", "post/mp2/e_corr", P("mp2_corr"), "pyscf", 1e-8)
        add("MP2 E_ss", "post/mp2/e_same_spin", P("mp2_ss"), "pyscf", 1e-8)
        add("MP2 E_os", "post/mp2/e_opposite_spin", P("mp2_os"), "pyscf", 1e-8)
    if c["kind"] == "conv":
        add("CCSD E_corr", "post/ccsd(t)/e_ccsd_corr", P("ccsd_corr"), "pyscf", 1e-8)
        add("(T)", "post/ccsd(t)/e_triples", P("triples"), "pyscf", 1e-8)
    if c["kind"] == "mpn":
        O = lambda k: orca.get(k) if orca else None
        add("E_HF", "scf/energy", O("e_hf"), "ORCA", 1e-8)
        add("MP2 E_corr", "post/mp2/e_corr", O("EC_MP2"), "ORCA", 1e-8)
        for m in ("mp3", "mp4sdq", "mp4"):
            add(f"{m} E2", f"post/{m}/e2", P("mp2_corr"), "pyscf", 1e-8)
            add(f"{m} E3", f"post/{m}/e3", O("EC_MP3"), "ORCA", 1e-8)
        for m in ("mp4sdq", "mp4"):
            add(f"{m} E4(SDQ)", f"post/{m}/e4_sdq", O("EC_MP4SDQ"), "ORCA", 1e-8)
        t = O("EC_MP4SDTQ") - O("EC_MP4SDQ") if orca and "EC_MP4SDTQ" in orca else None
        add("mp4 E4(T)", "post/mp4/e4_t", t, "ORCA", 1e-8)
        tot = O("EC_MP2") + O("EC_MP3") + O("EC_MP4SDTQ") if orca and "EC_MP4SDTQ" in orca else None
        add("mp4 E_corr", "post/mp4/e_corr", tot, "ORCA", 1e-8)
        add("mp4 E_total", "post/mp4/e_total", O("E_MP4SDTQ"), "ORCA", 1e-8)
    if c["kind"] == "df":
        tol = 1e-7 if c["aux"] == "autoaux" else 1e-8
        add("naux", "post/df-mp2/naux", P("naux"), "pyscf", 0)
        add("DF-MP2 E_corr", "post/df-mp2/e_mp2", P("dfmp2_corr"), "pyscf", tol)
        add("DF-MP2 E_os", "post/df-mp2/e_mp2_os", P("dfmp2_os"), "pyscf", tol)
        add("DF-MP2 E_ss", "post/df-mp2/e_mp2_ss", P("dfmp2_ss"), "pyscf", tol)
        if "df-ccsd(t)" in c["post"]:
            add("DF-CCSD(T) e_mp2", "post/df-ccsd(t)/e_mp2", P("dfmp2_corr"), "pyscf", tol)
            add("DF-CCSD E_corr", "post/df-ccsd(t)/e_ccsd", P("dfccsd_corr"), "pyscf", tol)
            add("DF-(T)", "post/df-ccsd(t)/e_triples", P("dftriples"), "pyscf", tol)
    if c["kind"] == "local":
        mp2, ccsd, t = (P("dfmp2_corr"), P("dfccsd_corr"), P("dftriples")) if c["aux"] else (P("mp2_corr"), P("ccsd_corr"), P("triples"))
        ex = c["lno"] == 0
        tl = 1e-8 if ex else 1e-3
        add("lmp2 e_mp2_full", "post/lmp2/e_mp2_full", mp2, "pyscf", 1e-8)
        add("lmp2 e_mp2", "post/lmp2/e_mp2", mp2, "pyscf", tl)
        add("lccsd(t) e_mp2_full", "post/lccsd(t)/e_mp2_full", mp2, "pyscf", 1e-8)
        if ex:
            add("lccsd(t) e_ccsd", "post/lccsd(t)/e_ccsd", ccsd, "pyscf", tl)
        add("lccsd(t) e_ccsd_corrected", "post/lccsd(t)/e_ccsd_corrected", ccsd, "pyscf", tl)
        add("lccsd(t) e_triples", "post/lccsd(t)/e_triples", t, "pyscf", tl)

    # memory levels against the in-memory run (DUSK vs DUSK)
    f0 = flat(d0)
    for m in MEMS[1:]:
        d = runs[m]
        if not d or "error" in d:
            memrows.append(dict(case=cid, mem=m, maxdiff=None, field=(d or {}).get("error", "missing"), ok=False))
            continue
        fm = flat(d)
        keys = [k for k in f0 if (k.startswith("post.") or k.startswith("scf.energy") or k.startswith("scf.components"))]
        diffs = [(abs(fm[k] - f0[k]), k) for k in keys if k in fm and not k.endswith("naux") and "n_lno" not in k]
        absent = [k for k in keys if k not in fm]
        mx = max(diffs) if diffs else (None, "")
        memrows.append(dict(case=cid, mem=m, maxdiff=mx[0], field=mx[1] + (f" absent: {absent}" if absent else ""),
                            ok=mx[0] is not None and mx[0] <= 1e-10 and not absent))
    # internal sums (DUSK vs DUSK)
    for meth, v in d0.get("post", {}).items():
        if "e_total" in v and "e_hf" in v:
            corr = {"mp2": "e_corr", "mp3": "e_corr", "mp4sdq": "e_corr", "mp4": "e_corr"}.get(meth)
            s = v["e_hf"] + (v[corr] if corr else 0)
            if meth.startswith("ccsd"):
                s = v["e_hf"] + v["e_ccsd_corr"] + v["e_triples"]
            elif meth.startswith("df-"):
                s = v["e_hf"] + (v["e_ccsd"] + v["e_triples"] if "ccsd" in meth else v["e_mp2"])
            elif meth == "lmp2":
                s = v["e_hf"] + v["e_mp2"]
            elif meth.startswith("lccsd"):
                s = v["e_hf"] + v["e_ccsd_corrected"] + v["e_triples"]
            if abs(s - v["e_total"]) > 1e-10 or abs(v["e_hf"] - d0["scf"]["energy"]) > 1e-12:
                internal.append(f"{cid} {meth}: e_total {v['e_total']} vs sum {s}")
        if meth.startswith("mp") and meth != "mp2":
            s = v["e2"] + v["e3"] + v["e4_sdq"] + v["e4_t"]
            if abs(s - v["e_corr"]) > 1e-12:
                internal.append(f"{cid} {meth}: e_corr {v['e_corr']} vs e2+e3+e4 {s}")

fails = [r for r in rows if not r["ok"]]
memfails = [r for r in memrows if not r["ok"]]
L = ["# Correlated-energy sweep: DUSK dusk_cli against pyscf 2.15.1 / ORCA 6.1.1", "",
     f"Comparisons with an external reference: {len(rows)}, outside tolerance: {len(fails)}. "
     f"Memory-level checks (DUSK vs DUSK at memory_mb 200/50/5/0.5): {len(memrows)}, failing: {len(memfails)}. "
     f"Internal sum checks failing: {len(internal)}. Missing: {len(missing)}.", "",
     "Tolerances: `tolerances.md`. `worst over memory` = largest |DUSK - reference| over memory_mb 8000, 200, 50, 5, 0.5.", "",
     "| case | setup | quantity | DUSK | reference | ref | difference | worst over memory | tolerance | pass |",
     "|---|---|---|---|---|---|---|---|---|---|"]
for r in rows:
    L.append(f"| {r['case']} | {r['desc']} | {r['quantity']} | {r['dusk']:.12f} | {r['ref']:.12f} | {r['refname']} | {r['diff']:.2e} | "
             f"{r['worst_mem']:.2e} | {r['tol']:g} | {'yes' if r['ok'] else '**NO**'} |")
L += ["", "## Memory levels (largest difference of any energy field against memory_mb 8000)", "",
      "| case | memory_mb | max diff | field | pass |", "|---|---|---|---|---|"]
for r in memrows:
    L.append(f"| {r['case']} | {r['mem']} | {'%.1e' % r['maxdiff'] if r['maxdiff'] is not None else '-'} | {r['field']} | {'yes' if r['ok'] else '**NO**'} |")
L += ["", "## Notes (written after the comparison)", "",
      "- D4 (corr_aux=autoaux) is the only failure. DUSK's AutoAux has naux 160, pyscf 151 and ORCA 6.1.1's own AutoAux "
      "(`! RI-MP2 AutoAux PrintBasis`, AuxC for O 14s11p10d2f, H 9s2p1d; ref/orca/D4_autoaux) also 151. DUSK adds one g shell on O: "
      "src/integrals/autoaux.cpp line 49 uses l_max_aux = min(max(2 l_occ, l_occ + l_max + l_inc), 2 l_max), pyscf/ORCA "
      "min(max(2 l_val, l_max + l_inc), 2 l_max). pyscf with its AutoAux plus that g shell (exponent 2.37, ref/autoaux_g.py) "
      "gives naux 160 and DF-MP2 -0.201708023704, DF-CCSD -0.211284028629, (T) -0.003041488113: DUSK's D4 numbers within 2e-11. "
      "So the DF code is right and the auxiliary basis is not ORCA's AutoAux. A second difference in the same function: "
      "l_occ = 1 only up to Z = 18 (pyscf: Z <= 20, i.e. K and Ca get l_val 1; likewise 54 vs 56 for l_val 2); not exercised here.",
      "- Memory routes: verbosity=1 reruns at memory_mb=0.5 (probe/) print 'MO block ... on disk' for conventional MP2/CC/MPn "
      "and 'stored integrals ... kept in ...tmp' for the SCF; the df-* and l* runs only spill the SCF integrals (no "
      "memory-limited correlation path printed). Largest difference of any energy field against memory_mb 8000: 4e-13 Eh.",
      "- ORCA MP2 differs from pyscf MP2 by up to 9e-9 (DUSK-vs-pyscf 1.2e-10), inside the 1e-8 tolerance; ORCA E_HF within 1.5e-10.",
      "- LNO-truncated local runs (lno 1e-6 / 1e-7) are within 2.3e-4 Eh of the canonical values (largest: L6 CH3 UHF def2-TZVP lmp2).",
      "- ROHF references: `post=mp2` with reference=rohf is refused ('mp2: restricted open-shell references are not supported').",
      "", "## Internal sum checks failing", ""] + [f"- {x}" for x in internal] + ["", "## Missing", ""] + [f"- {x}" for x in missing]
(HERE / "results.md").write_text("\n".join(L) + "\n")
json.dump(dict(rows=rows, memrows=memrows, internal=internal, missing=missing), open(HERE / "results.json", "w"), indent=1)
print(f"compared {len(rows)}; fails {len(fails)}; mem checks {len(memrows)} fails {len(memfails)}; internal {len(internal)}; missing {len(missing)}")
for r in fails:
    print("FAIL", r["case"], r["desc"], r["quantity"], r["dusk"], r["ref"], f"{r['diff']:.2e} worst {r['worst_mem']:.2e}")
for r in memfails:
    print("MEMFAIL", r)
for x in internal + missing:
    print(x)
