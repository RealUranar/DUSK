"""Tables for docs/performance.md from the two overnight CSVs (standard library only).

    python -I bench\analyse_overnight.py [--results bench\results] [--no-warmup] [--section NAME]

Prints markdown blocks, each started by a line `<!-- name -->`. Statistics are the ones of run_bench.py --summary:
median with a 95 % bootstrap percentile interval of the median (2000 resamples, seed 20261127), no interval for n < 3;
ratios are formed per (pass, round) from arms that ran in the same round and carry their own interval.
Pass 1 = 2026-11-26_overnight.csv (all groups), pass 2 = 2026-11-27_overnight2.csv (group a, alanine only). Group a pools both.
"""
import argparse, csv, math, random, statistics, sys
from pathlib import Path

P1, P2 = "2026-11-26_overnight.csv", "2026-11-27_overnight2.csv"
NAN = float("nan")


def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return NAN


def load(res, nowarm):
    rows = []
    for k, name in ((1, P1), (2, P2)):
        with open(Path(res) / name, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                r["pass"] = k
                rows.append(r)
    allrows = rows
    ok = [r for r in rows if r.get("status") == "ok" and not (nowarm and r.get("warmup") == "1")]
    return allrows, ok


def boot(xs, stat=statistics.median, B=2000, seed=20261127):
    xs = [x for x in xs if x == x]
    n = len(xs)
    if n == 0:
        return NAN, NAN, NAN, 0
    m = stat(xs)
    if n < 3:
        return m, NAN, NAN, n
    rng = random.Random(seed)
    bs = sorted(stat([xs[rng.randrange(n)] for _ in range(n)]) for _ in range(B))
    return m, bs[int(0.025 * B)], bs[int(0.975 * B) - 1], n


def ci(t, d=2):
    m, lo, hi, n = t
    if n == 0:
        return "-"
    return f"{m:.{d}f}" if lo != lo else f"{m:.{d}f} [{lo:.{d}f}, {hi:.{d}f}]"


def rat(t, d=2):
    """ratio with verdict: an interval containing 1 is 'no difference'; n < 3 has no interval."""
    m, lo, hi, n = t
    if n == 0:
        return "-"
    if lo != lo:
        return f"{m:.{d}f} (n={n}, no interval)"
    return f"{m:.{d}f} [{lo:.{d}f}, {hi:.{d}f}]" + (" no difference" if lo <= 1 <= hi else "")


def val(r, k):
    if k == "proc":
        return f(r.get("proc_wall_s"))
    if r["tool"] == "occ":
        run, tot, it = f(r.get("occ_scf_s")), f(r.get("proc_wall_s")), f(r.get("occ_iterations"))
    else:
        run, tot, it = f(r.get("wall_run")), f(r.get("wall_total")), f(r.get("iterations"))
    return {"run": run, "total": tot, "it": it, "spi": run / it if it else NAN}[k]


def pairs(ra, rb, k):
    """per-(pass, round) ratio val(a)/val(b) for rows of two arms of the same block"""
    a = {(r["pass"], r["round"]): r for r in ra}
    b = {(r["pass"], r["round"]): r for r in rb}
    return [val(a[x], k) / val(b[x], k) for x in a if x in b and val(a[x], k) > 0 and val(b[x], k) > 0]


def med(xs):
    xs = [x for x in xs if x == x]
    return statistics.median(xs) if xs else NAN


def table(head, rows):
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]


def sec_cols(rows):
    return [k for k in rows[0] if k.startswith("t_") and k != "t_untimed"]


def fit_slope(pts):
    """slope of log y on log x through the per-x medians; interval = bootstrap resampling the runs within each x"""
    def slope(xy):
        lx, ly = [math.log(x) for x, _ in xy], [math.log(y) for _, y in xy]
        mx, my = statistics.fmean(lx), statistics.fmean(ly)
        return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)
    pts = [(x, ys) for x, ys in pts if x > 0 and ys and all(y > 0 for y in ys)]
    if len(pts) < 3:
        return NAN, NAN, NAN, len(pts)
    s0 = slope([(x, statistics.median(ys)) for x, ys in pts])
    rng = random.Random(20261127)
    bs = sorted(slope([(x, statistics.median([ys[rng.randrange(len(ys))] for _ in ys])) for x, ys in pts]) for _ in range(2000))
    return s0, bs[50], bs[1949], len(pts)


def blocks_a(ok, passes=(1, 2)):
    b = {}
    for r in ok:
        if r["group"] == "a" and r["pass"] in passes:
            b.setdefault(r["block"], {}).setdefault(r["arm"], []).append(r)
    return b


def order(k):
    return (k.split("/")[1] != "alanine", {"hf": 0, "pbe": 1, "b3lyp": 2, "r2scan": 3}[k.split("/")[2].split("-")[0]])


# ---------------------------------------------------------------- sections
def out_machine(allrows, ok):
    out = ["<!-- load -->"]
    rows = []
    for p in (1, 2):
        for tool in ("occ", "dusk"):
            ls = sorted(f(r["other_load_mean_pct"]) for r in allrows if r["pass"] == p and r["tool"] == tool)
            if ls:
                q = lambda x: ls[min(len(ls) - 1, int(x * len(ls)))]
                rows.append([p, tool, len(ls), f"{q(.05):.1f}", f"{q(.25):.1f}", f"{q(.5):.1f}", f"{q(.75):.1f}", f"{q(.95):.1f}", f"{ls[-1]:.1f}"])
    out += table(["pass", "tool", "runs", "p5", "p25", "median", "p75", "p95", "max"], rows)
    # does a run that saw more load take longer? Spearman rank correlation of time / case median with the load, group a
    def rank(xs):
        o = sorted(range(len(xs)), key=lambda i: xs[i])
        rk = [0.0] * len(xs)
        for j, i in enumerate(o):
            rk[i] = j
        return rk
    out += ["", "Spearman correlation of (time / median of its case) with the other-process load during the run, group a, per arm:", ""]
    rows = []
    items = {}
    for r in ok:
        if r["group"] == "a":
            items.setdefault(r["item"], []).append(r)
    for arm in ("occ", "ms-occconv", "ms-default"):
        xs, ls = [], []
        for it, rs in items.items():
            if rs[0]["arm"] == arm and len(rs) >= 5:
                m = med([val(r, "run") for r in rs])
                for r in rs:
                    xs.append(val(r, "run") / m), ls.append(f(r["other_load_mean_pct"]))
        ra, rb = rank(xs), rank(ls)
        ma, mb = statistics.fmean(ra), statistics.fmean(rb)
        rho = sum((a - ma) * (b - mb) for a, b in zip(ra, rb)) / math.sqrt(sum((a - ma) ** 2 for a in ra) * sum((b - mb) ** 2 for b in rb))
        rows.append([arm, len(xs), f"{rho:.2f}"])
    out += table(["arm", "runs", "rho"], rows) + [""]
    return out


def out_grid(ok):
    out = ["<!-- grids -->"]
    rows, seen = [], set()
    for b, arms in sorted(blocks_a(ok, (1,)).items(), key=lambda kv: order(kv[0])):
        o, d = arms.get("occ", []), arms.get("ms-default", [])
        if not o or b.endswith("hf-ri/t8") or b.endswith("hf-ri/t24") or b.endswith("hf-ri/t32"):
            continue
        if b.rsplit("/", 1)[0] in seen:
            continue
        seen.add(b.rsplit("/", 1)[0])
        dE = [abs(f(x["energy"]) - f(y["energy"])) for x, y in zip(sorted(d, key=lambda r: r["round"]), sorted(o, key=lambda r: r["round"]))]
        po, pd = med([f(r["occ_grid_pts"]) for r in o]), med([f(r["npts"]) for r in d])
        rows.append([b[2:].rsplit("/", 1)[0], int(po), int(pd), f"{pd / po:.3f}", f"{f(d[0]['energy']) - f(o[0]['energy']):+.2e}", f"{max(dE):.1e}"])
    out += table(["case", "occ grid points", "DUSK grid points (level 3)", "DUSK / occ", "E(DUSK default) - E(occ), round 1 (Eh)", "max abs over rounds (Eh)"], rows)
    out += ["", "HF rows (no grid): E(DUSK default) - E(occ), round 1, Eh:", ""]
    rows = []
    for b, arms in sorted(blocks_a(ok, (1,)).items(), key=lambda kv: order(kv[0])):
        if "/hf-ri/t8" in b or "/sucrose/hf-ri/t24" in b:
            rows.append([b[2:], f"{f(arms['ms-default'][0]['energy']) - f(arms['occ'][0]['energy']):+.1e}", f"{f(arms['ms-occconv'][0]['energy']) - f(arms['occ'][0]['energy']):+.1e}"])
    out += table(["case", "default convergence", "occ's convergence rule"], rows) + [""]
    return out


def a_row(arms, nowarm_note=False):
    o, c, d = arms.get("occ", []), arms.get("ms-occconv", []), arms.get("ms-default", [])
    n = len(pairs(c, o, "run"))
    return n, [ci(boot([val(r, "run") for r in o]), 3), ci(boot([val(r, "run") for r in c]), 3),
               f"{med([val(r, 'it') for r in c]):.0f} / {med([val(r, 'it') for r in o]):.0f}",
               ci(boot([val(r, "spi") for r in o]), 4), ci(boot([val(r, "spi") for r in c]), 4),
               rat(boot(pairs(c, o, "run"))), rat(boot(pairs(c, o, "spi"))), rat(boot(pairs(c, o, "total"))),
               rat(boot(pairs(c, o, "proc"))), rat(boot(pairs(d, o, "run"))), f"{med([val(r, 'it') for r in d]):.0f}"]


def out_a(ok):
    out = ["<!-- a -->"]
    allb = blocks_a(ok)
    for thr in (8, 24, 32):
        rows = []
        for b, arms in sorted(allb.items(), key=lambda kv: order(kv[0])):
            if not b.endswith(f"/t{thr}") or not arms.get("occ"):
                continue
            n, cells = a_row(arms)
            ps = sorted({r["pass"] for r in arms["occ"]})
            rows.append([b[2:].rsplit("/", 1)[0], f"{n} ({'+'.join(str(len(pairs([r for r in arms['ms-occconv'] if r['pass'] == p], [r for r in arms['occ'] if r['pass'] == p], 'run'))) for p in ps)})"] + cells)
        out += [f"**{thr} threads**", ""] + table(
            ["case", "n pairs (pass 1 + 2)", "occ SCF s", "DUSK run s (occ conv.)", "iterations DUSK / occ", "occ s/iter", "DUSK s/iter",
             "run / SCF", "per iteration", "total / occ process wall", "DUSK process wall / occ process wall", "default conv.: run / occ SCF", "default conv. iterations"], rows) + [""]
    return out


def out_pass(ok):
    out = ["<!-- passes -->"]
    rows = []
    b1, b2 = blocks_a(ok, (1,)), blocks_a(ok, (2,))
    for b in sorted(b2, key=order):
        if b not in b1:
            continue
        cells = []
        flag = []
        for k, lab in (("run", "run / SCF"), ("spi", "per iteration"), ("proc", "DUSK process wall / occ process wall")):
            t1 = boot(pairs(b1[b]["ms-occconv"], b1[b]["occ"], k))
            t2 = boot(pairs(b2[b]["ms-occconv"], b2[b]["occ"], k))
            cells += [rat(t1), rat(t2)]
            if t1[1] == t1[1] and t2[1] == t2[1] and (t1[2] < t2[1] or t2[2] < t1[1]):
                flag.append(lab)
            elif t1[1] != t1[1] or t2[1] != t2[1]:
                flag.append(lab + " (pass 2 n too small to judge)" if t2[1] != t2[1] else lab + " (n too small)")
        o1, o2 = boot([val(r, "run") for r in b1[b]["occ"]]), boot([val(r, "run") for r in b2[b]["occ"]])
        d1, d2 = boot([val(r, "run") for r in b1[b]["ms-occconv"]]), boot([val(r, "run") for r in b2[b]["ms-occconv"]])
        sep = lambda x, y: x[1] == x[1] and y[1] == y[1] and (x[2] < y[1] or y[2] < x[1])
        flag += (["occ SCF s differs"] if sep(o1, o2) else []) + (["DUSK run s differs"] if sep(d1, d2) else [])
        rows.append([b[2:].rsplit("/", 1)[0], len(b1[b]["occ"]), len(b2[b]["occ"])] + cells[:2] + cells[2:4] + [ci(o1, 3), ci(o2, 3), ci(d1, 3), ci(d2, 3), "; ".join(flag) or "agree"])
    out += table(["case", "n p1", "n p2", "run/SCF p1", "run/SCF p2", "per-iter p1", "per-iter p2", "occ SCF s p1", "occ SCF s p2", "DUSK run s p1", "DUSK run s p2",
                  "verdict (disjoint intervals)"], rows) + [""]
    return out


def out_nowarm(allrows):
    _, ok_w = load(RES, False)
    _, ok_n = load(RES, True)
    worst = (0, "")
    for b, arms in blocks_a(ok_w).items():
        an = blocks_a(ok_n).get(b)
        for k in ("run", "spi"):
            w = boot(pairs(arms["ms-occconv"], arms["occ"], k))[0]
            n = boot(pairs(an["ms-occconv"], an["occ"], k))[0]
            if abs(w - n) / w > worst[0]:
                worst = (abs(w - n) / w, f"{b} {k}: {w:.3f} with, {n:.3f} without first runs")
    return ["<!-- nowarmup -->", f"Largest change of any group-a median ratio when the first run of every case is left out: {100 * worst[0]:.1f} % ({worst[1]}).", ""]


def cat_sections(r):
    """seconds per section name with xc_blocks split by the CPU shares of its stages"""
    out = {}
    for sc in sec_cols([r]):
        out[sc[2:]] = f(r[sc])
    xb = out.pop("xc_blocks", 0.0)
    c = {k: f(r["c_" + k]) for k in ("ao_values", "density", "libxc", "vxc_assembly")}
    s = sum(c.values())
    if xb and s > 0:
        for k in c:
            out["xc:" + k] = xb * c[k] / s
    out["untimed"] = f(r["t_untimed"])
    return out


def b_cases(ok):
    mat = {}
    for r in ok:
        if r["tool"] == "dusk" and r["case_conv"] == "default" and r["case_opts"] == "" and r["group"] in ("a", "b"):
            mat.setdefault((r["case_mol"], r["case_basis"], r["case_method"] + "-" + r["case_jk"], int(r["case_threads"])), []).append(r)
    return mat


def out_b(ok):
    out = ["<!-- b -->"]
    mat = b_cases(ok)
    rows = []
    for k in sorted(mat, key=lambda k: (k[0] != "alanine", k[1], k[2], k[3])):
        rs = mat[k]
        sec = {}
        for r in rs:
            for n, v in cat_sections(r).items():
                sec.setdefault(n, []).append(v)
        tot = med([val(r, "total") for r in rs])
        top = sorted(((n, med(v)) for n, v in sec.items()), key=lambda kv: -kv[1])[:5]
        rows.append([f"{k[0]} {k[1]} {k[2]}", k[3], rs[0]["nbf"], len(rs), ci(boot([val(r, "total") for r in rs]), 2), f"{med([val(r, 'it') for r in rs]):.0f}",
                     f"{med([f(r['peak_ws_mb']) for r in rs]) / 1024:.2f}", f"{med([f(r['peak_commit_mb']) for r in rs]) / 1024:.2f}",
                     ", ".join(f"{n} {100 * v / tot:.0f} %" for n, v in top)])
    out += table(["case", "threads", "nbf", "n", "total s", "iterations", "peak working set GB", "peak commit GB", "top 5 sections (% of total; xc_blocks split by CPU shares)"], rows) + [""]
    return out


def out_xc(ok):
    out = ["<!-- xc -->"]
    mat = b_cases(ok)
    rows = []
    for k in sorted(mat, key=lambda k: (k[0] != "alanine", k[2], k[3])):
        if not any(x in k[2] for x in ("pbe", "b3lyp", "r2scan", "wb97x")) or k[1] != "def2-svp":
            continue
        rs = mat[k]
        c = {x: med([f(r["c_" + x]) for r in rs]) for x in ("ao_values", "density", "libxc", "vxc_assembly")}
        s = sum(c.values())
        xb = med([f(r["t_xc_blocks"]) for r in rs])
        rows.append([f"{k[0]} {k[2]}", k[3], len(rs), f"{xb:.2f}", f"{s:.1f}", f"{100 * s / (xb * k[3]):.0f} %"] + [f"{100 * c[x] / s:.1f} %" for x in c])
    out += table(["case", "threads", "n", "xc_blocks wall s", "CPU s in the four stages", "CPU s / (wall s x threads)", "ao_values (BITE)", "density (DUSK loops + dgemm)",
                  "libxc", "Vxc assembly (DUSK loops + dsyr2k)"], rows) + [""]
    return out


def out_targets(ok):
    out = ["<!-- targets -->"]
    mat = b_cases(ok)
    cases = [("sucrose", "hf-ri"), ("sucrose", "pbe-ri"), ("sucrose", "b3lyp-ri"), ("sucrose", "r2scan-ri"), ("sucrose", "wb97x-ri"), ("sucrose", "hf-direct"), ("sucrose", "hf-stored"),
             ("alanine", "hf-ri"), ("alanine", "pbe-ri")]
    own = {"XC density + Vxc assembly (xc_blocks, DUSK loops + MKL)": ["xc:density", "xc:vxc_assembly"], "RI-K dgemm + dsyrk (MKL called by DUSK)": ["ri_k_dgemm", "ri_k_dsyrk"],
           "grid_build": ["grid_build"], "RI-J (ri_j)": ["ri_j"], "fock_diag": ["fock_diag"], "guess": ["guess"], "xc, xc_alloc, xc_setup, xc_reduce, xc_response": ["xc", "xc_alloc", "xc_setup", "xc_reduce", "xc_response"],
           "stored-ERI contraction (jk_build, stored)": ["jk_build@stored"], "commutator + diis + ri_k, ri_k_factor": ["commutator", "diis", "ri_k", "ri_k_factor"], "untimed": ["untimed"]}
    bite = {"direct build_jk (jk_build, direct)": ["jk_build@direct"], "stored_eri_setup": ["stored_eri_setup"], "B-tensor set-up (ri_btensor)": ["ri_btensor"],
            "ao_values (share of xc_blocks)": ["xc:ao_values"], "ri_fitter + one_electron": ["ri_fitter", "one_electron"]}
    other = {"libxc (share of xc_blocks)": ["xc:libxc"]}
    for title, grp in (("DUSK's own code", own), ("BITE's functions", bite), ("libxc", other)):
        rows = []
        for name, secs in grp.items():
            row = [name]
            for mol, m in cases:
                rs = mat.get((mol, "def2-svp", m, 24))
                if not rs:
                    row.append("-")
                    continue
                vals = []
                for r in rs:
                    cs = cat_sections(r)
                    jk = m.split("-")[1]
                    tot = 0.0
                    for s in secs:
                        if "@" in s:
                            s0, kind = s.split("@")
                            tot += cs.get(s0, 0.0) if kind == jk else 0.0
                        else:
                            tot += cs.get(s, 0.0)
                    vals.append(100 * tot / val(r, "total"))
                row.append(f"{med(vals):.1f}")
            rows.append(row)
        out += [f"**{title}**, % of total time at 24 threads (def2-SVP, median)", ""] + table(["target"] + [f"{a} {b}" for a, b in cases], rows) + [""]
    return out


def out_c(ok):
    out = ["<!-- c -->"]
    for b in sorted({r["block"] for r in ok if r["group"] == "c"}):
        rs = [r for r in ok if r["block"] == b]
        thr = sorted({int(r["case_threads"]) for r in rs})
        by = {t: [r for r in rs if int(r["case_threads"]) == t] for t in thr}
        t0 = thr[0]
        base = med([val(r, "total") for r in by[t0]])
        best = min(thr, key=lambda t: med([val(r, "total") for r in by[t]]))
        rows = []
        for t in thr:
            sp = pairs(by[t0], by[t], "total")
            rows.append([t, len(by[t]), ci(boot([val(r, "total") for r in by[t]]), 2), rat(boot(sp), 2).replace(" no difference", ""),
                         f"{med(sp) * t0 / t:.2f}", f"{med([val(r, 'it') for r in by[t]]):.0f}", f"{med([f(r['peak_ws_mb']) for r in by[t]]) / 1024:.1f}"])
        out += [f"**{b[2:]}**: speed-up = time({t0} threads) / time(t), per round; efficiency = speed-up x {t0} / t. Fastest measured: {best} threads.", ""]
        out += table(["threads", "n", "total s", "speed-up", "efficiency", "iterations", "peak GB"], rows) + [""]
        # per-section seconds
        secs = [sc for sc, v in sorted(((sc, med([f(r[sc]) for r in by[t0]])) for sc in sec_cols(by[t0])), key=lambda kv: -kv[1]) if v > 0.02 * base][:6]
        rows = []
        for sc in secs + ["t_untimed"]:
            ms = {t: med([f(r[sc]) for r in by[t]]) for t in thr}
            lo = 8 if 8 in ms else thr[1]
            rows.append([sc[2:]] + [f"{ms[t]:.2f}" for t in thr] + [f"{ms[t0] / ms[lo]:.1f}" if ms[lo] > 0 else "-", f"{ms[lo] / ms[16]:.2f}" if 16 in ms and ms[16] > 0 else "-",
                                                             f"{ms[lo] / ms[32]:.2f}" if 32 in ms and ms[32] > 0 else "-"])
        out += table(["section s"] + [f"t={t}" for t in thr] + [f"{t0} -> 8 (x)", "8 -> 16 (x)", "8 -> 32 (x)"], rows) + [""]
        within = [t for t in thr if med([val(r, "total") for r in by[t]]) <= 1.05 * med([val(r, "total") for r in by[best]])]
        within10 = [t for t in thr if med([val(r, "total") for r in by[t]]) <= 1.10 * med([val(r, "total") for r in by[best]])]
        out += [f"smallest thread count within 5 % of the fastest: {within[0]}; within 10 %: {within10[0]}", ""]
    # occ and DUSK on sucrose HF-RI / DFT between 8, 24 (32) threads, group a, paired by round
    rows = []
    allb = blocks_a(ok)
    for mol, m in (("alanine", "hf-ri"), ("alanine", "pbe-ri"), ("alanine", "b3lyp-ri"), ("sucrose", "hf-ri"), ("sucrose", "pbe-ri"), ("sucrose", "b3lyp-ri")):
        for hi in (24, 32):
            lo, up = allb.get(f"a/{mol}/{m}/t8"), allb.get(f"a/{mol}/{m}/t{hi}")
            if not lo or not up:
                continue
            cells = []
            for arm, k in (("occ", "run"), ("ms-default", "run")):
                a, bb = {(r["pass"], r["round"]): r for r in up[arm]}, {(r["pass"], r["round"]): r for r in lo[arm]}
                cells.append(rat(boot([val(a[x], k) / val(bb[x], k) for x in a if x in bb])))
            rows.append([f"{mol} {m}", f"{hi} / 8", cells[0], cells[1]])
    out += ["**time(t threads) / time(8 threads), group a, paired by (pass, round); above 1 means more threads are slower**", ""]
    out += table(["case", "threads", "occ (SCF s)", "DUSK default conv. (run s)"], rows) + [""]
    return out


def out_headline(ok):
    out = ["<!-- headline -->"]
    allb = blocks_a(ok)
    rows = []
    for key in ("sucrose/hf-ri/t8", "sucrose/pbe-ri/t8", "sucrose/b3lyp-ri/t8", "sucrose/r2scan-ri/t24", "alanine/hf-ri/t8", "alanine/pbe-ri/t8", "alanine/b3lyp-ri/t8", "alanine/r2scan-ri/t8"):
        arms = allb["a/" + key]
        o, c = arms["occ"], arms["ms-occconv"]
        mol, m, t = key.split("/")
        rows.append([f"{mol} {m[:-3].upper()}", t[1:], ci(boot([val(r, "run") for r in o]), 3), ci(boot([val(r, "run") for r in c]), 3), rat(boot(pairs(c, o, "run"))), len(pairs(c, o, "run"))])
    return out + table(["case", "threads", "occ SCF s", "DUSK run s", "ratio DUSK / occ", "n"], rows) + [""]


def out_mem(ok):
    out = ["<!-- mem_a -->"]
    rows = []
    for b, arms in sorted(blocks_a(ok).items(), key=lambda kv: order(kv[0])):
        if not b.endswith("/t24") and not b.endswith("sucrose/hf-ri/t8"):
            continue
        g = lambda arm: med([f(r["peak_ws_mb"]) for r in arms.get(arm, [])]) / 1024
        rows.append([b[2:], f"{g('occ'):.2f}", f"{g('ms-default'):.2f}", f"{g('ms-default') / g('occ'):.2f}"])
    return out + table(["case", "occ peak working set GB (whole NoSpherA2 process)", "DUSK peak working set GB", "DUSK / occ"], rows) + [""]


def out_c2(ok):
    """compact view of group c: one table of total time (efficiency) per method, one of the section times"""
    out = ["<!-- c_compact -->"]
    meths = ["hf-ri", "pbe-ri", "b3lyp-ri", "hf-direct"]
    data = {}
    for m in meths:
        rs = [r for r in ok if r["block"] == f"c/sucrose/{m}"]
        data[m] = {t: [r for r in rs if int(r["case_threads"]) == t] for t in sorted({int(r["case_threads"]) for r in rs})}
    rows = []
    for t in sorted({t for m in meths for t in data[m]}):
        row = [t]
        for m in meths:
            if t not in data[m]:
                row.append("-")
                continue
            t0 = min(data[m])
            sp = med(pairs(data[m][t0], data[m][t], "total"))
            row.append(f"{ci(boot([val(r, 'total') for r in data[m][t]]), 2)}, eff {sp * t0 / t:.2f}")
        rows.append(row)
    out += ["total time s [95 %], n = 3 per cell (n = 3 gives an interval that is little more than min to max); eff = parallel efficiency relative to the smallest thread count of the method (1; HF direct: 4)", ""]
    out += table(["threads"] + meths, rows) + [""]
    rows = []
    for m in meths:
        t0 = min(data[m])
        base = med([val(r, "total") for r in data[m][t0]])
        secs = [sc for sc, v in sorted(((sc, med([f(r[sc]) for r in data[m][t0]])) for sc in sec_cols(data[m][t0])), key=lambda kv: -kv[1]) if v > 0.02 * base][:5]
        for sc in secs + (["t_fock_diag"] if "t_fock_diag" not in secs and m != "hf-direct" else []):
            ms = {t: med([f(r[sc]) for r in data[m][t]]) for t in data[m]}
            rows.append([m, sc[2:]] + [f"{ms[t]:.2f}" if t in ms else "-" for t in (t0, 8, 12, 16, 24, 32)] + [f"{ms[t0] / ms[8]:.1f}", f"{ms[8] / ms[16]:.2f}", f"{ms[8] / ms[32]:.2f}"])
    out += ["section times in s (median of 3); x = ratio of the two thread counts (above 1 = faster with more threads)", ""]
    out += table(["method", "section", "t_min", "t=8", "t=12", "t=16", "t=24", "t=32", "t_min -> 8 (x)", "8 -> 16 (x)", "8 -> 32 (x)"], rows) + [""]
    return out


def out_d(ok):
    out = ["<!-- d -->"]
    rows = []
    for b in sorted({r["block"] for r in ok if r["group"] == "d"}):
        arms = {}
        for r in ok:
            if r["block"] == b:
                arms.setdefault(int(r["ord"]), []).append(r)
        ref = arms[min(arms)]
        for o in sorted(arms):
            rs = arms[o]
            dE = max(abs(f(x["energy"]) - f(y["energy"])) for x, y in zip(sorted(rs, key=lambda r: r["round"]), sorted(ref, key=lambda r: r["round"])))
            rows.append([b[2:], rs[0]["arm"], len(rs), ci(boot([val(r, "total") for r in rs]), 2), f"{med([val(r, 'it') for r in rs]):.0f}",
                         "(reference)" if o == min(arms) else rat(boot(pairs(rs, ref, "total"))), "(reference)" if o == min(arms) else rat(boot(pairs(rs, ref, "spi"))),
                         f"{med([f(r['peak_ws_mb']) for r in rs]) / 1024:.2f}", "-" if o == min(arms) else f"{dE:.1e}"])
    out += table(["block", "arm", "n", "total s", "iterations", "total ratio", "s/iter ratio", "peak GB", "max abs E difference to reference (Eh)"], rows) + [""]
    return out


def out_e(ok):
    out = ["<!-- e -->"]
    for b in sorted({r["block"] for r in ok if r["group"] == "e"}):
        sizes = {}
        for r in ok:
            if r["block"] == b:
                sizes.setdefault(int(r["nbf"]), []).append(r)
        ss = sorted(sizes)
        rows = []
        for i, s in enumerate(ss):
            loc = "-" if i == 0 else f"{math.log(med([val(r, 'spi') for r in sizes[s]]) / med([val(r, 'spi') for r in sizes[ss[i - 1]]])) / math.log(s / ss[i - 1]):.2f}"
            rows.append([s, sizes[s][0]["natoms"], len(sizes[s]), ci(boot([val(r, "total") for r in sizes[s]]), 1), f"{med([val(r, 'it') for r in sizes[s]]):.0f}",
                         ci(boot([val(r, "spi") for r in sizes[s]]), 2), loc, f"{med([f(r['peak_ws_mb']) for r in sizes[s]]) / 1024:.1f}"])
        out += [f"**{b[2:]}**", ""] + table(["nbf", "atoms", "n", "total s", "iterations", "s/iter", "local exponent of s/iter from the previous size", "peak GB"], rows) + [""]
        rows = []
        for name, fn in (("total time", lambda r: val(r, "total")), ("time per iteration", lambda r: val(r, "spi")), ("peak working set", lambda r: f(r["peak_ws_mb"]))):
            sl = fit_slope([(s, [fn(r) for r in sizes[s]]) for s in ss])
            rows.append([name, f"{sl[0]:.2f} [{sl[1]:.2f}, {sl[2]:.2f}]", sl[3]])
        for sc in sec_cols(sizes[ss[0]]):
            tops = med([f(r[sc]) for r in sizes[ss[-1]]])
            if tops > 0.05 * med([val(r, "total") for r in sizes[ss[-1]]]) and all(med([f(r[sc]) for r in sizes[s]]) > 0 for s in ss):
                sl = fit_slope([(s, [f(r[sc]) for r in sizes[s]]) for s in ss])
                rows.append([f"section {sc[2:]}", f"{sl[0]:.2f} [{sl[1]:.2f}, {sl[2]:.2f}]", sl[3]])
        out += ["fitted exponents against nbf (log-log slope through per-size medians; interval resamples the runs within a size, n = 2 per size):", ""] + table(["quantity", "exponent [95 %]", "sizes"], rows) + [""]
    return out


def out_conv(allrows, ok):
    """the rule that ended the run (STATUS.md, conv_check.py): half-width of the bootstrap 95 % interval of the median run time per case"""
    items = {}
    for r in allrows:
        if r.get("status") != "ok":
            continue
        v = f(r["occ_scf_s"]) if r["tool"] == "occ" else f(r["wall_run"])
        if v == v and v > 0:
            items.setdefault((r["group"], r["item"]), []).append((r.get("warmup") == "1", v))
    rng = random.Random(1)

    def hw(xs):
        m = statistics.median(xs)
        bs = sorted(statistics.median([xs[rng.randrange(len(xs))] for _ in xs]) for _ in range(1000))
        return (bs[974] - bs[24]) / 2 / m
    per = {}
    for (g, it), vals in items.items():
        xs = [v for w, v in vals if not w] if len(vals) >= 4 else [v for _, v in vals]
        per.setdefault(g, []).append((len(xs), hw(xs) if len(xs) >= 3 else None))
    rows, allh = [], []
    for g in sorted(per):
        h = [x for n, x in per[g] if x is not None]
        allh += h
        rows.append([g, len(per[g]), len(h), f"{100 * med(h):.2f} %" if h else "-", f"{100 * max(h):.2f} %" if h else "-", f"{100 * sum(x <= .03 for x in h) / len(h):.0f} %" if h else "-"])
    out = ["<!-- convergence -->"] + table(["group", "cases (arms counted separately)", "cases with n >= 3", "median half-width", "max half-width", "share <= 3 %"], rows)
    out += ["", f"all groups: {100 * sum(x <= .03 for x in allh) / len(allh):.0f} % of {len(allh)} cases with n >= 3 have half-width <= 3 %; group a median half-width "
            f"{100 * med([x for n, x in per['a'] if x is not None]):.2f} %.", ""]
    few = sorted((g, it.replace('|', ' '), len(v)) for (g, it), v in items.items() if len(v) < 3)
    out += ["cases with fewer than 3 runs (no interval), all passes pooled:", ""] + table(["group", "case", "n"], few) + [""]
    cnt = {}
    for r in allrows:
        cnt[(r["pass"], r["group"])] = cnt.get((r["pass"], r["group"]), 0) + 1
    out += ["rows per pass and group: " + ", ".join(f"pass {p} group {g}: {n}" for (p, g), n in sorted(cnt.items())), ""]
    bad = [r for r in allrows if r.get("drop_reason") or r.get("status") != "ok"]
    out += [f"rows not ok or dropped: {len(bad)}", ""]
    return out


RES = Path(__file__).resolve().parent / "results"


def main():
    global RES
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=str(RES))
    ap.add_argument("--no-warmup", action="store_true")
    ap.add_argument("--section", default="")
    a = ap.parse_args()
    RES = Path(a.results)
    allrows, ok = load(RES, a.no_warmup)
    secs = {"load": lambda: out_machine(allrows, ok), "grids": lambda: out_grid(ok), "a": lambda: out_a(ok), "passes": lambda: out_pass(ok), "nowarmup": lambda: out_nowarm(allrows),
            "b": lambda: out_b(ok), "xc": lambda: out_xc(ok), "targets": lambda: out_targets(ok), "headline": lambda: out_headline(ok), "mem_a": lambda: out_mem(ok), "c_compact": lambda: out_c2(ok), "c_full": lambda: out_c(ok), "d": lambda: out_d(ok), "e": lambda: out_e(ok),
            "convergence": lambda: out_conv(allrows, ok)}
    for name, fn in secs.items():
        if not a.section or a.section == name:
            print("\n".join(fn()))


if __name__ == "__main__":
    main()
