# Interleaved, self-converging timing loop for dusk_bench / dusk_post.
# python3 bench_loop.py --tree <dusk tree> --out <dir> --matrix full|tiny|smoke --threads-cap N --budget-s S [--min-n 5] [--max-rounds R]
# Writes in <out>: times.csv (one line per run), raw.csv (full dusk_bench line / dusk_post line), summary.md (after every round), DONE (last).
import argparse, csv, math, os, random, statistics, subprocess, sys, time

p = argparse.ArgumentParser()
p.add_argument("--tree", required=True)
p.add_argument("--out", required=True)
p.add_argument("--matrix", default="full")
p.add_argument("--budget-s", type=float, default=3600)  # the loop starts no run after this many seconds
p.add_argument("--min-n", type=int, default=5)
p.add_argument("--max-rounds", type=int, default=60)
p.add_argument("--run-timeout", type=float, default=1500)
p.add_argument("--threads-cap", type=int, default=0)  # tiny/smoke tests: cap every thread count
a = p.parse_args()
T0 = time.time()
BIN = a.tree + "/build/linux/"
GEOM = a.tree + "/bench/geom/"
AUX = "def2-universal-jkfit"
MEM = "100000"  # memory_mb for stored ERIs / RI tensor
T95 = [0, 12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131, 2.120, 2.110,
       2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042]  # by degrees of freedom


def t95(df):
    return T95[df] if df < len(T95) else 1.96


def thr(t):
    return min(t, a.threads_cap) if a.threads_cap else t


def scf(mol, bas, meth, jk, t):
    t = thr(t)
    return dict(id=f"scf {mol} {bas} {meth} {jk} t{t}", kind="scf", threads=t,
                argv=[BIN + "dusk_bench", GEOM + mol + ".xyz", bas, meth, jk, AUX if jk == "ri" else "-", str(t), "3", "1", "default", MEM])


def post(mol, bas, ref, mult, meth, nfc, flags, t):
    t = thr(t)
    return dict(id=f"post {mol} {bas} {ref}{mult} {meth} fc{nfc} {flags} t{t}", kind="post", threads=t,
                argv=[BIN + "dusk_post", GEOM + mol + ".xyz", bas, ref, str(mult), meth, str(nfc), "new", flags])


def build_matrix(name):
    M = []
    if name == "tiny":
        return [scf("water", "def2-svp", "pbe", "ri", 2), post("water", "def2-svp", "rhf", 1, "mp2", 0, "r", 2)]
    if name == "smoke":
        for m in ("hf", "pbe", "b3lyp", "r2scan", "wb97x"):
            for jk in ("ri", "direct", "stored"):
                M.append(scf("water", "def2-svp", m, jk, 2))
        M += [post("water", "def2-svp", r, mu, me, 0, fl, 2) for r, mu in (("rhf", 1), ("uhf", 3)) for me, fl in (("mp2", "r"), ("cc", "td"))]
        return M
    methods = ("hf", "pbe", "b3lyp", "r2scan", "wb97x")
    for mol in ("water", "alanine", "sucrose", "gly15"):          # RI-JK, all methods
        for m in methods:
            M.append(scf(mol, "def2-svp", m, "ri", 23))
    for mol in ("water", "alanine", "sucrose"):
        for m in methods:
            M.append(scf(mol, "def2-tzvp", m, "ri", 23))
    for mol in ("water", "alanine"):                               # integral-direct and stored
        for bas in ("def2-svp", "def2-tzvp"):
            for jk in ("direct", "stored"):
                for m in ("hf", "pbe", "b3lyp"):
                    M.append(scf(mol, bas, m, jk, 23))
    for jk in ("direct", "stored"):
        for m in ("hf", "pbe", "b3lyp"):
            M.append(scf("sucrose", "def2-svp", m, jk, 23))
    for m in ("hf", "pbe"):                                        # thread scaling (23 is in the matrix above)
        for t in (1, 8, 46):
            M.append(scf("sucrose", "def2-svp", m, "ri", t))
    for ref, mu in (("rhf", 1), ("uhf", 3)):                       # post-HF: water/TZVP (UHF as triplet)
        M.append(post("water", "def2-tzvp", ref, mu, "mp2", 0, "r", 23))
        M.append(post("water", "def2-tzvp", ref, mu, "cc", 0, "td", 23))
    for ref in ("rhf", "uhf"):                                     # alanine/SVP, frozen core 5 (UHF: closed-shell singlet)
        M.append(post("alanine", "def2-svp", ref, 1, "mp2", 5, "r", 23))
        M.append(post("alanine", "def2-svp", ref, 1, "cc", 5, "td", 23))
    return M


def kv(line):
    return dict(x.split("=", 1) for x in line.split() if "=" in x)


def execute(c):
    env = dict(os.environ, OMP_NUM_THREADS=str(c["threads"]), MKL_NUM_THREADS=str(c["threads"]), OMP_PLACES="cores", OMP_PROC_BIND="close")
    t = time.time()
    try:
        r = subprocess.run(c["argv"], env=env, capture_output=True, text=True, timeout=a.run_timeout)
    except subprocess.TimeoutExpired:
        return dict(ok=False, why="timeout", elapsed=time.time() - t, raw="")
    out = r.stdout.strip().splitlines()
    last = out[-1] if out else ""
    res = dict(ok=False, why=f"rc={r.returncode} {r.stderr.strip()[-200:]}", elapsed=time.time() - t, raw=last)
    if r.returncode or not last:
        return res
    if c["kind"] == "scf":
        d = dict(zip(HEADER, last.split(",")))
        if d.get("converged") != "1":
            res["why"] = "SCF not converged"
            return res
        res.update(ok=True, wall=float(d["wall_run"]), iters=d["iterations"], energy=(float(d["energy"]),), mem=d["peak_ws_mb"])
    else:
        d = kv(last)
        es = tuple(float(d[k]) for k in ("e_hf", "e_ss", "e_os", "e_ccsd", "e_t") if k in d)
        if "wall" not in d or not es:
            res["why"] = "unparsable output"
            return res
        res.update(ok=True, wall=float(d["wall"]), iters=d.get("it", ""), energy=es, mem=d.get("peak_mb", ""))
    return res


def stats(xs):
    m = statistics.fmean(xs)
    h = t95(len(xs) - 1) * statistics.stdev(xs) / len(xs) ** 0.5 if len(xs) > 1 else float("nan")
    return m, h


def converged(xs):
    if len(xs) < a.min_n:
        return False
    m, h = stats(xs)
    return h <= 0.02 * m or (m < 1 and h <= 0.02)


def write_summary(cases, S, rnd, final):
    rows = []
    nconv = 0
    for c in cases:
        s = S[c["id"]]
        xs = s["w"]
        if s["failed"] and not xs:
            rows.append(f"| {c['id']} | 0 | - | - | - | - | - | - | FAILED: {s['why']} |")
            continue
        m, h = stats(xs) if xs else (float("nan"),) * 2
        cv = converged(xs)
        nconv += cv
        de = s["maxde"]
        note = ("ENERGY MISMATCH " if de >= 1e-8 else "") + (f"{s['failed']} failed run(s): {s['why']}" if s["failed"] else "")
        rows.append(f"| {c['id']} | {len(xs)} | {m:.3f} | {h:.3f} | {min(xs) if xs else float('nan'):.3f} | {s['iters']} | {s['e0'][0] if s['e0'] else float('nan'):.10f} "
                    f"| {max(map(float, s['mem'])) if s['mem'] else 0:.0f} | {'yes' if cv else 'NO'} {note} |")
    with open(a.out + "/summary.md", "w") as f:
        f.write(f"# DUSK timing, {'FINAL' if final else 'after round ' + str(rnd)}, elapsed {(time.time() - T0) / 3600:.2f} h\n\n")
        f.write(f"converged {nconv}/{len(cases)} (>= {a.min_n} runs and 95 % t half-width <= 2 % of mean, or <= 0.02 s below 1 s). Time in s = wall_run (SCF) / wall (post step).\n\n")
        f.write("| case | n | mean s | CI half-width s | min s | iterations | energy Eh (first run) | peak MB | converged |\n|---|---|---|---|---|---|---|---|---|\n")
        f.write("\n".join(rows) + "\n")
    return nconv


os.makedirs(a.out, exist_ok=True)
HEADER = subprocess.run([BIN + "dusk_bench", "--header"], capture_output=True, text=True).stdout.strip().split(",")
cases = build_matrix(a.matrix)
S = {c["id"]: dict(w=[], e=[], e0=None, maxde=0.0, iters="", mem=[], failed=0, why="", done=False) for c in cases}
tf = open(a.out + "/times.csv", "a", newline="")
rf = open(a.out + "/raw.csv", "a")
tw = csv.writer(tf)
if tf.tell() == 0:
    tw.writerow(["case", "round", "ok", "wall_s", "iterations", "energy", "peak_mb", "elapsed_s", "why"])
rf.write("# dusk_bench columns: " + ",".join(HEADER) + "\n")
rc, rnd = 0, 0
try:
    while rnd < a.max_rounds and not all(S[c["id"]]["done"] for c in cases):
        rnd += 1
        todo = [c for c in cases if not S[c["id"]]["done"]]
        random.Random(rnd).shuffle(todo)
        for c in todo:
            if time.time() - T0 > a.budget_s:
                break
            s = S[c["id"]]
            r = execute(c)
            tw.writerow([c["id"], rnd, int(r["ok"]), r.get("wall", ""), r.get("iters", ""), r.get("energy", ""), r.get("mem", ""), f"{r['elapsed']:.1f}", r.get("why", "")])
            tf.flush()
            rf.write(f"{c['id']}|{rnd}|{r['raw']}\n")
            rf.flush()
            if r["ok"]:
                s["w"].append(r["wall"])
                s["iters"], s["mem"] = r["iters"], s["mem"] + [r["mem"] or 0]
                if s["e0"] is None:
                    s["e0"] = r["energy"]
                s["maxde"] = max(s["maxde"], max(abs(x - y) for x, y in zip(r["energy"], s["e0"])))
            else:
                s["failed"] += 1
                s["why"] = r["why"]
            if s["failed"] >= 2 or converged(s["w"]):
                s["done"] = True
        write_summary(cases, S, rnd, False)
        if time.time() - T0 > a.budget_s:
            break
except BaseException as e:
    rc = 2
    with open(a.out + "/error.txt", "w") as f:
        f.write(repr(e))
nconv = write_summary(cases, S, rnd, True)
bad = [c["id"] for c in cases if S[c["id"]]["failed"] or S[c["id"]]["maxde"] >= 1e-8]
rc = rc or (1 if bad else 0)
with open(a.out + "/DONE", "w") as f:
    f.write(f"rc={rc} converged={nconv}/{len(cases)}\n")
