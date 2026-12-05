"""Interleaved A/B of dusk_bench builds, cases with BENCH_OPTS; reuses bench/ab_xc.py for load measurement and stats.

python -I ab_scf.py --variant A=exe --variant B=exe --case sucrose:hf:8 --case sucrose:hf:8:second_order=on --rounds 5 --out scf.csv
python -I ab_scf.py --summary scf.csv   (scf_summary.txt)
"""
import argparse, csv, math, os, statistics, subprocess, sys, time
from pathlib import Path

WT = Path(__file__).resolve().parents[3]  # the repository root
sys.path.insert(0, str(WT / "bench"))
import ab_xc  # noqa: E402

GEOM = WT / "bench" / "geom"
Q = ["wall_run", "i_second_order", "i_ri_k", "t_ri_k_dgemm", "t_ri_k_dsyrk", "t_ri_k_factor", "i_jk_build", "iterations",
     "cpu_child_s", "other_load_pct"]


def run(exe, mol, method, threads, opts):
    cmd = [exe, str(GEOM / f"{mol}.xyz"), "def2-svp", method, "ri", "def2-universal-jkfit", str(threads), "3", "1",
           "default", "16000"]
    env = dict(os.environ)
    if opts:
        env["BENCH_OPTS"] = opts.replace(",", " ")
    b0, t0 = ab_xc.system_busy(), time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env)
    h = int(p._handle)
    cpu = 0.0
    while p.poll() is None:
        cpu = ab_xc.proc_cpu(h)
        time.sleep(0.05)
    cpu = max(cpu, ab_xc.proc_cpu(h))
    out, err = p.communicate()
    wall, busy = time.perf_counter() - t0, ab_xc.system_busy() - b0
    other = max(0.0, busy - cpu) / (wall * ab_xc.NCPU) * 100
    lines = [l for l in out.splitlines() if l.strip()]
    return (lines[-1] if p.returncode == 0 and lines else None), cpu, other, err.strip()


def measure(a):
    variants = [v.split("=", 1) for v in a.variant]
    cases = []
    for c in a.case:
        p = c.split(":")
        cases.append((p[0], p[1], int(p[2]), p[3] if len(p) > 3 else ""))
    cols = ab_xc.header(variants[0][1])
    out = Path(a.out)
    new = not out.exists()
    with out.open("a", newline="") as fh:
        w = csv.writer(fh)
        if new:
            w.writerow(["round", "variant", "case"] + cols + ["cpu_child_s", "other_load_pct"])
        for rnd in range(1, a.rounds + 1):
            for case in cases:
                k = (rnd - 1) % len(variants)
                for name, exe in variants[k:] + variants[:k]:
                    line, cpu, other, err = run(exe, *case)
                    label = ":".join(map(str, case))
                    if line is None:
                        print(f"[{rnd}] {label} {name}: FAILED {err}", flush=True)
                        continue
                    w.writerow([rnd, name, label] + line.split(",") + [f"{cpu:.3f}", f"{other:.1f}"])
                    fh.flush()
                    d = dict(zip(cols, line.split(",")))
                    print(f"[{rnd}] {label:32s} {name:4s} run {float(d['wall_run']):8.2f} so {float(d['i_second_order']):7.2f}"
                          f" ri_k {float(d['i_ri_k']):7.2f} it {d['iterations']:>3s} E {d['energy']} load {other:5.1f} %", flush=True)
    summary(out)


def summary(path):
    rows = list(csv.DictReader(open(path)))
    names, cases = [], []
    for r in rows:
        if r["variant"] not in names:
            names.append(r["variant"])
        if r["case"] not in cases:
            cases.append(r["case"])
    for c in cases:
        sel = [r for r in rows if r["case"] == c]
        print(f"\n## {c}")
        print("| quantity | " + " | ".join(f"{n} median [95 % t-int]" for n in names) + f" | ratio {names[-1]}/{names[0]} [95 %] | n |")
        print("|---|" + "---|" * len(names) + "---|---|")
        for q in Q:
            cells = []
            for n in names:
                xs = [float(r[q]) for r in sel if r["variant"] == n]
                lo, hi = ab_xc.interval(xs)
                cells.append(f"{statistics.median(xs):.4g} [{lo:.4g}, {hi:.4g}]" if xs else "-")
            # paired per round ratios last/first
            by = {}
            for r in sel:
                by.setdefault(r["round"], {})[r["variant"]] = float(r[q])
            lr = [math.log(v[names[-1]] / v[names[0]]) for v in by.values()
                  if names[0] in v and names[-1] in v and v[names[0]] > 0 and v[names[-1]] > 0]
            if len(lr) >= 2:
                m, s = statistics.fmean(lr), statistics.stdev(lr)
                h = ab_xc.t95(len(lr) - 1) * s / math.sqrt(len(lr))
                rat = f"{math.exp(m):.3f} [{math.exp(m - h):.3f}, {math.exp(m + h):.3f}]"
            else:
                rat = "-"
            print(f"| {q} | " + " | ".join(cells) + f" | {rat} | {len(lr)} |")
        es = {n: [r["energy"] for r in sel if r["variant"] == n] for n in names}
        e0 = float(es[names[0]][0]) if es[names[0]] else float("nan")
        print("energies minus first A: " + "; ".join(f"{n}: " + ", ".join(f"{float(e) - e0:.2e}" for e in es[n]) for n in names))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", action="append", default=[])
    ap.add_argument("--case", action="append", default=[])
    ap.add_argument("--rounds", type=int, default=5)
    ap.add_argument("--out", default="ab.csv")
    ap.add_argument("--summary")
    a = ap.parse_args()
    summary(a.summary) if a.summary else measure(a)
