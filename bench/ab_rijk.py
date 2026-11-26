"""Interleaved A/B of two builds (or two environments) on the same cases, for docs\\performance-rijk.md.

  python -I bench\\ab_rijk.py --arm base=<dir> --arm new=<dir>[,ENV=VAL...] --exe molscf_rijk \\
         --case "bench\\geom\\sucrose.xyz def2-svp def2-universal-jkfit 8 full 4" --rounds 5 --out <csv>
  python -I bench\\ab_rijk.py --summary <csv> [--metrics k_wall,k_cpu]

Every run is a fresh process; per round each case runs once per arm, arms in alternating order (AB, BA, ...).
The other machine load during the run is sampled as in run_bench.py (busy minus the child's CPU time).
molscf_rijk lines: the first in-process repeat is dropped (page faults of fresh buffers), the process value is the
median of the rest. molscf_bench lines (one repeat per process) are taken as they are.
Summary: median, 95 % t-interval of the mean and n per (case, arm); ratio new/base per round, t-interval on the logs.
"""
import argparse
import csv
import math
import os
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_bench as rb  # noqa: E402  (load sampling, t quantiles)

_load = rb.machine_load


def _no_wait_load(seconds=1.0):
    """The machine is shared and rarely below run_bench's 12 % gate: record the load before the run, never wait."""
    _no_wait_load.last = _load(seconds)
    return 0.0


rb.machine_load = _no_wait_load
_no_wait_load.last = float("nan")

RIJK_COLS = ("xyz,basis,mode,threads,rep,nbf,naux,nocc,in_core,setup_wall,setup_cpu,k_wall,k_cpu,j_wall,j_cpu,sum_kd,sum_kk,"
             "peak_ws_mb").split(",")


def parse_arm(s):
    label, rest = s.split("=", 1)
    parts = rest.split(",")
    env = dict(p.split("=", 1) for p in parts[1:])
    return label, Path(parts[0]).resolve(), env


def bench_cols(exe_dir):
    import subprocess
    out = subprocess.run([str(exe_dir / "molscf_bench.exe"), "--header"], capture_output=True, text=True).stdout
    return out.strip().split(",")


def process_value(lines, cols, rijk):
    rows = [dict(zip(cols, l.split(","))) for l in lines]
    if not rows:
        return None
    if not rijk:
        return rows[-1]
    use = rows[1:] if len(rows) > 1 else rows
    out = dict(use[-1])
    for k in ("k_wall", "k_cpu", "j_wall", "j_cpu"):
        out[k] = str(statistics.median(float(r[k]) for r in use))
    return out


def run(args):
    arms = [parse_arm(a) for a in args.arm]
    rijk = args.exe == "molscf_rijk"
    tmp = Path(args.out).with_suffix(".log")
    rows = []
    for rnd in range(1, args.rounds + 1):
        for ci, case in enumerate(args.case):
            order = arms if (rnd + ci) % 2 else arms[::-1]
            for label, d, env in order:
                cmd = [str(d / f"{args.exe}.exe")] + case.split()
                e = dict(os.environ)
                e.update(env)
                r = rb.run_process(cmd, env=e, out_path=tmp, timeout=args.timeout)
                lines = [l.strip() for l in open(tmp) if l.count(",") > 10]
                cols = RIJK_COLS if rijk else bench_cols(d)
                v = process_value(lines, cols, rijk)
                status = "ok" if v and r["rc"] == 0 else f"rc={r['rc']}"
                row = {"round": rnd, "case": case, "arm": label, "status": status,
                       "other_load_mean_pct": f"{r['other_mean']:.1f}", "other_load_max_pct": f"{r['other_max']:.1f}",
                       "load_before_pct": f"{_no_wait_load.last:.1f}", "proc_wall": f"{r['wall']:.2f}"}
                if v:
                    row.update({k: v[k] for k in v if k in args.keep.split(",") or rijk})
                rows.append(row)
                print(f"[{rnd}] {label:6s} {status} {case[:60]:60s} load {r['other_mean']:5.1f} % " +
                      " ".join(f"{k}={row.get(k, '-')}" for k in args.metrics.split(",")), flush=True)
                write(args.out, rows)
    summarize(args.out, args.metrics)


def write(path, rows):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, keys)
        w.writeheader()
        w.writerows(rows)


def interval(xs):
    n = len(xs)
    m = statistics.fmean(xs)
    if n < 2:
        return m, m, n
    h = rb.T975[n - 2] * statistics.stdev(xs) / math.sqrt(n)
    return m - h, m + h, n


def summarize(path, metrics):
    rows = [r for r in csv.DictReader(open(path)) if r["status"] == "ok"]
    arms = list(dict.fromkeys(r["arm"] for r in rows))
    for case in dict.fromkeys(r["case"] for r in rows):
        print(f"\n{case}")
        for m in metrics.split(","):
            vals = {a: {int(r["round"]): float(r[m]) for r in rows if r["case"] == case and r["arm"] == a and r.get(m)} for a in arms}
            for a in arms:
                xs = list(vals[a].values())
                if xs:
                    lo, hi, n = interval(xs)
                    load = statistics.median(float(r["other_load_mean_pct"]) for r in rows if r["case"] == case and r["arm"] == a)
                    print(f"  {m:12s} {a:8s} median {statistics.median(xs):10.4f}  95% [{lo:10.4f}, {hi:10.4f}]  n={n}  other load {load:.1f} %")
            if len(arms) == 2:
                a, b = arms
                common = sorted(set(vals[a]) & set(vals[b]))
                lr = [math.log(vals[b][k] / vals[a][k]) for k in common if vals[a][k] > 0 and vals[b][k] > 0]
                if len(lr) >= 2:
                    lo, hi, n = interval(lr)
                    print(f"  {m:12s} {b}/{a} ratio median {math.exp(statistics.median(lr)):.3f}  95% [{math.exp(lo):.3f}, {math.exp(hi):.3f}]  n={n}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--arm", action="append", default=[])
    p.add_argument("--exe", default="molscf_rijk")
    p.add_argument("--case", action="append", default=[])
    p.add_argument("--rounds", type=int, default=5)
    p.add_argument("--out")
    p.add_argument("--timeout", type=float, default=1800)
    p.add_argument("--metrics", default="k_wall,k_cpu")
    p.add_argument("--keep", default="energy,iterations,wall_run,i_ri_k,t_ri_j,t_ri_btensor,t_ri_btensor_direct,i_jk_build,peak_ws_mb,t_ri_fit_coulomb,t_exact_k")
    p.add_argument("--summary")
    a = p.parse_args()
    if a.summary:
        summarize(a.summary, a.metrics)
    else:
        run(a)


if __name__ == "__main__":
    main()
