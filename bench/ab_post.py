"""Interleaved same-sitting A/B of two dusk_post binaries (bench/bench_post.cpp) on the correlated methods.

usage: python bench/ab_post.py <dusk_post A> <dusk_post B> <out dir> <threads,...> <rounds> [case,...]

Per thread count and round every case runs once with A and once with B, back to back (A first in odd rounds, B first
in even ones), so a busy machine slows both arms alike. Each run is one process (OMP_NUM_THREADS = MKL_NUM_THREADS =
the thread count); its output line goes to <out dir>/raw.jsonl. The summary (<out dir>/summary.md) gives per case the
median wall time of each arm and the speed-up A/B as the geometric mean of the paired ratios with a 95 % t interval,
and the largest difference of the printed energies and density checksums between the arms.
"""
import json
import math
import os
import statistics
import subprocess
import sys
import time

CASES = {  # name: dusk_post arguments
    "mp2r_benzene": "bench/geom/benzene.xyz def2-svp rhf 1 mp2 0 new r",
    "mp3d_wdimer": "bench/geom/water_dimer.xyz def2-svp rhf 1 mpn 0 new 3d",
    "mp4_wdimer": "bench/geom/water_dimer.xyz def2-svp rhf 1 mpn 0 new 4",
    "ccsdt_d_ch3cho": "bench/geom/acetaldehyde.xyz def2-svp rhf 1 cc 0 new td",
    "ccsdt_benzene": "bench/geom/benzene.xyz def2-svp rhf 1 cc 0 new t",
    "uccsdt_d_ch3": "bench/geom/ch3.xyz def2-tzvp uhf 2 cc 0 new td",
    "uccsdt_d_allyl": "bench/geom/allyl.xyz def2-svp uhf 2 cc 0 new td",
    # under a memory limit: (pq|jb) blocks on disk; (ac|bd) and (ia|bc) on disk; <ab||cd> and ovvv blocks streamed
    "mp2r_benzene_m100": "BENCH_MEMORY_MB=100 bench/geom/benzene.xyz def2-svp rhf 1 mp2 0 new r",
    "ccsdt_d_ch3cho_m10": "BENCH_MEMORY_MB=10 bench/geom/acetaldehyde.xyz def2-svp rhf 1 cc 0 new td",
    "uccsdt_d_ch3_m20": "BENCH_MEMORY_MB=20 bench/geom/ch3.xyz def2-tzvp uhf 2 cc 0 new td",
    # the CCSD(T) density with the (T) part (threaded (T) gradient), unlimited and with memory_mb below what cc() holds
    "ccsdtT_ch3cho": "bench/geom/acetaldehyde.xyz def2-svp rhf 1 cc 0 new T",
    "ccsdtT_wdimer_m1": "BENCH_MEMORY_MB=1 bench/geom/water_dimer.xyz def2-svp rhf 1 cc 0 new T",
}
# two-sided 97.5 % quantiles of Student's t for 1 .. 12 degrees of freedom
T975 = [12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179]


def run(exe, args, threads):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), MKL_NUM_THREADS=str(threads))
    while args.split()[0].startswith("BENCH_"):  # leading NAME=value tokens of a case go into the environment
        k, args = args.split(None, 1)
        env[k.split("=")[0]] = k.split("=", 1)[1]
    t0 = time.time()
    p = subprocess.run([exe] + args.split(), capture_output=True, text=True, env=env, timeout=3600)
    rec = {"rc": p.returncode, "elapsed": time.time() - t0, "stderr": p.stderr.strip()[-500:]}
    for tok in p.stdout.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            try:
                rec[k] = float(v)
            except ValueError:
                rec[k] = v
    return rec


def main():
    exe_a, exe_b, out, threads, rounds = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
    cases = sys.argv[6].split(",") if len(sys.argv) > 6 else list(CASES)
    os.makedirs(out, exist_ok=True)
    raw = os.path.join(out, "raw.jsonl")
    for nt in [int(x) for x in threads.split(",")]:
        for r in range(1, rounds + 1):
            for c in cases:
                for arm in (("A", "B") if r % 2 else ("B", "A")):
                    rec = run(exe_a if arm == "A" else exe_b, CASES[c], nt)
                    rec.update(case=c, arm=arm, threads=nt, round=r)
                    with open(raw, "a") as f:
                        f.write(json.dumps(rec) + "\n")
                    print(f"{nt:2d} {r} {c:16s} {arm} wall={rec.get('wall')} peak={rec.get('peak_mb')} rc={rec['rc']}", flush=True)
    summarize(raw, os.path.join(out, "summary.md"))


def summarize(raw, path):
    recs = [json.loads(l) for l in open(raw)]
    keys = sorted({(r["case"], r["threads"]) for r in recs}, key=lambda k: (k[1], k[0]))
    checks = ["e_ss", "e_os", "e2", "e3", "e4sdq", "e4t", "e_ccsd", "e_t", "dsum"]
    lines = ["| case | threads | n | A median s | B median s | speed-up A/B (95 % CI) | peak MB A / B | max diff of energies, dsum |",
             "|---|---|---|---|---|---|---|---|"]
    for case, nt in keys:
        rs = [r for r in recs if r["case"] == case and r["threads"] == nt and r["rc"] == 0]
        pairs = {}
        for r in rs:
            pairs.setdefault(r["round"], {})[r["arm"]] = r
        full = [p for p in pairs.values() if "A" in p and "B" in p]
        if not full:
            continue
        a = [p["A"]["wall"] for p in full]
        b = [p["B"]["wall"] for p in full]
        lr = [math.log(x / y) for x, y in zip(a, b)]
        n = len(lr)
        m = statistics.mean(lr)
        h = T975[n - 2] * statistics.stdev(lr) / math.sqrt(n) if n > 1 else float("nan")
        diff = max((abs(p["A"][k] - p["B"][k]) for p in full for k in checks if k in p["A"] and k in p["B"]), default=0.0)
        pa = statistics.median(p["A"].get("peak_mb", float("nan")) for p in full)
        pb = statistics.median(p["B"].get("peak_mb", float("nan")) for p in full)
        lines.append(f"| {case} | {nt} | {n} | {statistics.median(a):.2f} | {statistics.median(b):.2f} | "
                     f"{math.exp(m):.2f} ({math.exp(m - h):.2f}-{math.exp(m + h):.2f}) | {pa:.0f} / {pb:.0f} | {diff:.1e} |")
    open(path, "w", newline="\n").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    if sys.argv[1] == "--summary":
        summarize(sys.argv[2], sys.argv[3])
    else:
        main()
