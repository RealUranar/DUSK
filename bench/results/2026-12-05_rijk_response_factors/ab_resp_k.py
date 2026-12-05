"""Interleaved dusk_rijk resp vs respd (same binary), one process per run, median of repeats 2..R per process.

python -I ab_resp_k.py <dusk_rijk.exe> 6 resp_k.csv 8   (stdout: resp_k_summary.txt)
"""
import csv, math, statistics, subprocess, sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(BENCH))
import ab_xc  # noqa: E402

exe, rounds, out = sys.argv[1], int(sys.argv[2]), Path(sys.argv[3])
thr = sys.argv[4] if len(sys.argv) > 4 else "8"
geom = str(BENCH / "geom" / "sucrose.xyz")
modes = ["respd", "resp"]
rows = []
for rnd in range(1, rounds + 1):
    order = modes if rnd % 2 else modes[::-1]
    for m in order:
        b0 = ab_xc.system_busy()
        import time
        t0 = time.perf_counter()
        p = subprocess.run([exe, geom, "def2-svp", "def2-universal-jkfit", thr, m, "4"], capture_output=True, text=True)
        wall = time.perf_counter() - t0
        lines = [l.split(",") for l in p.stdout.splitlines() if l.count(",") > 10]
        kw = statistics.median(float(l[11]) for l in lines[1:])
        kc = statistics.median(float(l[12]) for l in lines[1:])
        other = max(0.0, (ab_xc.system_busy() - b0) / (wall * ab_xc.NCPU) * 100 - 100 * 0)  # whole machine busy %
        rows.append(dict(round=rnd, mode=m, k_wall=kw, k_cpu=kc, first_wall=float(lines[0][11]), peak_mb=float(lines[-1][17]),
                         busy_pct=other, kd=lines[-1][15]))
        print(rows[-1], flush=True)
with out.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
for q in ["k_wall", "k_cpu", "first_wall", "peak_mb"]:
    cells = []
    for m in modes:
        xs = [r[q] for r in rows if r["mode"] == m]
        lo, hi = ab_xc.interval(xs)
        cells.append(f"{m} {statistics.median(xs):.4g} [{lo:.4g}, {hi:.4g}]")
    lr = []
    for rnd in range(1, rounds + 1):
        v = {r["mode"]: r[q] for r in rows if r["round"] == rnd}
        lr.append(math.log(v["resp"] / v["respd"]))
    m_, s = statistics.fmean(lr), statistics.stdev(lr)
    h = ab_xc.t95(len(lr) - 1) * s / math.sqrt(len(lr))
    print(f"{q}: " + "; ".join(cells) + f"; ratio resp/respd {math.exp(m_):.3f} [{math.exp(m_ - h):.3f}, {math.exp(m_ + h):.3f}] n={len(lr)}")
print("busy % of machine (incl. own):", [round(r["busy_pct"]) for r in rows])
