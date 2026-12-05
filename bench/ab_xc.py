"""Interleaved A/B(/C...) timing of dusk_bench builds on a shared machine (python -I bench/ab_xc.py ...).

Each round runs every case with every variant in a fresh process, variants in rotated order (ABC, BCA, CAB, ...),
one run per process. Per run it records the bench CSV line plus the machine load not caused by the child: busy time
of all CPUs (GetSystemTimes) minus the child's CPU time (GetProcessTimes), in % of the logical CPUs.
Summary per case and quantity: median, 95 % t-interval of the mean, n, and per-round paired ratios against the
first variant (geometric mean with a 95 % t-interval of the log ratio).

  python -I bench/ab_xc.py --variant old=path\\to\\a.exe --variant new=path\\to\\b.exe:2000 \\
      --case alanine:pbe --case sucrose:b3lyp --rounds 5 --out results.csv
  python -I bench/ab_xc.py --summary results.csv

A variant is name=exe[:memory_mb]; a case is molecule:method[:threads] (bench/geom/<molecule>.xyz, def2-SVP, RI with
def2-universal-jkfit, grid 3, default convergence); molecule:method:threads:basis takes another basis.
--quant wall_total,guess,... picks the summary columns and paired ratios (a bare section name means t_<name>).
"""
import argparse
import csv
import ctypes
import math
import statistics
import subprocess
import sys
import time
from ctypes import wintypes
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GEOM = ROOT / "bench" / "geom"
QUANT = ["wall_run", "i_xc", "i_xc_response", "t_grid_build", "c_ao_values", "c_density", "c_libxc", "c_vxc_assembly",
         "cpu_child_s", "other_load_pct"]
T95 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201,
       12: 2.179, 14: 2.145, 19: 2.093, 29: 2.045}


def t95(dof):
    return T95.get(dof) or T95[max(k for k in T95 if k <= dof)] if dof >= 1 else float("nan")


class FT(ctypes.Structure):
    _fields_ = [("lo", wintypes.DWORD), ("hi", wintypes.DWORD)]

    def val(self):
        return ((self.hi << 32) | self.lo) * 1e-7


k32 = ctypes.WinDLL("kernel32", use_last_error=True)
NCPU = int(subprocess.check_output(["cmd", "/c", "echo %NUMBER_OF_PROCESSORS%"]).strip())


def system_busy():
    idle, kern, user = FT(), FT(), FT()
    k32.GetSystemTimes(ctypes.byref(idle), ctypes.byref(kern), ctypes.byref(user))
    return kern.val() + user.val() - idle.val()


def proc_cpu(handle):
    c, e, k, u = FT(), FT(), FT(), FT()
    k32.GetProcessTimes(wintypes.HANDLE(handle), ctypes.byref(c), ctypes.byref(e), ctypes.byref(k), ctypes.byref(u))
    return k.val() + u.val()


def run(exe, case, mem):
    mol, method, threads, basis = case
    cmd = [exe, str(GEOM / f"{mol}.xyz"), basis, method, "ri", "def2-universal-jkfit", str(threads), "3", "1",
           "default", str(mem)]
    b0, t0 = system_busy(), time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    h = int(p._handle)
    cpu = 0.0
    while p.poll() is None:  # child CPU time read while the handle is alive
        cpu = proc_cpu(h)
        time.sleep(0.05)
    cpu = max(cpu, proc_cpu(h))
    out, err = p.communicate()
    wall, busy = time.perf_counter() - t0, system_busy() - b0
    other = max(0.0, busy - cpu) / (wall * NCPU) * 100
    line = [l for l in out.splitlines() if l.strip()][-1:] if p.returncode == 0 else []
    return line[0] if line else None, cpu, other, err.strip()


def header(exe):
    return subprocess.check_output([exe, "--header"], text=True).strip().split(",")


def measure(a):
    variants = []
    for v in a.variant:
        name, spec = v.split("=", 1)
        exe, _, mem = spec.rpartition(":") if spec.count(":") > 1 else (spec, "", "8000")
        variants.append((name, exe, mem or "8000"))
    cases = []
    for c in a.case:
        parts = c.split(":")
        cases.append((parts[0], parts[1], int(parts[2]) if len(parts) > 2 else 8, parts[3] if len(parts) > 3 else "def2-svp"))
    cols = header(variants[0][1])
    out = Path(a.out)
    new = not out.exists()
    with out.open("a", newline="") as fh:
        w = csv.writer(fh)
        if new:
            w.writerow(["round", "variant", "memory_mb"] + cols + ["cpu_child_s", "other_load_pct"])
        for rnd in range(1, a.rounds + 1):
            for case in cases:
                k = (rnd - 1) % len(variants)
                for name, exe, mem in variants[k:] + variants[:k]:
                    line, cpu, other, err = run(exe, case, mem)
                    if line is None:
                        print(f"[{rnd}] {case} {name}: FAILED {err}", flush=True)
                        continue
                    w.writerow([rnd, name, mem] + line.split(",") + [f"{cpu:.3f}", f"{other:.1f}"])
                    fh.flush()
                    d = dict(zip(cols, line.split(",")))
                    print(f"[{rnd}] {case[0]:8s} {case[3]:9s} {case[1]:6s} t{case[2]:<3d} {name:10s} run {float(d['wall_run']):8.2f} s"
                          f"  total {float(d['wall_total']):7.3f}  xc {float(d['i_xc']):7.2f}  it {d['iterations']:>3s}  other load {other:5.1f} %", flush=True)
    summary(out, a.quant)


def interval(xs):
    n = len(xs)
    if n < 2:
        return float("nan"), float("nan")
    m, s = statistics.fmean(xs), statistics.stdev(xs)
    h = t95(n - 1) * s / math.sqrt(n)
    return m - h, m + h


def summary(path, quant=None):
    q4 = quant or QUANT[:4]
    rows = list(csv.DictReader(open(path)))
    keys = []
    for r in rows:
        k = (r["xyz"].split("\\")[-1].split("/")[-1].removesuffix(".xyz"), r["method"], r["threads"], r["basis"])
        if k not in keys:
            keys.append(k)
    names = []
    for r in rows:
        if r["variant"] not in names:
            names.append(r["variant"])
    for k in keys:
        sel = [r for r in rows if (r["xyz"].split("\\")[-1].split("/")[-1].removesuffix(".xyz"), r["method"], r["threads"], r["basis"]) == k]
        print(f"\n## {k[0]} {k[3]} {k[1]} {k[2]} threads")
        print("| variant | n | iterations | " + " | ".join(f"{q} median [95% t-int of mean]" for q in q4) +
              " | other load % median (max) | energy |")
        print("|---|---|---|" + "---|" * len(q4) + "---|---|")
        by = {n: [r for r in sel if r["variant"] == n] for n in names}
        for n in names:
            rs = by[n]
            if not rs:
                continue
            cells = []
            for q in q4:
                xs = [float(r[q]) for r in rs]
                lo, hi = interval(xs)
                cells.append(f"{statistics.median(xs):.3f} [{lo:.3f}, {hi:.3f}]")
            ol = [float(r["other_load_pct"]) for r in rs]
            its = sorted({r["iterations"] for r in rs})
            print(f"| {n} | {len(rs)} | {'/'.join(its)} | " + " | ".join(cells) +
                  f" | {statistics.median(ol):.1f} ({max(ol):.1f}) | {rs[0]['energy']} |")
        base = names[0]
        for n in names[1:]:
            for q in q4:
                lr = []
                for rnd in sorted({r["round"] for r in sel}):
                    a = [float(r[q]) for r in by[base] if r["round"] == rnd]
                    b = [float(r[q]) for r in by[n] if r["round"] == rnd]
                    if a and b and a[0] > 0 and b[0] > 0:
                        lr.append(math.log(a[0] / b[0]))
                if len(lr) >= 2:
                    lo, hi = interval(lr)
                    print(f"  speed-up {n} vs {base} ({q}): {math.exp(statistics.fmean(lr)):.2f}x "
                          f"[{math.exp(lo):.2f}, {math.exp(hi):.2f}] (paired rounds, n = {len(lr)})")
        cpu = {n: statistics.median([sum(float(r[f"c_{s}"]) for s in ("ao_values", "density", "libxc", "vxc_assembly"))
                                     for r in by[n]]) for n in names if by[n]}
        print("  XC thread-seconds (median): " + ", ".join(f"{n} {v:.2f}" for n, v in cpu.items()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", action="append", default=[])
    ap.add_argument("--case", action="append", default=[])
    ap.add_argument("--rounds", type=int, default=5)
    ap.add_argument("--out", default="ab.csv")
    ap.add_argument("--summary")
    ap.add_argument("--quant", help="comma-separated summary columns")
    a = ap.parse_args()
    if a.quant:
        a.quant = [q if q.startswith(("wall", "t_", "i_", "c_", "cpu", "other")) else "t_" + q for q in a.quant.split(",")]
    if a.summary:
        summary(Path(a.summary), a.quant)
    else:
        measure(a)
