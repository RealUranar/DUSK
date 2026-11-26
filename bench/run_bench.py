"""Benchmark driver for molscf (and occ). Python 3.12, standard library only; run with `python -I bench\\run_bench.py`.

  python -I bench\\run_bench.py --suite baseline --tag baseline            # molscf profile table, threads 8 and 24
  python -I bench\\run_bench.py --suite scaling  --tag scaling             # one medium case, threads 1..32
  python -I bench\\run_bench.py --suite occ      --tag occ                 # molscf vs occ, interleaved
  python -I bench\\run_bench.py --summary bench\\results\\<file>.csv         # tables from an existing CSV
  options: --repeats N (default 5), --only SUBSTRING (case label filter), --list, --dry

Method (see docs\\performance-baseline.md): every case runs in a fresh process, one run per process. Runs are interleaved
(round 1 of every case, then round 2 of every case, ...), never case-by-case, so slow drifts of the machine hit all cases
alike. Per run the driver samples the whole-machine CPU load (GetSystemTimes) and subtracts the CPU time of the child
(GetProcessTimes): "other load" is what the rest of the machine was doing. Peak memory is the child's peak working set
(molscf_bench reads PeakWorkingSetSize of its own process; for occ the driver reads it from the process handle).
Repeats: --repeats for cases whose first run takes < 30 s, at most 3 below 150 s, at most 2 above (n is in every table).
Statistics: median, and a 95 % t-interval of the mean (t quantiles for n-1 degrees of freedom, table below); the occ ratio
is formed per round (A and B of the same round) and its interval is a t-interval on the log ratios.
"""
import argparse
import csv
import ctypes
import datetime
import math
import os
import random
import re
import shutil
import statistics
import subprocess
import sys
import threading
import time
from ctypes import wintypes
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BENCH = ROOT / "build" / "win-clang-release" / "molscf_bench.exe"
GEOM = ROOT / "bench" / "geom"
GENGEOM = ROOT / "build" / "bench_scratch" / "geom"   # generated polyglycines of the size series
RESULTS = ROOT / "bench" / "results"
SCRATCH = ROOT / "build" / "bench_scratch"
OCC_EXE = Path(r"C:\Users\Lukas\source\repos\NoSpherA2_TEST\build\release-windows\bin\NoSpherA2.exe")
OCC_DATA = r"C:\Users\Lukas\source\repos\NoSpherA2_TEST\occ\share"
AUX = "def2-universal-jkfit"
MEM_MB = 100000          # Options::memory_mb for every run: RI tensor / stored integrals must not be limited by the budget
SKIP_AFTER_S = 600       # a case whose first run takes longer is dropped
TIMEOUT_S = 900
T975 = [12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228, 2.201, 2.179, 2.160, 2.145, 2.131, 2.120,
        2.110, 2.101, 2.093, 2.086, 2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042]


# ------------------------------------------------------------------ Windows: load and memory
class FT(ctypes.Structure):
    _fields_ = [("lo", wintypes.DWORD), ("hi", wintypes.DWORD)]

    def val(self):
        return (self.hi << 32) | self.lo


class PMC(ctypes.Structure):
    _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD), ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t), ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t), ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t), ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t)]


k32 = ctypes.WinDLL("kernel32", use_last_error=True)
k32.GetProcessTimes.argtypes = [wintypes.HANDLE] + [ctypes.POINTER(FT)] * 4
k32.K32GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]


def system_times():
    i, k, u = FT(), FT(), FT()
    k32.GetSystemTimes(ctypes.byref(i), ctypes.byref(k), ctypes.byref(u))
    return i.val(), k.val() + u.val()  # idle, total (kernel includes idle)


def proc_cpu(handle):
    c, e, k, u = FT(), FT(), FT(), FT()
    if not k32.GetProcessTimes(handle, ctypes.byref(c), ctypes.byref(e), ctypes.byref(k), ctypes.byref(u)):
        return None
    return k.val() + u.val()


def peak_ws_mb(handle):
    m = PMC()
    m.cb = ctypes.sizeof(m)
    return m.PeakWorkingSetSize / 1048576.0 if k32.K32GetProcessMemoryInfo(handle, ctypes.byref(m), m.cb) else float("nan")


def machine_load(seconds=1.0):
    i0, t0 = system_times()
    time.sleep(seconds)
    i1, t1 = system_times()
    return 100.0 * (1 - (i1 - i0) / max(1, t1 - t0))


class Sampler(threading.Thread):
    """Samples every second the machine load not caused by the child: busy(all) - busy(child), in % of the machine."""

    def __init__(self, handle):
        super().__init__(daemon=True)
        self.h, self.stop_ev, self.samples, self.totals = handle, threading.Event(), [], []

    def run(self):
        i0, t0 = system_times()
        p0 = proc_cpu(self.h)
        last = False
        while not last:
            last = self.stop_ev.wait(1.0)  # a final sample after the stop signal covers short runs
            i1, t1 = system_times()
            p1 = proc_cpu(self.h)
            if p0 is not None and p1 is not None and t1 > t0:
                other = ((t1 - t0) - (i1 - i0)) - (p1 - p0)
                self.samples.append(100.0 * max(0.0, other) / (t1 - t0))
                self.totals.append(100.0 * (1 - (i1 - i0) / (t1 - t0)))
            i0, t0, p0 = i1, t1, p1


def run_process(cmd, cwd=None, env=None, out_path=None, timeout=TIMEOUT_S, stop_when=None):
    """Runs cmd; returns dict(wall, rc, timed_out, load_before, other_mean, other_max, peak_ws_mb, own_exit)."""
    quiet = 0
    for _ in range(12):  # wait (at most ~1 min) for a quiet machine; the observed value is recorded either way
        before = machine_load(1.0)
        if before < 12.0:
            break
        time.sleep(4)
    with open(out_path, "w") as so:
        t0 = time.perf_counter()
        p = subprocess.Popen(cmd, cwd=cwd, env=env, stdin=subprocess.DEVNULL, stdout=so, stderr=subprocess.STDOUT,
                             creationflags=0x00000020)  # NORMAL_PRIORITY_CLASS, explicit
        h = int(p._handle)
        samp = Sampler(h)
        samp.start()
        timed_out = own_exit = False
        while True:
            try:
                p.wait(timeout=0.5)
                own_exit = True
                break
            except subprocess.TimeoutExpired:
                pass
            if stop_when and stop_when():
                time.sleep(1.0)
                break
            if time.perf_counter() - t0 > timeout:
                timed_out = True
                break
        wall = time.perf_counter() - t0
        samp.stop_ev.set()
        samp.join(timeout=3)
        if p.poll() is None:  # only the process this driver started (and its children)
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True)
            try:
                p.wait(timeout=10)
            except subprocess.TimeoutExpired:
                pass
        ws = peak_ws_mb(h)
    s = samp.samples
    return dict(wall=wall, rc=p.returncode, timed_out=timed_out, own_exit=own_exit, load_before=before,
                other_mean=statistics.fmean(s) if s else float("nan"), other_max=max(s) if s else float("nan"), ws=ws,
                total_mean=statistics.fmean(samp.totals) if samp.totals else float("nan"))


def xyz_of(mol):
    return GEOM / f"{mol}.xyz" if (GEOM / f"{mol}.xyz").exists() else GENGEOM / f"{mol}.xyz"


def clean_env(extra, scrub=()):
    """Child environment: no BENCH_* leftovers from the calling shell (BENCH_OPTS etc. would change the run), explicit thread
    variables. KMP_AFFINITY / OMP_PROC_BIND / OMP_PLACES are inherited unchanged (default) and recorded by the overnight table."""
    e = {k: v for k, v in os.environ.items() if not k.startswith("BENCH_") and k not in scrub}
    e.update(extra)
    return e


# ------------------------------------------------------------------ cases
def case(label, mol, basis, method, jk, threads, grid=3, conv="default"):
    return dict(label=label, mol=mol, basis=basis, method=method, jk=jk, aux=AUX if jk == "ri" else "-", threads=threads,
                grid=grid, conv=conv)


MOLS = {"ala": "alanine", "med": "sucrose", "large": "gly15"}
METHODS = [("hf-direct", "hf", "direct"), ("hf-stored", "hf", "stored"), ("hf-ri", "hf", "ri"), ("pbe-ri", "pbe", "ri"),
           ("b3lyp-ri", "b3lyp", "ri"), ("r2scan-ri", "r2scan", "ri")]
# (molecule, basis) rows of the baseline; exact-integral variants only where they can fit / finish (see the doc)
BASE_ROWS = [("ala", "def2-svp"), ("med", "def2-svp"), ("med", "def2-tzvp"), ("large", "def2-svp")]
NO_EXACT = {("med", "def2-tzvp"), ("large", "def2-svp")}
# probes (see the doc): large/def2-svp HF-RI takes 584 s at 24 threads, so at 8 threads it is dropped by the 600 s rule; its DFT
# runs would be far beyond 10 minutes (sucrose PBE-RI is 5x its HF-RI): only B3LYP-RI is tried once, with a 660 s limit
LARGE_KEEP = {"hf-ri": 900, "b3lyp-ri": 660}
SKIP_CASES = {"med/def2-tzvp/r2scan-ri/t8"}  # cut for run time; the t24 run is measured


def suite_baseline(threads=(8, 24)):
    out = []
    for t in threads:
        for m, b in BASE_ROWS:
            for name, meth, jk in METHODS:
                if jk != "ri" and (m, b) in NO_EXACT:
                    continue
                if m == "large" and (t != 24 or name not in LARGE_KEEP):
                    continue
                c = case(f"{m}/{b}/{name}/t{t}", MOLS[m], b, meth, jk, t)
                if m == "large":
                    c["timeout"] = LARGE_KEEP[name]
                if c["label"] not in SKIP_CASES:
                    out.append(c)
    return out


def suite_indicative():
    """Short profile for a loaded machine: alanine and the medium molecule, def2-svp, 8 threads."""
    return [case(f"{m}/def2-svp/{name}/t8", MOLS[m], "def2-svp", meth, jk, 8) for m in ("ala", "med")
            for name, meth, jk in METHODS if name in ("hf-direct", "hf-ri", "pbe-ri", "b3lyp-ri")]


def suite_scaling():
    return [case(f"med/def2-svp/b3lyp-ri/t{t}", "sucrose", "def2-svp", "b3lyp", "ri", t) for t in (1, 2, 4, 8, 16, 24, 32)]


OCC_CASES = [(m, meth) for m in ("ala", "med") for meth in ("hf", "pbe", "b3lyp")]


# ------------------------------------------------------------------ running
def parse_bench(path, header):
    lines = [l for l in Path(path).read_text().splitlines() if l.strip()]
    if not lines or len(lines[-1].split(",")) != len(header):
        return None
    return dict(zip(header, lines[-1].split(",")))


def bench_header():
    return subprocess.run([str(BENCH), "--header"], capture_output=True, text=True).stdout.strip().split(",")


def run_molscf(c, rnd, tag_dir, header, conv=None):
    out = tag_dir / f"{c['label'].replace('/', '_')}_{rnd}.csv"
    cmd = [str(BENCH), str(xyz_of(c["mol"])), c["basis"], c["method"], c["jk"], c["aux"], str(c["threads"]),
           str(c["grid"]), "1", conv or c["conv"], str(MEM_MB)]
    r = run_process(cmd, env=clean_env({"OMP_NUM_THREADS": str(c["threads"]), "MKL_NUM_THREADS": str(c["threads"])}),
                    out_path=str(out), timeout=c.get("timeout", TIMEOUT_S))
    row = parse_bench(out, header)
    status = "ok" if row and r["rc"] == 0 else ("timeout" if r["timed_out"] else "error")
    return r, row, status, out


def write_rows(path, rows):
    cols = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


def meta(c, rnd, r, status, tool="molscf"):
    return {"label": c["label"], "tool": tool, "round": rnd, "status": status, "proc_wall_s": f"{r['wall']:.3f}",
            "load_before_pct": f"{r['load_before']:.1f}", "other_load_mean_pct": f"{r['other_mean']:.1f}",
            "other_load_max_pct": f"{r['other_max']:.1f}", "total_load_mean_pct": f"{r['total_mean']:.1f}", "driver_peak_ws_mb": f"{r['ws']:.0f}"}


def run_suite(cases, repeats, tag, dry):
    day = datetime.date.today().isoformat()
    path = RESULTS / f"{day}_{tag}.csv"
    d = SCRATCH / tag
    d.mkdir(parents=True, exist_ok=True)
    header = bench_header()
    rows, dropped, reps = [], {}, {}
    for rnd in range(1, repeats + 1):
        for c in cases:
            if c["label"] in dropped or rnd > reps.get(c["label"], repeats):
                continue
            if dry:
                print("would run", c["label"], "round", rnd)
                continue
            r, row, status, out = run_molscf(c, rnd, d, header)
            rec = {**meta(c, rnd, r, status), **(row or {})}
            rows.append(rec)
            print(f"[{rnd}/{repeats}] {c['label']:36s} {status:7s} wall {r['wall']:8.1f} s  other load {r['other_mean']:5.1f} %", flush=True)
            if status != "ok" or (rnd == 1 and r["wall"] > SKIP_AFTER_S):
                dropped[c["label"]] = status if status != "ok" else f"first run {r['wall']:.0f} s > {SKIP_AFTER_S} s"
                print("   dropped:", dropped[c["label"]], flush=True)
            if rnd == 1 and status == "ok":  # adaptive n: slow cases get fewer repeats (the table reports n)
                reps[c["label"]] = repeats if r["wall"] < 30 else min(repeats, 3) if r["wall"] < 150 else min(repeats, 2)
            write_rows(path, rows)
    for k, v in dropped.items():
        print("DROPPED", k, v)
    if rows:
        print("wrote", path)
        summarize(path)


# ------------------------------------------------------------------ occ
def occ_toml(c, xyz):
    meth = "rhf" if c["method"] == "hf" else c["method"]
    return "\n".join([f"threads = {c['threads']}", "[scf]", f'input = "{xyz}"', f'method = "{meth}"', f'basis = "{c["basis"]}"',
                      "spherical = true", "charge = 0", "multiplicity = 1", "unrestricted = false",
                      "integral_precision = 1e-14", f'df-basis = "{AUX}"']) + "\n"


RE_ITER = re.compile(r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$")


def parse_occ(log):
    r = {"occ_iterations": None, "occ_scf_s": None, "occ_energy": None, "occ_e_elec": None, "occ_iter_sum_s": None, "occ_grid_pts": None}
    if not log.exists():
        return r
    lines = log.read_text(errors="replace").splitlines()
    its = [RE_ITER.match(l) for l in lines]
    its = [m for m in its if m]
    if its:
        r["occ_iterations"] = int(its[-1].group(1))
        r["occ_iter_sum_s"] = sum(float(m.group(5)) for m in its)
    for l in lines:
        m = re.search(r"SCF energy converged after ([\d.eE+-]+) seconds", l)
        if m:
            r["occ_scf_s"] = float(m.group(1))
        m = re.match(r"^total\s+(-?\d+\.\d+)", l)
        if m:
            r["occ_energy"] = float(m.group(1))
        m = re.match(r"^electronic\s+(-?\d+\.\d+)", l)
        if m:
            r["occ_e_elec"] = float(m.group(1))
        m = re.search(r"\((\d+) points", l)
        if "atom grids (" in l and m:
            r["occ_grid_pts"] = int(m.group(1))
    return r


def run_occ(c, rnd, d):
    cd = d / f"occ_{c['label'].replace('/', '_')}_{rnd}"
    shutil.rmtree(cd, ignore_errors=True)
    cd.mkdir(parents=True)
    xyz = c["mol"] + ".xyz"
    shutil.copy(xyz_of(c["mol"]), cd / xyz)
    (cd / "case.toml").write_text(occ_toml(c, xyz))
    log = cd / "NoSpherA2_OCC.log"
    env = clean_env({"OCC_DATA_PATH": OCC_DATA}, scrub=("OMP_NUM_THREADS", "MKL_NUM_THREADS"))
    # a plain -occ run exits by itself; if the log shows "Driver: energy" and the process lingers (exit() hang), it is killed
    done = lambda: log.exists() and "Driver: energy" in log.read_text(errors="replace")
    r = run_process([str(OCC_EXE), "-occ", "case.toml"], cwd=str(cd), env=env, out_path=str(cd / "stdout.txt"), stop_when=done,
                    timeout=c.get("timeout", TIMEOUT_S))
    rec = parse_occ(log)
    status = "ok" if rec["occ_scf_s"] is not None else ("timeout" if r["timed_out"] else "error")
    return r, rec, status


def suite_occ(repeats, tag, dry, only=""):
    day = datetime.date.today().isoformat()
    d = SCRATCH / tag
    d.mkdir(parents=True, exist_ok=True)
    header = bench_header()
    cases = []
    for m, meth in OCC_CASES:
        cases.append(case(f"{m}/def2-svp/{meth}", MOLS[m], "def2-svp", meth, "ri", 8))
    thr24 = [case(f"{m}/def2-svp/{meth}", MOLS[m], "def2-svp", meth, "ri", 24) for m, meth in OCC_CASES]
    groups = [(c, c["threads"]) for c in cases + thr24 if only in f"{c['label']}/t{c['threads']}"]
    if dry:
        for c, t in groups:
            print("would run occ + molscf(occ-conv) + molscf(default conv)", c["label"], "threads", t)
        return
    rows_m, rows_o = [], []
    eelec = {}
    # warm-up round (not in the statistics): occ gives E_elec for the occ-like convergence threshold of molscf
    for c, t in groups:
        cc = dict(c, threads=t, label=c["label"] + f"/t{t}")
        r, rec, status = run_occ(cc, 0, d)
        eelec[cc["label"]] = rec["occ_e_elec"]
        print(f"[warm-up] occ {cc['label']} {status} E_elec {rec['occ_e_elec']}", flush=True)
    for rnd in range(1, repeats + 1):
        for c, t in groups:
            cc = dict(c, threads=t, label=c["label"] + f"/t{t}")
            # A = occ, B = molscf with occ-like convergence, C = molscf default convergence (threads 8 only), same round
            r, rec, status = run_occ(cc, rnd, d)
            rows_o.append({**meta(cc, rnd, r, status, "occ"), **rec, "proc_wall_s": f"{r['wall']:.3f}", "own_exit": int(r["own_exit"])})
            print(f"[{rnd}/{repeats}] occ    {cc['label']:34s} {status:7s} wall {r['wall']:7.1f} s scf {rec['occ_scf_s']} it {rec['occ_iterations']}", flush=True)
            conv = f"occ:{eelec[cc['label']]}"
            r, row, status, _ = run_molscf(cc, rnd, d, header, conv=conv)
            rows_m.append({**meta(cc, rnd, r, status, "molscf-occconv"), **(row or {})})
            print(f"[{rnd}/{repeats}] molscf {cc['label']:34s} {status:7s} wall {r['wall']:7.1f} s", flush=True)
            if t == 8:
                r, row, status, _ = run_molscf(cc, rnd, d, header)
                rows_m.append({**meta(cc, rnd, r, status, "molscf-default"), **(row or {})})
                print(f"[{rnd}/{repeats}] molscf {cc['label']:34s} {status:7s} wall {r['wall']:7.1f} s (default conv)", flush=True)
            write_rows(RESULTS / f"{day}_{tag}.csv", rows_m)
            write_rows(RESULTS / f"{day}_{tag}_occ.csv", rows_o)
    print("wrote", RESULTS / f"{day}_{tag}.csv", "and _occ.csv")
    summarize_occ(RESULTS / f"{day}_{tag}.csv", RESULTS / f"{day}_{tag}_occ.csv")


# ------------------------------------------------------------------ statistics and tables
def f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")


def interval(xs):
    """(median, lo, hi, n): 95 % t-interval of the mean."""
    xs = [x for x in xs if not math.isnan(x)]
    n = len(xs)
    if n == 0:
        return float("nan"), float("nan"), float("nan"), 0
    med = statistics.median(xs)
    if n == 1:
        return med, float("nan"), float("nan"), 1
    t = T975[n - 2] if n - 1 <= len(T975) else 1.96
    h = t * statistics.stdev(xs) / math.sqrt(n)
    m = statistics.fmean(xs)
    return med, m - h, m + h, n


def ratio_interval(a, b):
    """Paired per-round ratio a/b: (median ratio, lo, hi, n) with a t-interval on log ratios."""
    lr = [math.log(x / y) for x, y in zip(a, b) if x > 0 and y > 0]
    n = len(lr)
    if n < 2:
        return float("nan"), float("nan"), float("nan"), n
    m, s = statistics.fmean(lr), statistics.stdev(lr)
    h = T975[n - 2] * s / math.sqrt(n) if n - 1 <= len(T975) else 1.96 * s / math.sqrt(n)
    return math.exp(statistics.median(lr)), math.exp(m - h), math.exp(m + h), n


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def group(rows):
    g = {}
    for r in rows:
        g.setdefault(r["label"], []).append(r)
    return g


def section_cols(rows):
    return [k for k in rows[0] if k.startswith("t_") and k != "t_untimed"]


def summarize(path):
    rows = [r for r in read(path) if r.get("status") == "ok"]
    print(f"\n{Path(path).name}: median [95 % t-interval of the mean] (n); time/it = wall_run / iterations")
    print(f"{'case':38s} {'total s':>22s} {'it':>5s} {'s/it':>7s} {'ws GB':>6s} {'load%':>6s}  top 3 sections (% of wall_total, median)")
    for label, rs in group(rows).items():
        tot = interval([f(r["wall_total"]) for r in rs])
        its = statistics.median([f(r["iterations"]) for r in rs])
        spi = statistics.median([f(r["wall_run"]) / f(r["iterations"]) for r in rs])
        ws = statistics.median([f(r["peak_ws_mb"]) for r in rs]) / 1024
        load = statistics.median([f(r["other_load_mean_pct"]) for r in rs])
        pct = {}
        for sc in section_cols(rs):
            pct[sc[2:]] = statistics.median([100 * f(r[sc]) / f(r["wall_total"]) for r in rs])
        pct["untimed"] = statistics.median([100 * f(r["t_untimed"]) / f(r["wall_total"]) for r in rs])
        top = sorted(pct.items(), key=lambda kv: -kv[1])[:3]
        print(f"{label:38s} {tot[0]:8.2f} [{tot[1]:7.2f},{tot[2]:7.2f}] ({tot[3]}) {its:5.0f} {spi:7.3f} {ws:6.1f} {load:6.1f}  "
              + ", ".join(f"{k} {v:.0f}%" for k, v in top))


# who executes the time of a section, as seen from outside the call (gtoint internals are not profiled):
#   gtoint = gtoint calls, mkl = MKL BLAS/LAPACK called from our code, libxc, ours = our loops, mixed = several
CATEGORY = {"one_electron": "gtoint", "ri_fitter": "gtoint", "ri_btensor": "gtoint", "stored_eri_setup": "gtoint",
            "ri_fit_coulomb": "gtoint", "exact_k": "gtoint", "ri_j": "mkl", "ri_k_factor": "mkl", "ri_k_dgemm": "mkl",
            "ri_k_dsyrk": "mkl", "fock_diag": "mkl", "commutator": "mkl", "ri_k": "ours", "ri_k_unpack": "ours",
            "grid_build": "ours", "xc_setup": "ours", "xc_alloc": "ours", "xc_reduce": "ours", "diis": "ours",
            "second_order": "ours", "perturbation_eval": "ours", "xc": "ours", "xc_response": "ours", "guess": "mixed",
            "jk_setup": "ours", "untimed": "ours"}


def categories(r, jk):
    """% of wall_total per category for one run row; xc_blocks is split by the CPU shares of its four stages."""
    tot = f(r["wall_total"])
    out = {}
    def add(k, sec):
        out[k] = out.get(k, 0.0) + 100 * sec / tot
    for sc in section_cols([r]):
        name = sc[2:]
        v = f(r[sc])
        if name == "xc_blocks":
            c = {k: f(r["c_" + k]) for k in ("ao_values", "density", "libxc", "vxc_assembly")}
            s = sum(c.values()) or 1.0
            add("gtoint", v * c["ao_values"] / s), add("libxc", v * c["libxc"] / s)
            add("mkl", v * (c["density"] + c["vxc_assembly"]) / s)  # dgemm plus our loops over the block, not separable
        elif name == "jk_build":
            add("gtoint" if jk == "direct" else "ours", v)
        else:
            add(CATEGORY.get(name, "ours"), v)
    add("ours", f(r["t_untimed"]))
    return out


def hotspots(path):
    rows = [r for r in read(path) if r.get("status") == "ok"]
    print("\nshare of wall_total by who executes it (median over runs); xc_blocks split by CPU-time shares of its stages")
    for label, rs in group(rows).items():
        cats = [categories(r, r["jk"]) for r in rs]
        keys = sorted({k for c in cats for k in c})
        print(f"{label:38s} " + "  ".join(f"{k} {statistics.median([c.get(k, 0.0) for c in cats]):4.0f}%" for k in keys))


def summarize_occ(mpath, opath):
    m = [r for r in read(mpath) if r.get("status") == "ok"]
    o = [r for r in read(opath) if r.get("status") == "ok" and r["round"] != "0"]
    mo = group([r for r in m if r["tool"] == "molscf-occconv"])
    md = group([r for r in m if r["tool"] == "molscf-default"])
    og = group(o)
    print("\nmolscf(occ-like convergence) vs occ, paired per round; ratio = molscf / occ, median [95 % t-interval on log ratios] (n)")
    print(f"{'case':30s} {'occ SCF s':>9s} {'occ proc s':>10s} {'ms run s':>9s} {'ms total s':>10s} {'it ms/occ':>9s} "
          f"{'run/SCF':>22s} {'total/proc':>22s} {'per-iter':>22s}")
    for label, orows in og.items():
        mrows = mo.get(label, [])
        by = {r["round"]: r for r in mrows}
        pairs = [(by[r["round"]], r) for r in orows if r["round"] in by]
        if not pairs:
            continue
        a = [f(p[0]["wall_run"]) for p in pairs]
        b = [f(p[1]["occ_scf_s"]) for p in pairs]
        a2 = [f(p[0]["wall_total"]) for p in pairs]
        b2 = [f(p[1]["proc_wall_s"]) for p in pairs]
        ia = [f(p[0]["iterations"]) for p in pairs]
        ib = [f(p[1]["occ_iterations"]) for p in pairs]
        r1, r2 = ratio_interval(a, b), ratio_interval(a2, b2)
        r3 = ratio_interval([x / i for x, i in zip(a, ia)], [x / i for x, i in zip(b, ib)])
        fmt = lambda r: f"{r[0]:6.2f} [{r[1]:5.2f},{r[2]:5.2f}]({r[3]})"
        print(f"{label:30s} {statistics.median(b):9.3f} {statistics.median(b2):10.2f} {statistics.median(a):9.2f} "
              f"{statistics.median(a2):10.2f} {statistics.median(ia):4.0f}/{statistics.median(ib):<4.0f} {fmt(r1)} {fmt(r2)} {fmt(r3)}")
    for label, rs in md.items():
        print(f"  molscf default convergence {label}: wall_run median {statistics.median([f(r['wall_run']) for r in rs]):.2f} s, "
              f"iterations {statistics.median([f(r['iterations']) for r in rs]):.0f} (n={len(rs)})")


# ------------------------------------------------------------------ overnight table: plan
# Groups in priority order: a occ comparison, c thread scaling, b method matrix, d option A/B, e size scaling.
LOCK = Path(r"D:\bench_running.lock")   # shared with the other project's timing run
GROUPS = ["a", "c", "b", "d", "e"]
GROUP_TITLE = {"a": "a  molscf vs occ (headline)", "c": "c  thread scaling, sucrose def2-SVP", "b": "b  method/backend matrix (molscf)",
               "d": "d  effect of options (interleaved A/B)", "e": "e  size scaling, polyglycines"}
PAUSE_S = 5           # between two runs
OVERHEAD_S = 9        # per run in the estimate: pause + load check + process start (an estimate)
# repeats (warm-up round included) by the first run's wall time: < 60 s, < 600 s, longer
REPS = {"a": (7, 5, 3), "c": (3, 3, 2), "b": (3, 2, 2), "d": (3, 2, 2), "e": (2, 2, 2)}
SKIP_FIRST_S = {"a": 1200, "c": 900, "b": 600, "d": 600, "e": 900}   # first run longer than this: no repeats (row kept, reason named)
THREAD_F = {1: 7.6, 2: 3.9, 4: 2.0, 8: 1.0, 12: 0.75, 16: 0.62, 24: 0.5, 32: 0.45}   # time relative to 8 threads (docs: 1 -> 8 threads 7.6x)
MJ = {"hf-direct": ("hf", "direct"), "hf-stored": ("hf", "stored"), "hf-ri": ("hf", "ri"), "pbe-ri": ("pbe", "ri"),
      "b3lyp-ri": ("b3lyp", "ri"), "r2scan-ri": ("r2scan", "ri"), "wb97x-ri": ("wb97x", "ri")}
# seconds at 8 threads, rounded from docs\performance-{baseline,xc,rijk}.md (loaded machine; wB97X/r2SCAN/TZVP rows partly guessed)
BASE8 = {("alanine", "def2-svp"): {"hf-direct": 1.4, "hf-stored": 1.0, "hf-ri": 0.5, "pbe-ri": 1.7, "b3lyp-ri": 2.6, "r2scan-ri": 3, "wb97x-ri": 4},
         ("sucrose", "def2-svp"): {"hf-direct": 70, "hf-stored": 130, "hf-ri": 12, "pbe-ri": 22, "b3lyp-ri": 45, "r2scan-ri": 35, "wb97x-ri": 60},
         ("sucrose", "def2-tzvp"): {"hf-ri": 60, "pbe-ri": 70, "b3lyp-ri": 150, "r2scan-ri": 100, "wb97x-ri": 190}}
GLY15_8 = {"hf-ri": 700, "pbe-ri": 600, "b3lyp-ri": 900, "r2scan-ri": 800, "wb97x-ri": 1000}   # 8-thread equivalent of 584 s at 24 (loaded)
OPT_F = {"incremental=0": 1.6, "second_order=on": 1.5, "uhf=1": 2.0, "guess=core": 1.3}
NBF_PER_RESIDUE = 72.6    # gly15 def2-SVP: 1089 basis functions
RI_GB = lambda nbf: 26.3 * (nbf / 1089.0) ** 3   # peak working set of HF RI-JK (docs: gly15 26.3 GB), cubic extrapolation


def gly_n(mol):
    m = re.fullmatch(r"gly(\d+)", mol)
    return int(m.group(1)) if m else None


def est_ms(mol, basis, mname, thr, opts=""):
    n = gly_n(mol)
    if n is not None:
        base = GLY15_8[mname] * (n / 15.0) ** 3
    else:
        base = BASE8[(mol, basis)][mname]
    t = base * THREAD_F[thr]
    for k, v in OPT_F.items():
        if k in opts:
            t *= v
    return t


def mk(plan, group, block, arm, tool, mol, basis, mname, thr, conv="default", grid=3, mem=MEM_MB, opts="", skip=None, paired=True):
    meth, jk = MJ[mname]
    iid = f"{tool}|{conv}|{mol}|{basis}|{mname}|t{thr}|g{grid}|m{mem}|{opts}"
    if iid in plan["seen"]:
        return None
    est = est_ms(mol, basis, mname, thr, opts) * (0.8 if conv != "default" else 1.0)
    if tool == "occ":
        est = est_ms(mol, basis, mname, thr, opts) * (1.5 if thr <= 8 else 2.5)
    it = dict(id=iid, group=group, block=block, arm=arm, tool=tool, mol=mol, basis=basis, mname=mname, method=meth, jk=jk, thr=thr,
              conv=conv, grid=grid, mem=mem, opts=opts, est=est, skip=skip or SKIP_FIRST_S[group], paired=paired,
              timeout=int(min(2400, max(600 if tool == "molscf" else 900, 5 * est))), slug=f"i{len(plan['items']):03d}")
    plan["seen"].add(iid)
    plan["items"].append(it)
    return it


def add_block(plan, group, name, items, paired=True, monotone=False, reps_cap=None):
    items = [i for i in items if i]
    if items:
        for k, i in enumerate(items):
            i["ord"] = k
        plan["blocks"].append(dict(group=group, name=name, items=items, paired=paired, monotone=monotone, reps_cap=reps_cap))


def build_plan(only=""):
    P = dict(items=[], blocks=[], seen=set(), excluded=[])
    # a: occ comparison. Arms in one round: occ, molscf with occ-like convergence (E_elec from occ's run of the same round), molscf default
    def occ_block(mol, mname, thr, skip=None, cap=None):
        b = f"a/{mol}/{mname}/t{thr}"
        add_block(P, "a", b, [mk(P, "a", b, "occ", "occ", mol, "def2-svp", mname, thr, conv="-", skip=skip),
                              mk(P, "a", b, "ms-occconv", "molscf", mol, "def2-svp", mname, thr, conv="occ", skip=skip),
                              mk(P, "a", b, "ms-default", "molscf", mol, "def2-svp", mname, thr, skip=skip)], reps_cap=cap)
    for mol, thr in (("alanine", 8), ("alanine", 24), ("sucrose", 8), ("sucrose", 24)):
        for mname in ("hf-ri", "pbe-ri", "b3lyp-ri", "r2scan-ri"):
            if mname == "r2scan-ri" and mol == "sucrose" and thr == 8:   # trimmed for the 4.75 h budget; the t24 pair is kept
                continue
            occ_block(mol, mname, thr)
    occ_block("sucrose", "hf-ri", 32)
    if est_ms("gly15", "def2-svp", "hf-ri", 24) * 2.5 <= 600:   # gly15 only where a single run (occ included) stays under 10 min at 24 threads
        occ_block("gly15", "hf-ri", 24, skip=600, cap=2)
    else:
        P["excluded"].append(f"a/gly15/hf-ri/t24: occ estimate {est_ms('gly15', 'def2-svp', 'hf-ri', 24) * 2.5:.0f} s > 10 min (molscf alone: group e)")
    # c: thread scaling (opts marker grp=c keeps these runs apart from the identical case in group a)
    for mname in ("hf-ri", "hf-direct", "pbe-ri", "b3lyp-ri"):
        b = f"c/sucrose/{mname}"
        add_block(P, "c", b, [mk(P, "c", b, f"t{t}", "molscf", "sucrose", "def2-svp", mname, t, opts="grp=c", paired=False)
                              for t in ((4, 8, 12, 16, 24, 32) if mname == "hf-direct" else (1, 2, 4, 8, 12, 16, 24, 32))], paired=False)   # hf-direct: 1 and 2 threads = 9 and 4.5 min per run, left out; efficiency is then relative to 4 threads
    # b: method matrix (cases identical to a's molscf default arm are not run twice: the summary reads them from a)
    for mol, basis, thr, ms in [("alanine", "def2-svp", 8, ("hf-direct", "hf-stored", "hf-ri", "pbe-ri", "b3lyp-ri", "r2scan-ri", "wb97x-ri")),
                                ("alanine", "def2-svp", 24, ("hf-direct", "hf-stored", "hf-ri", "pbe-ri", "b3lyp-ri", "r2scan-ri", "wb97x-ri")),
                                ("sucrose", "def2-svp", 8, ("hf-direct", "hf-stored", "wb97x-ri")),
                                ("sucrose", "def2-svp", 24, ("hf-direct", "hf-stored", "wb97x-ri")),
                                                                ("sucrose", "def2-tzvp", 24, ("hf-ri", "pbe-ri")),
]:
        b = f"b/{mol}/{basis}/t{thr}"
        its = []
        for m in ms:
            if mol == "gly15" and est_ms(mol, basis, m, thr) > 600:
                P["excluded"].append(f"{b}/{m}: estimate {est_ms(mol, basis, m, thr):.0f} s > 10 min")
                continue
            its.append(mk(P, "b", b, m, "molscf", mol, basis, m, thr, paired=False))
        add_block(P, "b", b, its, paired=False)
    # d: options, each an interleaved A/B (24 threads, the production setting); marker ab=<block> keeps arms unique
    def ab(name, mol, mname, arms, thr=24, basis="def2-svp", grid=3):
        b = f"d/{name}/{mol}/{mname}"
        add_block(P, "d", b, [mk(P, "d", b, an, "molscf", mol, basis, mname, thr, grid=grid, mem=mem, opts=(o + " " if o else "") + f"ab={name}")
                              for an, o, mem in arms])
    for mol, mem_small, ms in (("sucrose", 3000, ("pbe-ri",)), ("alanine", 1000, ("pbe-ri",))):
        for m in ms:
            ab("aocache", mol, m, [("cache-on", "", MEM_MB), ("cache-off", "", mem_small)])
    for mol in ("sucrose", "alanine"):
        ab("incremental", mol, "hf-direct", [("incr-on", "incremental=1", MEM_MB), ("incr-off", "incremental=0", MEM_MB)])
    b = "d/grid/sucrose/pbe-ri"
    add_block(P, "d", b, [mk(P, "d", b, f"grid{g}", "molscf", "sucrose", "def2-svp", "pbe-ri", 24, grid=g, opts="ab=grid") for g in (2, 3, 4)])
    for mol, m in (("sucrose", "hf-ri"), ("sucrose", "pbe-ri")):
        ab("secondorder", mol, m, [("so-auto", "second_order=auto", MEM_MB), ("so-off", "second_order=off", MEM_MB), ("so-on", "second_order=on", MEM_MB)])
    for mol, m in (("sucrose", "hf-ri"), ("alanine", "pbe-ri")):
        ab("guess", mol, m, [("sad", "guess=sad", MEM_MB), ("core", "guess=core", MEM_MB), ("small", "guess=small", MEM_MB)])
    for mol in ("sucrose",):
        ab("uhf", mol, "hf-ri", [("rhf", "uhf=0", MEM_MB), ("uhf", "uhf=1", MEM_MB)])
    # e: size scaling, polyglycine n residues (7n + 2 atoms), 24 threads, sizes ascending in every round; a size whose first run is too
    # slow stops the larger ones (monotone)
    for m in ("hf-ri", "pbe-ri"):
        b = f"e/gly/{m}"
        its = []
        for n in ((5, 8, 11) if m == 'pbe-ri' else (5, 8, 11, 15)):   # PBE series trimmed for the budget (gly15 PBE is in group b)
            nbf = NBF_PER_RESIDUE * n
            if RI_GB(nbf) > 95:
                P["excluded"].append(f"{b}/gly{n}: estimated {RI_GB(nbf):.0f} GB")
                continue
            its.append(mk(P, "e", b, f"gly{n}", "molscf", f"gly{n}", "def2-svp", m, 24, opts="grp=e", paired=False))
        add_block(P, "e", b, its, paired=False, monotone=True)
    if only:
        P["blocks"] = [dict(b, items=[i for i in b["items"] if only in i["id"]]) for b in P["blocks"]]
        P["blocks"] = [b for b in P["blocks"] if b["items"]]
    order = {g: k for k, g in enumerate(GROUPS)}
    P["blocks"].sort(key=lambda b: order[b["group"]])   # stable: the order of definition inside a group is kept
    return P


def plan_smoke():
    """Tiny plan for testing the driver logic: water / sto-3g only (no occ, no long runs)."""
    P = dict(items=[], blocks=[], seen=set(), excluded=[])
    BASE8[("water", "sto-3g")] = {"hf-direct": 0.1, "hf-ri": 0.1}
    b = "c/water/hf-direct"
    add_block(P, "c", b, [mk(P, "c", b, f"t{t}", "molscf", "water", "sto-3g", "hf-direct", t, opts="grp=c", paired=False) for t in (1, 2)], paired=False)
    b = "d/uhf/water/hf-ri"
    add_block(P, "d", b, [mk(P, "d", b, "rhf", "molscf", "water", "sto-3g", "hf-ri", 2, opts="uhf=0 ab=uhf"),
                          mk(P, "d", b, "uhf", "molscf", "water", "sto-3g", "hf-ri", 2, opts="uhf=1 ab=uhf")])
    return P


def reps_for(group, wall):
    lo, mid, hi = REPS[group]
    return lo if wall < 60 else mid if wall < 600 else hi


def block_runs(b, max_reps=None):
    """(runs, seconds) of a block by the doc estimates (clearly an estimate)."""
    items = b["items"]
    cap = b.get("reps_cap")
    tot = runs = 0
    wmax = max(i["est"] for i in items)
    for i in items:
        n = reps_for(b["group"], wmax if b["paired"] else i["est"])
        n = min(n, cap or n, max_reps or n)
        runs += n
        tot += n * (i["est"] + OVERHEAD_S)
    return runs, tot


def print_budget(P, budget_h, max_reps=None):
    print("\nPLAN (priority order). Estimated durations come from the indicative timings in docs\\performance-*.md (loaded machine,")
    print("8 thread equivalents scaled by thread count; occ = 1.5x (8 threads) / 2.5x (24 threads) the molscf RI time: a GUESS).")
    totals = {}
    for b in P["blocks"]:
        runs, sec = block_runs(b, max_reps)
        t = totals.setdefault(b["group"], [0, 0, 0.0])
        t[0] += 1
        t[1] += runs
        t[2] += sec
        if b["group"] in dry_detail:
            print(f"  {b['name']:34s} {len(b['items']):2d} cases  {runs:4d} runs  ~{sec / 60:6.1f} min   " + ", ".join(i["arm"] for i in b["items"]))
    print()
    tot = 0.0
    for g in GROUPS:
        if g in totals:
            blk, runs, sec = totals[g]
            tot += sec
            print(f"group {GROUP_TITLE[g]:46s} {blk:3d} blocks {runs:5d} runs  ~{sec / 3600:5.2f} h   cumulative {tot / 3600:5.2f} h")
    print(f"TOTAL estimate {tot / 3600:.2f} h of {budget_h:.2f} h budget (window 01:30-06:30, stop 06:25): "
          + ("FITS" if tot / 3600 <= budget_h else "EXCEEDS: lower-priority groups are cut at the stop time (resume tomorrow with --resume)"))
    for x in P["excluded"]:
        print("  excluded:", x)


dry_detail = set(GROUPS)


# ------------------------------------------------------------------ overnight: time, lock, log
class Log:
    path = None

    @classmethod
    def w(cls, msg):
        line = f"{datetime.datetime.now().isoformat(timespec='seconds')} {msg}"
        print(line, flush=True)
        if cls.path:
            with open(cls.path, "a", encoding="utf-8") as fh:
                fh.write(line + "\n")


def parse_hhmm(s, ref, evening_rule=False):
    """Time of day s (HH:MM) on the date of ref; with evening_rule an earlier time than ref on an evening ref means the next morning."""
    if "T" in s or len(s) > 5:
        return datetime.datetime.fromisoformat(s)
    h, m = map(int, s.split(":"))
    d = ref.replace(hour=h, minute=m, second=0, microsecond=0)
    if d <= ref and evening_rule and ref.hour >= 12 and h < 12:
        d += datetime.timedelta(days=1)
    return d


def resolve_start(s, now):
    if s == "now":
        return now
    d = parse_hhmm(s, now)
    return d if d > now else d + datetime.timedelta(days=1)


def lock_head(lock):
    try:
        t = lock.read_text(errors="replace").strip()
        return t.split()[0] if t else "", t
    except OSError:
        return "?", ""


def wait_for_start(start_dt, lock, allow_early, grace_s, poll_s):
    """Sleeps (cheap polling, nothing else) until start_dt and no lock; lock still present grace_s after start_dt: start anyway."""
    floor = start_dt.replace(hour=21, minute=15, second=0, microsecond=0)
    if floor > start_dt:
        floor -= datetime.timedelta(days=1)
    Log.w(f"waiting: start {start_dt.isoformat(timespec='minutes')}, lock {lock}, grace {grace_s} s, allow-early {allow_early}")
    last_state, beat = None, time.time()
    while True:
        now = datetime.datetime.now()
        locked = lock.exists()
        if allow_early and now >= floor and not locked:
            return "early start (--allow-early), lock absent"
        if now >= start_dt:
            if not locked:
                return ""
            if (now - start_dt).total_seconds() >= grace_s:
                return f"started {grace_s} s after the start time with the lock still present ({lock_head(lock)[1][:80]!r})"
        state = (now >= start_dt, locked)
        if state != last_state or time.time() - beat > 1800:
            Log.w(f"waiting ({'start time passed' if state[0] else 'before start time'}, lock {'present' if locked else 'absent'})")
            last_state, beat = state, time.time()
        time.sleep(poll_s)


def take_lock(lock, iso):
    mine = f"DUSK {iso}"
    if lock.exists() and lock_head(lock)[0] != "DUSK":
        Log.w(f"lock {lock} belongs to someone else ({lock_head(lock)[1][:80]!r}): left untouched, not created by us")
        return None
    lock.write_text(mine + "\n")
    return mine


def release_lock(lock, mine):
    """Deletes the lock only if it is ours: first word DUSK and exactly the line we wrote."""
    if mine and lock.exists():
        head, txt = lock_head(lock)
        if head == "DUSK" and txt == mine:
            lock.unlink()
            Log.w("lock removed")
        else:
            Log.w(f"lock {lock} is not ours any more ({txt[:60]!r}): left in place")


# ------------------------------------------------------------------ overnight: running
def git_commit():
    try:
        return subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"], capture_output=True, text=True, timeout=20).stdout.strip() or "unknown"
    except Exception:
        return "unknown"


def natoms(mol):
    try:
        return int(xyz_of(mol).read_text().split()[0])
    except Exception:
        return ""


class Night:
    def __init__(self, a, stem, plan, note, commit, hdr):
        self.a, self.plan, self.note, self.commit, self.hdr = a, plan, note, commit, hdr
        self.csv = RESULTS / (stem + ".csv")
        self.scratch = SCRATCH / stem
        self.scratch.mkdir(parents=True, exist_ok=True)
        self.rows = read(self.csv) if a.resume and self.csv.exists() else []
        self.done = {(r["item"], int(r["round"])) for r in self.rows}
        self.dropped = {r["item"]: r["drop_reason"] for r in self.rows if r.get("drop_reason")}
        self.reps = {r["item"]: int(r["reps_target"]) for r in self.rows if r.get("reps_target")}
        self.eelec = {r["block"]: f(r["occ_e_elec"]) for r in self.rows if r.get("tool") == "occ" and r.get("status") == "ok"}
        env = {k: os.environ.get(k, "unset") for k in ("KMP_AFFINITY", "OMP_PROC_BIND", "OMP_PLACES", "KMP_BLOCKTIME")}
        self.envcols = {"commit": commit, "start_note": note, "priority": "normal", "env_KMP_AFFINITY": env["KMP_AFFINITY"],
                        "env_OMP_PROC_BIND": env["OMP_PROC_BIND"], "env_OMP_PLACES": env["OMP_PLACES"], "env_KMP_BLOCKTIME": env["KMP_BLOCKTIME"]}

    def save(self):
        tmp = self.csv.with_suffix(".tmp")
        write_rows(tmp, self.rows)
        os.replace(tmp, self.csv)

    def est(self, it):
        w = [f(r["proc_wall_s"]) for r in self.rows if r["item"] == it["id"] and r["status"] == "ok"]
        return statistics.median(w) if w else it["est"]

    def run(self, it, rnd):
        ts = datetime.datetime.now().isoformat(timespec="seconds")
        c = dict(mol=it["mol"], basis=it["basis"], method=it["method"], jk=it["jk"], aux=AUX if it["jk"] == "ri" else "-", threads=it["thr"],
                 grid=it["grid"], conv=it["conv"], label=it["slug"], timeout=it["timeout"])
        err = ""
        if it["tool"] == "occ":
            r, rec, status = run_occ(c, rnd, self.scratch)
            rec = dict(rec, iterations=rec["occ_iterations"], energy=rec["occ_energy"], converged=int(rec["occ_scf_s"] is not None),
                       peak_ws_mb=f"{r['ws']:.0f}", threads=it["thr"])
            outp = self.scratch / f"occ_{it['slug']}_{rnd}" / "stdout.txt"
        else:
            conv = f"occ:{self.eelec[it['block']]}" if it["conv"] == "occ" else "default"
            out = self.scratch / f"{it['slug']}_{rnd}.csv"
            cmd = [str(BENCH), str(xyz_of(it["mol"])), it["basis"], it["method"], it["jk"], c["aux"], str(it["thr"]), str(it["grid"]), "1",
                   conv, str(it["mem"])]
            env = clean_env({"OMP_NUM_THREADS": str(it["thr"]), "MKL_NUM_THREADS": str(it["thr"])}, ())
            if it["opts"]:
                env["BENCH_OPTS"] = it["opts"]
            r = run_process(cmd, env=env, out_path=str(out), timeout=it["timeout"])
            row = parse_bench(out, self.hdr)
            status = "ok" if row and r["rc"] == 0 else ("timeout" if r["timed_out"] else "error")
            rec, outp = dict(row or {}), out
        if status != "ok":
            try:
                err = " | ".join(Path(outp).read_text(errors="replace").strip().splitlines()[-4:])[:400]
            except OSError:
                err = ""
        base = meta(dict(label=it["id"]), rnd, r, status, it["tool"])
        row = {**base, "timestamp": ts, "group": it["group"], "block": it["block"], "arm": it["arm"], "item": it["id"], "ord": it["ord"],
               "case_mol": it["mol"], "case_basis": it["basis"], "case_method": it["method"], "case_jk": it["jk"], "case_threads": it["thr"],
               "case_grid": it["grid"], "case_conv": it["conv"], "case_mem_mb": it["mem"], "case_opts": it["opts"], "natoms": natoms(it["mol"]),
               "warmup": int(rnd == 1), "env_OMP_NUM_THREADS": "" if it["tool"] == "occ" else it["thr"],
               "env_MKL_NUM_THREADS": "" if it["tool"] == "occ" else it["thr"], "error_tail": err, **self.envcols, **rec}
        return row, r["wall"], status

    def decide(self, it, row, wall, status, blk):
        """Drop rules; returns nothing, updates state and the row's drop_reason / reps_target."""
        rnd = int(row["round"])
        reason = ""
        if status != "ok":
            reason = f"{status} (rc/outcome, see error_tail)"
        elif rnd == 1 and wall > it["skip"]:
            reason = f"first run {wall:.0f} s > {it['skip']} s: no repeats"
        if it["tool"] == "occ" and status == "ok":
            self.eelec[it["block"]] = f(row.get("occ_e_elec"))
        if rnd == 1 and status == "ok":
            if not blk["paired"]:
                n = min(reps_for(it["group"], wall), blk.get("reps_cap") or 99, self.a.max_reps or 99)
                self.reps[it["id"]] = row["reps_target"] = n
        if reason:
            row["drop_reason"] = reason
            self.dropped[it["id"]] = reason
            if blk["paired"] and (it["tool"] == "occ" or (rnd == 1 and it["group"] == "d")):   # a pair is meaningless without its other arm
                for i in blk["items"]:
                    self.dropped.setdefault(i["id"], f"block dropped with {it['arm']}: {reason}")
            if blk["monotone"]:
                for i in blk["items"][it["ord"] + 1:]:
                    if (i["id"], 1) not in self.done and i["id"] not in self.dropped:
                        self.dropped[i["id"]] = f"larger than {it['arm']}, which {reason}"
                        skip = {"item": i["id"], "round": 1, "status": "skipped", "drop_reason": self.dropped[i["id"]], "group": i["group"],
                                "block": i["block"], "arm": i["arm"], "tool": i["tool"], "timestamp": datetime.datetime.now().isoformat(timespec="seconds"),
                                "case_mol": i["mol"], "case_basis": i["basis"], "case_method": i["method"], "case_threads": i["thr"], **self.envcols}
                        self.rows.append(skip)
                        self.done.add((i["id"], 1))
            Log.w(f"   dropped: {self.dropped[it['id']]}")

    def go(self, stop, end):
        for blk in self.plan["blocks"]:
            Log.w(f"block {blk['name']} ({len(blk['items'])} cases)")
            rnd = 1
            while True:
                live = [i for i in blk["items"] if i["id"] not in self.dropped]
                if not live or rnd > max(self.reps.get(i["id"], 1) for i in live):
                    break
                for it in live:
                    if it["id"] in self.dropped or (it["id"], rnd) in self.done or rnd > self.reps.get(it["id"], 1):
                        continue
                    now = datetime.datetime.now()
                    if now >= stop:
                        Log.w(f"stop time {stop:%H:%M} reached: no new run")
                        return "stop"
                    if now + datetime.timedelta(seconds=self.est(it)) > end:
                        Log.w(f"skipped (would pass {end:%H:%M}): {it['id']} round {rnd}, estimate {self.est(it):.0f} s")
                        continue
                    if it["conv"] == "occ" and f(self.eelec.get(it["block"])) != f(self.eelec.get(it["block"])):   # NaN: occ failed
                        self.dropped[it["id"]] = "no E_elec from occ"
                        continue
                    r, wall, status = self.run(it, rnd)
                    self.decide(it, r, wall, status, blk)
                    self.rows.append(r)
                    self.done.add((it["id"], rnd))
                    self.save()
                    Log.w(f"[{rnd}/{self.reps.get(it['id'], '?')}] {it['block']} {it['arm']:12s} {status:7s} wall {wall:8.1f} s  other load "
                          f"{r.get('other_load_mean_pct', '?')} %  it {r.get('iterations', '?')}")
                    time.sleep(PAUSE_S)
                if rnd == 1 and blk["paired"]:   # one repeat count for all arms, from the slowest first run
                    walls = [self.est(i) for i in live if (i["id"], 1) in self.done and i["id"] not in self.dropped]
                    n = min(reps_for(blk["group"], max(walls or [0])), blk.get("reps_cap") or 99, self.a.max_reps or 99)
                    for i in live:
                        if i["id"] not in self.dropped:
                            self.reps[i["id"]] = n
                    for r in self.rows:
                        if r["item"] in self.reps and r["round"] in (1, "1") and r.get("status") == "ok":
                            r["reps_target"] = self.reps[r["item"]]
                    self.save()
                rnd += 1
        return "done"


def ensure_geoms(P):
    need = {i["mol"] for i in P["items"] if gly_n(i["mol"]) and not xyz_of(i["mol"]).exists()}
    GENGEOM.mkdir(parents=True, exist_ok=True)
    for m in sorted(need):
        subprocess.run([sys.executable, "-I", str(GEOM / "gen_polyglycine.py"), str(gly_n(m)), str(GENGEOM / f"{m}.xyz")], capture_output=True, check=True)
        Log.w(f"generated {GENGEOM / (m + '.xyz')} ({natoms(m)} atoms)")


def overnight(a):
    smoke = a.table == "smoke"
    P = plan_smoke() if smoke else build_plan(a.only)
    if a.dry:
        print_budget(P, a.budget_h, a.max_reps)
        return
    existing = sorted(RESULTS.glob(f"*_{a.tag}.csv"))
    stem = existing[-1].stem if a.resume and existing else f"{datetime.date.today().isoformat()}_{a.tag}"
    if (RESULTS / (stem + ".csv")).exists() and not a.resume:
        sys.exit(f"{stem}.csv exists: use --resume to continue it or another --tag")
    Log.path = RESULTS / (stem + ".log")
    lock = Path(a.lock_file)
    now = datetime.datetime.now()
    start_dt = resolve_start(a.start_at or ("01:30" if not smoke else "now"), now)
    stop = parse_hhmm(a.stop_at, start_dt if start_dt > now else now, evening_rule=True)
    end = parse_hhmm(a.end_by, stop, evening_rule=False)
    if end < stop:
        end += datetime.timedelta(days=1)
    Log.w(f"launch: tag {a.tag}, start {start_dt:%Y-%m-%d %H:%M}, stop {stop:%Y-%m-%d %H:%M}, end-by {end:%H:%M}, csv {stem}.csv, resume {a.resume}")
    note = wait_for_start(start_dt, lock, a.allow_early, a.grace_s, a.poll_s)
    mine = None
    try:
        mine = take_lock(lock, datetime.datetime.now().isoformat(timespec="seconds"))
        if note:
            Log.w("NOTE: " + note)
        if not BENCH.exists():
            sys.exit(f"molscf_bench missing: {BENCH}")
        if any(i["tool"] == "occ" for i in P["items"]) and not OCC_EXE.exists():
            sys.exit(f"NoSpherA2.exe missing: {OCC_EXE}")
        ensure_geoms(P)
        commit, hdr = git_commit(), bench_header()
        try:
            power = subprocess.run(["powercfg", "/getactivescheme"], capture_output=True, text=True, timeout=10).stdout.strip()
        except Exception:
            power = "unknown"
        st = BENCH.stat()
        metaf = RESULTS / (stem + ".meta.txt")
        with open(metaf, "a", encoding="utf-8") as fh:
            fh.write(f"# {datetime.datetime.now().isoformat(timespec='seconds')} start of a session\ncommit {commit} (read once)\nstart_note {note or 'none'}\n"
                     f"bench_exe {BENCH} size {st.st_size} mtime {datetime.datetime.fromtimestamp(st.st_mtime).isoformat(timespec='seconds')}\n"
                     f"threads: OMP_NUM_THREADS = MKL_NUM_THREADS = thread argument (set by the driver per run; occ: both scrubbed, threads from its TOML)\n"
                     + "".join(f"{k} = {os.environ.get(k, 'unset')} (inherited, left at default)\n" for k in ("KMP_AFFINITY", "OMP_PROC_BIND", "OMP_PLACES", "KMP_BLOCKTIME"))
                     + f"priority normal, one process at a time, pause {PAUSE_S} s, BENCH_* of the calling shell removed\npower {power}\n"
                     f"stop {stop.isoformat(timespec='minutes')} end-by {end.isoformat(timespec='minutes')} args {vars(a)}\n")
        N = Night(a, stem, P, note, commit, hdr)
        Log.w(f"start: commit {commit}, {len(P['items'])} cases, {len(N.rows)} rows resumed")
        try:
            res = N.go(stop, end)
        finally:
            N.save()
        Log.w(f"run ended: {res}, {len(N.rows)} rows")
        try:
            summarize_overnight(N.csv, a.no_warmup)
        except Exception as e:  # the CSV is the result; a summary bug must not hide it
            Log.w(f"summary failed: {e!r} (rerun with --summary)")
    finally:
        release_lock(lock, mine)


# ------------------------------------------------------------------ overnight: summary
def boot(xs, stat=statistics.median, B=2000, seed=20261127):
    """(stat, lo, hi, n): bootstrap percentile 95 % interval (fixed seed); no interval for n < 3."""
    xs = [x for x in xs if x == x]
    n = len(xs)
    if n == 0:
        return float("nan"), float("nan"), float("nan"), 0
    m = stat(xs)
    if n < 3:
        return m, float("nan"), float("nan"), n
    rng = random.Random(seed)
    bs = sorted(stat([xs[rng.randrange(n)] for _ in range(n)]) for _ in range(B))
    return m, bs[int(0.025 * B)], bs[int(0.975 * B) - 1], n


def ci(t, d=2):
    m, lo, hi, n = t
    if n == 0:
        return "-"
    if lo != lo:
        return f"{m:.{d}f} (n={n})"
    return f"{m:.{d}f} [{lo:.{d}f}, {hi:.{d}f}] (n={n})"


def rat(t, d=2):
    """ratio with a verdict: an interval containing 1 is 'no difference'."""
    m, lo, hi, n = t
    if n == 0:
        return "-"
    if lo != lo:
        return f"{m:.{d}f} (n={n}, too few for an interval)"
    return f"{m:.{d}f} [{lo:.{d}f}, {hi:.{d}f}] (n={n})" + (" no difference" if lo <= 1 <= hi else "")


def val(r, k):
    """run / total / it for one row, molscf or occ."""
    if r["tool"] == "occ":
        run, tot, it = f(r.get("occ_scf_s")), f(r.get("proc_wall_s")), f(r.get("occ_iterations"))
    else:
        run, tot, it = f(r.get("wall_run")), f(r.get("wall_total")), f(r.get("iterations"))
    return {"run": run, "total": tot, "it": it, "spi": run / it if it else float("nan")}[k]


def paired(ra, rb, k):
    a, b = {r["round"]: r for r in ra}, {r["round"]: r for r in rb}
    return [val(a[x], k) / val(b[x], k) for x in a if x in b and val(a[x], k) > 0 and val(b[x], k) > 0]


def md_table(head, rows):
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]


def top_sections(rs, k=4):
    out = {}
    for sc in section_cols(rs):
        out[sc[2:]] = statistics.median([f(r[sc]) for r in rs])
    return ", ".join(f"{n} {v:.2f}" for n, v in sorted(out.items(), key=lambda kv: -kv[1])[:k] if v > 0)


def fit_slope(pts):
    """OLS slope of log y on log x for (x, [y...]) groups: slope of the medians, bootstrap percentile interval resampling runs within a size."""
    def slope(xy):
        lx, ly = [math.log(x) for x, _ in xy], [math.log(y) for _, y in xy]
        mx, my = statistics.fmean(lx), statistics.fmean(ly)
        return sum((a - mx) * (b - my) for a, b in zip(lx, ly)) / sum((a - mx) ** 2 for a in lx)
    pts = [(x, ys) for x, ys in pts if x > 0 and ys and all(y > 0 for y in ys)]
    if len(pts) < 3:
        return float("nan"), float("nan"), float("nan"), len(pts)
    s0 = slope([(x, statistics.median(ys)) for x, ys in pts])
    rng, bs = random.Random(20261127), []
    for _ in range(2000):
        bs.append(slope([(x, statistics.median([ys[rng.randrange(len(ys))] for _ in ys])) for x, ys in pts]))
    bs.sort()
    return s0, bs[50], bs[1949], len(pts)


def summarize_overnight(path, no_warmup=False):
    allrows = read(path)
    out = [f"# Overnight benchmark summary: {Path(path).name}", ""]
    if allrows:
        r0 = allrows[0]
        out += [f"commit {r0.get('commit')}, first row {r0.get('timestamp')}, last row {allrows[-1].get('timestamp')}; start note: {r0.get('start_note') or 'none'}",
                f"affinity/env (inherited, default): KMP_AFFINITY={r0.get('env_KMP_AFFINITY')}, OMP_PROC_BIND={r0.get('env_OMP_PROC_BIND')}, "
                f"OMP_PLACES={r0.get('env_OMP_PLACES')}; OMP/MKL_NUM_THREADS = thread argument; priority normal.", ""]
    out += ["Statistics: median with a 95 % bootstrap percentile interval of the median (2000 resamples, seed 20261127); no interval for n < 3. "
            "n = runs used, always shown. Ratios are formed per round (both arms ran in the same round, interleaved) and carry their own interval; "
            "'no difference' = the interval contains 1. The first run of every case is a warm-up (flagged `warmup` in the CSV): "
            + ("EXCLUDED from this summary (--no-warmup)." if no_warmup else "INCLUDED here; rerun with `--no-warmup` for the version without."), "",
            "Machine: i9-13900, 8 P-cores with hyper-threading (16 threads) + 16 E-cores (16 threads) = 32 logical CPUs. Thread counts up to 16 can "
            "sit on P-cores alone, 24 and 32 add E-cores and hyper-thread siblings, so parallel efficiency at 12-32 threads is not comparable "
            "with the ideal 1/threads: the cores differ in speed.", ""]
    ok = [r for r in allrows if r.get("status") == "ok" and not (no_warmup and r.get("warmup") == "1")]
    byitem = {}
    for r in ok:
        byitem.setdefault(r["item"], []).append(r)

    # a: occ
    out += ["## a. molscf vs occ (same basis def2-SVP, def2-universal-jkfit, same threads)", "",
            "occ SCF s = occ's own 'SCF energy converged after' time; occ proc s = process wall time; molscf run = SCF::run, total = construction + run. "
            "ms-occconv = molscf with occ's convergence rule (E_elec from occ), ms-default = molscf default convergence. Ratios molscf/occ. "
            "DFT grids differ between the programs (unequal work).", ""]
    blocks = {}
    for r in ok:
        if r["group"] == "a":
            blocks.setdefault(r["block"], {}).setdefault(r["arm"], []).append(r)
    rows = []
    for b, arms in blocks.items():
        o, c, d = arms.get("occ", []), arms.get("ms-occconv", []), arms.get("ms-default", [])
        if not o:
            continue
        rows.append([b[2:], ci(boot([val(r, "run") for r in o]), 3), ci(boot([val(r, "total") for r in o]), 2), ci(boot([val(r, "run") for r in c]), 3),
                     ci(boot([val(r, "total") for r in c]), 2), f"{statistics.median([val(r, 'it') for r in c] or [float('nan')]):.0f}/{statistics.median([val(r, 'it') for r in o]):.0f}",
                     ci(boot([val(r, "spi") for r in c]), 4), ci(boot([val(r, "spi") for r in o]), 4), rat(boot(paired(c, o, "run"))),
                     rat(boot(paired(c, o, "total"))), rat(boot(paired(c, o, "spi"))), ci(boot([val(r, "run") for r in d]), 3),
                     f"{statistics.median([val(r, 'it') for r in d] or [float('nan')]):.0f}", rat(boot(paired(d, o, "run")))])
    out += md_table(["case (mol/method/threads)", "occ SCF s", "occ proc s", "ms-occconv run s", "ms-occconv total s", "iterations ms/occ", "ms s/iter",
                     "occ s/iter", "ratio run/SCF", "ratio total/proc", "ratio per iteration", "ms-default run s", "ms-default iterations",
                     "default run / occ SCF"], rows) + [""]

    # c: thread scaling
    out += ["## c. thread scaling, sucrose def2-SVP", "",
            "speed-up = median total(1 thread) / median total(t); efficiency = speed-up / t (threads above 8 use E-cores / siblings, see header). "
            "Sections: median seconds per thread count, the 5 sections with the largest time at 1 thread; the one whose speed-up lags is where scaling stops.", ""]
    for b in sorted({r["block"] for r in ok if r["group"] == "c"}):
        rs = [r for r in ok if r["block"] == b]
        thr = sorted({int(r["case_threads"]) for r in rs})
        if not thr:
            continue
        by = {t: [r for r in rs if int(r["case_threads"]) == t] for t in thr}
        t1 = statistics.median([val(r, "total") for r in by[thr[0]]])
        secs = [sc for sc, _ in sorted(((sc, statistics.median([f(r[sc]) for r in by[thr[0]]])) for sc in section_cols(by[thr[0]])), key=lambda kv: -kv[1])[:5]]
        rows = []
        for t in thr:
            tt = statistics.median([val(r, "total") for r in by[t]])
            sp = t1 / tt
            rows.append([t, ci(boot([val(r, "total") for r in by[t]]), 2), f"{sp:.2f}", f"{sp * thr[0] / t:.2f}", f"{statistics.median([val(r, 'it') for r in by[t]]):.0f}",
                         f"{statistics.median([f(r['peak_ws_mb']) for r in by[t]]) / 1024:.1f}"]
                        + [f"{statistics.median([f(r[sc]) for r in by[t]]):.2f}" for sc in secs])
        out += [f"**{b[2:]}** (speed-up relative to {thr[0]} thread(s))", ""] + md_table(["threads", "total s", "speed-up", "efficiency", "iterations", "peak GB"] + [s[2:] for s in secs], rows) + [""]

    # b: matrix
    out += ["## b. method/backend matrix (molscf, default options, grid 3); includes the default arm of group a", "",
            "total = construction + run; s/iter = run / iterations; sections = the 4 largest exclusive section times (s, median).", ""]
    mat = {}
    for r in ok:
        if r["tool"] == "molscf" and r["case_conv"] == "default" and r["case_opts"] == "" and r["group"] in ("a", "b"):
            mat.setdefault((r["case_mol"], r["case_basis"], r["case_method"] + "-" + r["case_jk"], int(r["case_threads"])), []).append(r)
    rows = []
    for k in sorted(mat):
        rs = mat[k]
        rows.append([f"{k[0]} {k[1]} {k[2]}", k[3], rs[0]["nbf"], ci(boot([val(r, "total") for r in rs]), 2), f"{statistics.median([val(r, 'it') for r in rs]):.0f}",
                     f"{statistics.median([val(r, 'spi') for r in rs]):.3f}", f"{statistics.median([f(r['peak_ws_mb']) for r in rs]) / 1024:.2f}", top_sections(rs)])
    out += md_table(["case", "threads", "nbf", "total s", "iterations", "s/iter", "peak GB", "sections (s)"], rows) + [""]

    # d: options
    out += ["## d. effect of options (interleaved A/B, 24 threads); first arm of each block is the reference, ratio = arm / reference", ""]
    rows = []
    for b in sorted({r["block"] for r in ok if r["group"] == "d"}):
        arms = {}
        for r in ok:
            if r["block"] == b:
                arms.setdefault(int(r["ord"]), []).append(r)
        ref = arms[min(arms)]
        for o in sorted(arms):
            rs = arms[o]
            rows.append([b[2:], rs[0]["arm"], ci(boot([val(r, "total") for r in rs]), 2), f"{statistics.median([val(r, 'it') for r in rs]):.0f}",
                         "(reference)" if o == min(arms) else rat(boot(paired(rs, ref, "total"))),
                         "(reference)" if o == min(arms) else rat(boot(paired(rs, ref, "spi"))),
                         f"{statistics.median([f(r['peak_ws_mb']) for r in rs]) / 1024:.2f}", f"{statistics.median([f(r['energy']) for r in rs]):.8f}"])
    out += md_table(["block", "arm", "total s", "iterations", "total ratio", "s/iter ratio", "peak GB", "energy (median)"], rows) + [""]

    # e: size scaling
    out += ["## e. size scaling (polyglycines, 24 threads)", "",
            "exponent = slope of log(quantity) against log(nbf), fitted to the per-size medians; interval = bootstrap percentile resampling the runs within each size.", ""]
    for b in sorted({r["block"] for r in ok if r["group"] == "e"}):
        sizes = {}
        for r in ok:
            if r["block"] == b:
                sizes.setdefault(int(r["nbf"]), []).append(r)
        rows = [[s, sizes[s][0].get("natoms"), ci(boot([val(r, "total") for r in sizes[s]]), 1), f"{statistics.median([val(r, 'it') for r in sizes[s]]):.0f}",
                 ci(boot([val(r, "spi") for r in sizes[s]]), 2), f"{statistics.median([f(r['peak_ws_mb']) for r in sizes[s]]) / 1024:.1f}"] for s in sorted(sizes)]
        out += [f"**{b[2:]}**", ""] + md_table(["nbf", "atoms", "total s", "iterations", "s/iter", "peak GB"], rows)
        for name, fn in (("total", lambda r: val(r, "total")), ("s/iter", lambda r: val(r, "spi")), ("peak memory", lambda r: f(r["peak_ws_mb"]))):
            sl = fit_slope([(s, [fn(r) for r in sizes[s]]) for s in sorted(sizes)])
            out.append(f"\nexponent of {name} vs nbf: " + (f"{sl[0]:.2f} [{sl[1]:.2f}, {sl[2]:.2f}] ({sl[3]} sizes)" if sl[3] >= 3 else "needs 3 sizes"))
        out.append("")

    # dropped
    out += ["## Dropped, skipped, failed and timed-out cases", ""]
    bad = [r for r in allrows if r.get("drop_reason") or r.get("status") not in ("ok", None, "")]
    out += md_table(["case", "arm", "round", "status", "reason", "output tail"],
                    [[r.get("item", "")[:70], r.get("arm"), r.get("round"), r.get("status"), r.get("drop_reason", ""), r.get("error_tail", "")[:160]] for r in bad]) if bad else ["none"]
    out.append("")
    text = "\n".join(out)
    print(text)
    mdp = Path(path).with_name(Path(path).stem + ("_summary_nowarmup.md" if no_warmup else "_summary.md"))
    mdp.write_text(text, encoding="utf-8")
    print("\nwrote", mdp)


def main():
    global BENCH
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["baseline", "scaling", "occ", "indicative"])
    ap.add_argument("--table", choices=["full", "overnight", "smoke"], help="full: baseline + scaling + occ; overnight: groups a-e, see bench\\README.md; "
                    "smoke: tiny water/sto-3g test of the overnight machinery")
    ap.add_argument("--tag", default="run")
    ap.add_argument("--repeats", type=int, default=5)
    ap.add_argument("--only", default="")
    ap.add_argument("--list", action="store_true", help="print the case labels and exit (runs nothing)")
    ap.add_argument("--dry", action="store_true", help="print what would run; overnight: plan and time budget")
    ap.add_argument("--summary")
    ap.add_argument("--no-warmup", action="store_true", help="summary without the first run of every case")
    ap.add_argument("--hotspots", help="CSV file: share of the time by gtoint / mkl / libxc / ours")
    ap.add_argument("--bench-exe", help="molscf_bench.exe to use instead of build\\win-clang-release\\molscf_bench.exe")
    # overnight table
    ap.add_argument("--resume", action="store_true", help="overnight: continue the newest <date>_<tag>.csv, skipping (case, round) pairs already in it")
    ap.add_argument("--start-at", help="overnight: HH:MM local (default 01:30; a time already passed today means tomorrow), or 'now'")
    ap.add_argument("--stop-at", default="06:25", help="overnight: no new run after HH:MM (default 06:25)")
    ap.add_argument("--end-by", default="06:30", help="overnight: no run is started whose estimated end passes HH:MM (default 06:30)")
    ap.add_argument("--allow-early", action="store_true", help="overnight: start as soon as the lock is absent (never before 21:15)")
    ap.add_argument("--budget-h", type=float, default=4.75, help="overnight: hours of runs the plan should fit (--dry check)")
    ap.add_argument("--max-reps", type=int, help="cap on repeats per case (tests)")
    ap.add_argument("--lock-file", default=str(LOCK), help=argparse.SUPPRESS)
    ap.add_argument("--grace-s", type=int, default=600, help=argparse.SUPPRESS)   # wait this long for a lock after the start time
    ap.add_argument("--poll-s", type=float, default=30.0, help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.bench_exe:
        BENCH = Path(a.bench_exe)
    RESULTS.mkdir(parents=True, exist_ok=True)
    if a.hotspots:
        return hotspots(Path(a.hotspots))
    if a.summary:
        p = Path(a.summary)
        with open(p, newline="") as fh:
            cols = csv.DictReader(fh).fieldnames or []
        if "item" in cols:
            return summarize_overnight(p, a.no_warmup)
        summarize(p)
        o = p.with_name(p.stem + "_occ.csv")
        if o.exists():
            summarize_occ(p, o)
        return
    if a.list:   # prints only, never runs anything
        if a.table in ("overnight", "smoke"):
            for b in (plan_smoke() if a.table == "smoke" else build_plan(a.only))["blocks"]:
                for i in b["items"]:
                    print(i["group"], i["block"], i["arm"], i["id"])
        elif a.table == "full" or a.suite == "occ":
            for c in (suite_baseline() + suite_scaling() if a.table == "full" else []) + [case(f"{m}/def2-svp/{meth}/t{t}", MOLS[m], "def2-svp", meth, "ri", t)
                                                                                         for t in (8, 24) for m, meth in OCC_CASES]:
                if a.only in c["label"]:
                    print(c["label"])
        else:
            for c in {"baseline": suite_baseline, "scaling": suite_scaling, "indicative": suite_indicative}.get(a.suite, lambda: [])():
                if a.only in c["label"]:
                    print(c["label"])
        return
    if a.table in ("overnight", "smoke"):
        return overnight(a)
    if not BENCH.exists():
        sys.exit(f"build molscf_bench first: {BENCH}")
    if a.table == "full":
        run_suite(suite_baseline(), a.repeats, a.tag + "_baseline", a.dry)
        run_suite(suite_scaling(), a.repeats, a.tag + "_scaling", a.dry)
        return suite_occ(a.repeats, a.tag + "_occ", a.dry, a.only)
    if a.suite == "occ":
        return suite_occ(a.repeats, a.tag, a.dry, a.only)
    cases = {"baseline": suite_baseline, "scaling": suite_scaling, "indicative": suite_indicative}.get(a.suite, lambda: [])()
    cases = [c for c in cases if a.only in c["label"]]
    run_suite(cases, a.repeats, a.tag, a.dry)


if __name__ == "__main__":
    main()
