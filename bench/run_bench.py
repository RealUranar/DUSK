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
        p = subprocess.Popen(cmd, cwd=cwd, env=env, stdin=subprocess.DEVNULL, stdout=so, stderr=subprocess.STDOUT)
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
    cmd = [str(BENCH), str(GEOM / (c["mol"] + ".xyz")), c["basis"], c["method"], c["jk"], c["aux"], str(c["threads"]),
           str(c["grid"]), "1", conv or c["conv"], str(MEM_MB)]
    r = run_process(cmd, out_path=str(out), timeout=c.get("timeout", TIMEOUT_S))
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
    shutil.copy(GEOM / xyz, cd / xyz)
    (cd / "case.toml").write_text(occ_toml(c, xyz))
    log = cd / "NoSpherA2_OCC.log"
    env = dict(os.environ, OCC_DATA_PATH=OCC_DATA)
    # a plain -occ run exits by itself; if the log shows "Driver: energy" and the process lingers (exit() hang), it is killed
    done = lambda: log.exists() and "Driver: energy" in log.read_text(errors="replace")
    r = run_process([str(OCC_EXE), "-occ", "case.toml"], cwd=str(cd), env=env, out_path=str(cd / "stdout.txt"), stop_when=done)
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["baseline", "scaling", "occ", "indicative"])
    ap.add_argument("--table", choices=["full"], help="baseline + scaling + occ in one command: <date>_<tag>_{baseline,scaling,occ}.csv")
    ap.add_argument("--tag", default="run")
    ap.add_argument("--repeats", type=int, default=5)
    ap.add_argument("--only", default="")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--summary")
    ap.add_argument("--hotspots", help="CSV file: share of the time by gtoint / mkl / libxc / ours")
    a = ap.parse_args()
    RESULTS.mkdir(parents=True, exist_ok=True)
    if a.hotspots:
        return hotspots(Path(a.hotspots))
    if a.summary:
        p = Path(a.summary)
        summarize(p)
        o = p.with_name(p.stem + "_occ.csv")
        if o.exists():
            summarize_occ(p, o)
        return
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
    if a.list:
        for c in cases:
            print(c["label"])
        return
    run_suite(cases, a.repeats, a.tag, a.dry)


if __name__ == "__main__":
    main()
