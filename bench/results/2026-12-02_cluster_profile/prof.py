import os, random, subprocess, statistics, sys, shutil
T = os.path.expanduser("~/source/dusk-linux/dusk-bench-530aece")
BIN, GEOM = T + "/build/linux/", T + "/bench/geom/"
OUT = os.getcwd() + "/results"
os.makedirs(OUT, exist_ok=True)
HEADER = subprocess.run([BIN + "dusk_bench", "--header"], capture_output=True, text=True).stdout.strip().split(",")
AUX = "def2-universal-jkfit"
def case(name, mol, bas, meth, jk, t):
    return (name, [BIN + "dusk_bench", GEOM + mol + ".xyz", bas, meth, jk, AUX if jk == "ri" else "-", str(t), "3", "1", "default", "100000"], t)
C = [case("1 sucrose SVP HF direct t23", "sucrose", "def2-svp", "hf", "direct", 23),
     case("2 sucrose SVP HF RI t23", "sucrose", "def2-svp", "hf", "ri", 23),
     case("3 sucrose SVP HF stored t23", "sucrose", "def2-svp", "hf", "stored", 23),
     case("4a alanine TZVP r2SCAN RI t23", "alanine", "def2-tzvp", "r2scan", "ri", 23),
     case("4b alanine TZVP PBE RI t23", "alanine", "def2-tzvp", "pbe", "ri", 23),
     case("4c sucrose TZVP r2SCAN RI t23", "sucrose", "def2-tzvp", "r2scan", "ri", 23),
     case("5a sucrose SVP HF direct t1", "sucrose", "def2-svp", "hf", "direct", 1),
     case("5b sucrose SVP HF direct t8", "sucrose", "def2-svp", "hf", "direct", 8)]
def env(t):
    return dict(os.environ, OMP_NUM_THREADS=str(t), MKL_NUM_THREADS=str(t), OMP_PLACES="cores", OMP_PROC_BIND="close")
# perf first (short), if present
if shutil.which("perf"):
    for nm, i in (("perf_case1", 0), ("perf_case4a", 3)):
        n, argv, t = C[i]
        subprocess.run(["perf", "record", "-g", "-o", f"{OUT}/{nm}.data", "--"] + argv, env=env(t), capture_output=True)
        for k, s in (("self", ["--no-children", "--sort", "dso,symbol"]), ("dso", ["--no-children", "--sort", "dso"])):
            r = subprocess.run(["perf", "report", "-i", f"{OUT}/{nm}.data", "--stdio", "-g", "none", "--percent-limit", "0.3"] + s, capture_output=True, text=True)
            open(f"{OUT}/{nm}_{k}.txt", "w").write(r.stdout)
else:
    open(OUT + "/NO_PERF", "w").write("perf not found on " + os.uname().nodename + "\n")
rf = open(OUT + "/raw.csv", "a")
rf.write("# " + ",".join(HEADER) + "\n")
runs = {n: [] for n, _, _ in C}
for rep in range(3):
    order = C[:]
    random.Random(rep).shuffle(order)
    for n, argv, t in order:
        r = subprocess.run(argv, env=env(t), capture_output=True, text=True, timeout=1800)
        last = (r.stdout.strip().splitlines() or [""])[-1]
        rf.write(f"{n}|{rep}|rc={r.returncode}|{last}\n")
        rf.flush()
        if r.returncode == 0 and last:
            runs[n].append(dict(zip(HEADER, last.split(","))))
def f(d, k):
    return float(d[k]) if d.get(k, "") not in ("", None) else 0.0
L = ["# DUSK per-phase SCF time, main c86917d, BITE 78931c4, node " + os.uname().nodename + "\n",
     "Phase = exclusive seconds (t_*), % of wall_run. Inclusive/cpu entries listed separately. n=3 per case (interleaved).\n"]
skip = {"t_untimed"}
for n, _, _ in C:
    rs = runs[n]
    if not rs:
        L.append(f"## {n}\nFAILED, see raw.csv\n"); continue
    w = [f(d, "wall_run") for d in rs]
    L.append(f"## {n}: wall_run mean {statistics.fmean(w):.2f} s (min {min(w):.2f}, max {max(w):.2f}), iterations {','.join(d['iterations'] for d in rs)}, nbf {rs[0]['nbf']}, naux {rs[0]['naux']}, npts {rs[0]['npts']}, converged {','.join(d['converged'] for d in rs)}")
    m = statistics.fmean(w)
    for k in HEADER:
        if k.startswith(("t_", "i_", "c_")) and k not in skip:
            v = statistics.fmean([f(d, k) for d in rs])
            if v > 0.005 * m:
                L.append(f"  {k:24s} {v:9.3f} s {100 * v / m:6.1f} %" + ("  [inclusive]" if k.startswith("i_") else "  [cpu-s summed over threads]" if k.startswith("c_") else ""))
    L.append(f"  {'t_untimed':24s} {statistics.fmean([f(d, 't_untimed') for d in rs]):9.3f} s")
os.makedirs(OUT, exist_ok=True)
open(OUT + "/profile.md", "w").write("\n".join(L) + "\n")
open(OUT + "/DONE", "w").write("done\n")
