"""Interleaved A/B with env arms: python -I ab_env.py rounds out.csv quant1,quant2 arm... -- case...
arm = name=exe[@VAR=val[@VAR2=val]] ; case = mol:basis:method:threads. Prints median, 95% t-interval, paired log-ratio vs first arm."""
import csv, math, os, statistics, subprocess, sys
from pathlib import Path
GEOM = Path(r"D:\Claude_SCF\.claude\worktrees\wf_f162c70f-cd4-3\bench\geom")
T95 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262}
rounds, out, quant = int(sys.argv[1]), sys.argv[2], sys.argv[3].split(",")
k = sys.argv.index("--")
arms, cases = [], sys.argv[k + 1:]
for a in sys.argv[4:k]:
    name, rest = a.split("=", 1)
    exe, *envs = rest.split("@")
    arms.append((name, exe, dict(e.split("=", 1) for e in envs)))
hdr = subprocess.check_output([arms[0][1], "--header"], text=True).strip().split(",")
res = {}  # (case, arm) -> list of dicts by round
for r in range(rounds):
    for c in cases:
        mol, bas, meth, th = c.split(":")
        order = arms[r % len(arms):] + arms[:r % len(arms)]
        for name, exe, env in order:
            e = dict(os.environ, **env)
            line = subprocess.check_output([exe, str(GEOM / f"{mol}.xyz"), bas, meth, "ri", "def2-universal-jkfit", th, "3", "1"], text=True, env=e).strip().splitlines()[-1]
            d = dict(zip(hdr, line.split(",")))
            res.setdefault((c, name), []).append(d)
            with open(out, "a", newline="") as fh:
                csv.writer(fh).writerow([r, c, name] + line.split(","))
    print(f"round {r} done", flush=True)

def ci(xs):
    m = statistics.mean(xs)
    h = T95.get(len(xs) - 1, 2.0) * statistics.stdev(xs) / math.sqrt(len(xs)) if len(xs) > 1 else float("nan")
    return m, h
for c in cases:
    print(f"\n## {c}")
    for name, _, _ in arms:
        rs = res[(c, name)]
        cells = []
        for q in quant:
            xs = [float(d[q]) for d in rs]
            m, h = ci(xs)
            cells.append(f"{q} {statistics.median(xs):.4f} [{m-h:.4f},{m+h:.4f}]")
        print(f"  {name:10s} n={len(rs)} E={rs[0]['energy']} it={rs[0]['iterations']}  " + "  ".join(cells))
    base = arms[0][0]
    for name, _, _ in arms[1:]:
        cells = []
        for q in quant:
            lr = [math.log(float(b[q]) / float(a[q])) for a, b in zip(res[(c, base)], res[(c, name)]) if float(a[q]) > 0 and float(b[q]) > 0]
            if len(lr) < 2: continue
            m, h = ci(lr)
            cells.append(f"{q} {math.exp(m):.3f} [{math.exp(m-h):.3f},{math.exp(m+h):.3f}]")
        print(f"  {name}/{base}: " + "  ".join(cells))
