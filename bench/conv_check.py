# Convergence check for the overnight benchmark: are the timing intervals tight enough that more runs gain nothing?
# python -I conv_check.py <results dir>   -> prints a short table and one line "VERDICT: converged|not yet|pass 1 running"
import csv, glob, os, random, statistics, sys

res = sys.argv[1]
rows = []
for f in sorted(glob.glob(os.path.join(res, "*_overnight*.csv"))):
    with open(f, newline="", encoding="utf-8") as fh:
        rows += [r for r in csv.DictReader(fh)]
logs = sorted(glob.glob(os.path.join(res, "*_overnight.log")))
pass1_done = any(" run ended: " in line for f in logs for line in open(f, encoding="utf-8"))  # not the lock note

def metric(r):
    for k in ("occ_scf_s",) if r["tool"] == "occ" else ("wall_run", "proc_wall_s"):
        try:
            return float(r[k])
        except (ValueError, KeyError):
            pass
    return None

items = {}
for r in rows:
    if r.get("status") != "ok":
        continue
    v = metric(r)
    if v and v > 0:
        items.setdefault((r["group"], r["item"]), []).append((r.get("warmup") == "1", v))

rng = random.Random(1)
def halfwidth(xs):
    m = statistics.median(xs)
    bs = sorted(statistics.median([xs[rng.randrange(len(xs))] for _ in xs]) for _ in range(1000))
    return (bs[974] - bs[24]) / 2 / m

per_group = {}
for (g, item), vals in items.items():
    xs = [v for w, v in vals if not w] if len(vals) >= 4 else [v for _, v in vals]
    per_group.setdefault(g, []).append((len(xs), halfwidth(xs) if len(xs) >= 3 else None))

print(f"rows {len(rows)}  items {len(items)}  pass 1 finished: {pass1_done}  last: {rows[-1]['timestamp'] if rows else '-'}  {rows[-1]['block'] if rows else ''}")
print("group items n>=3  median_hw  max_hw  share_hw<=3%")
all_hw = []
for g in sorted(per_group):
    hw = [h for n, h in per_group[g] if h is not None]
    all_hw += hw
    if hw:
        print(f"{g:5s} {len(per_group[g]):5d} {len(hw):4d}  {statistics.median(hw)*100:7.2f}%  {max(hw)*100:6.2f}%  {sum(h <= 0.03 for h in hw)/len(hw)*100:6.0f}%")
    else:
        print(f"{g:5s} {len(per_group[g]):5d}    0")
a_hw = [h for n, h in per_group.get("a", []) if h is not None]
ok = bool(all_hw) and sum(h <= 0.03 for h in all_hw) / len(all_hw) >= 0.9 and a_hw and statistics.median(a_hw) <= 0.02
print("VERDICT:", "pass 1 running" if not pass1_done else "converged" if ok else "not yet")
