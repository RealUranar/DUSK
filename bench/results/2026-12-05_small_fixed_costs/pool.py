"""Pooled paired B/A ratio per section over cases matching a filter: python -I pool.py <exe> file.csv q1,q2 [substr]"""
import csv, math, statistics, subprocess, sys
exe, path, quant = sys.argv[1], sys.argv[2], sys.argv[3].split(",")
filt = sys.argv[4] if len(sys.argv) > 4 else ""
hdr = subprocess.check_output([exe, "--header"], text=True).strip().split(",")
res = {}
for r in csv.reader(open(path)):
    if r and r[0].isdigit() and filt in r[1]:
        res.setdefault((r[1], int(r[0])), {})[r[2]] = dict(zip(hdr, r[3:]))
for q in quant:
    lr = [math.log(float(v["B"][q]) / float(v["A"][q])) for v in res.values()
          if "A" in v and "B" in v and float(v["A"][q]) > 0 and float(v["B"][q]) > 0]
    if len(lr) < 2:
        print(q, "n/a"); continue
    m, sd = statistics.mean(lr), statistics.stdev(lr)
    h = 1.96 * sd / math.sqrt(len(lr)) if len(lr) > 30 else 2.1 * sd / math.sqrt(len(lr))
    print(f"{q:14s} n={len(lr):3d} B/A {math.exp(m):.3f} [{math.exp(m-h):.3f}, {math.exp(m+h):.3f}]")
