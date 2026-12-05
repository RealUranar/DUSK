"""Markdown table from ab_env CSVs: python -I table.py <exe> quant1,quant2 file.csv...
Per case: median A, median B (s) and the paired B/A ratio with its 95 % t-interval per quantity; max |dE|."""
import csv, math, statistics, subprocess, sys
exe, quant, files = sys.argv[1], sys.argv[2].split(","), sys.argv[3:]
hdr = subprocess.check_output([exe, "--header"], text=True).strip().split(",")
T95 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262}
res = {}
for f in files:
    for r in csv.reader(open(f)):
        if r and r[0].isdigit():
            res.setdefault(r[1], {}).setdefault(r[2], {})[int(r[0])] = dict(zip(hdr, r[3:]))
print("| case | n | " + " | ".join(f"{q} A / B (s) | B/A [95 %]" for q in quant) + " | max abs dE (Eh) |")
print("|---|---|" + "---|---|" * len(quant) + "---|")
for case, arms in res.items():
    A, B = arms.get("A", {}), arms.get("B", {})
    rounds = sorted(set(A) & set(B))
    if not rounds:
        continue
    cells = []
    for q in quant:
        a = [float(A[k][q]) for k in rounds]
        b = [float(B[k][q]) for k in rounds]
        lr = [math.log(y / x) for x, y in zip(a, b) if x > 0 and y > 0]
        if len(lr) > 1:
            m = statistics.mean(lr); h = T95.get(len(lr) - 1, 2.0) * statistics.stdev(lr) / math.sqrt(len(lr))
            ci = f"{math.exp(m):.2f} [{math.exp(m - h):.2f}, {math.exp(m + h):.2f}]"
        else:
            ci = "-"
        cells.append(f"{statistics.median(a):.3f} / {statistics.median(b):.3f} | {ci}")
    de = max(abs(float(A[k]["energy"]) - float(B[k]["energy"])) for k in rounds) if rounds else float("nan")
    print(f"| {case.replace(':', ' ')} | {len(rounds)} | " + " | ".join(cells) + f" | {de:.1e} |")
