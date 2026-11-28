# Table for bench/cluster_time.sbatch:  python3 cluster_summary.py time-<job>.csv
# SCF time is the column wall_run; every mean comes with the half-width of its 95 % t-interval and n.
import csv, os, statistics, sys

T95 = [0, 12.71, 4.30, 3.18, 2.78, 2.57, 2.45, 2.36, 2.31, 2.26, 2.23, 2.20, 2.18]  # by degrees of freedom


def ci(xs):
    m = statistics.fmean(xs)
    return m, (T95[len(xs) - 1] * statistics.stdev(xs) / len(xs) ** 0.5 if len(xs) > 1 else float("nan"))


def pm(xs, unit="s"):
    m, h = ci(xs)
    return f"{m:.2f} +- {h:.2f} {unit}"


rows, failed = [], 0
for r in csv.DictReader(open(sys.argv[1], newline="")):
    if r["part"] == "warm":
        continue
    try:
        r["wall_run"], r["case"] = float(r["wall_run"]), (os.path.basename(r["xyz"])[:-4], r["method"], int(r["threads"]))
        rows.append(r)
    except (TypeError, ValueError, KeyError):
        failed += 1
print(f"runs {len(rows)}, failed or unreadable {failed}, not converged {sum(r['converged'] != '1' for r in rows)}")

print("\nA/B at 24 threads (B - A paired by round; a difference smaller than its interval is no difference)")
print("molecule method | n | A | B | B - A | B - A in % of A | iterations A / B | max |E_B - E_A|")
ab = [r for r in rows if r["part"] == "ab"]
for case in sorted({r["case"] for r in ab}):
    arm = {a: {r["round"]: r for r in ab if r["case"] == case and r["arm"] == a} for a in "AB"}
    rounds = sorted(set(arm["A"]) & set(arm["B"]))
    if len(rounds) < 2:
        continue
    a, b = [arm["A"][k] for k in rounds], [arm["B"][k] for k in rounds]
    ta, tb = [r["wall_run"] for r in a], [r["wall_run"] for r in b]
    d = [y - x for x, y in zip(ta, tb)]
    its = lambda rs: "-".join(sorted({r["iterations"] for r in rs}, key=int))
    de = max(abs(float(y["energy"]) - float(x["energy"])) for x, y in zip(a, b))
    print(f"{case[0]} {case[1]} | {len(rounds)} | {pm(ta)} | {pm(tb)} | {pm(d)} | {pm([100 * v / statistics.fmean(ta) for v in d], '%')}"
          f" | {its(a)} / {its(b)} | {de:.1e}")

print("\nThread scaling of A (speed-up = mean at 1 thread / mean; sections are means in s)")
print("molecule method threads | n | SCF time | speed-up | i_jk_build | i_xc | t_fock_diag | iterations")
sc = [r for r in rows if r["part"] == "scale"]
for case in sorted({r["case"] for r in sc}):
    rs = [r for r in sc if r["case"] == case]
    one = [r["wall_run"] for r in sc if r["case"] == (case[0], case[1], 1)]
    t = [r["wall_run"] for r in rs]
    sec = " | ".join(f"{statistics.fmean(float(r[k]) for r in rs):.2f}" for k in ("i_jk_build", "i_xc", "t_fock_diag"))
    up = f"{statistics.fmean(one) / statistics.fmean(t):.2f}" if one else "-"
    print(f"{case[0]} {case[1]} {case[2]} | {len(t)} | {pm(t)} | {up} | {sec} | {'-'.join(sorted({r['iterations'] for r in rs}, key=int))}")
