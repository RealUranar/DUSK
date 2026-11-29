# Which sections differ between the arms: per case, the mean seconds of A and B for every timing column whose
# means differ by more than 0.05 s.  python3 sections.py time-<job>-<part>.csv
import csv, os, statistics, sys

rows = [r for r in csv.DictReader(open(sys.argv[1], newline="")) if r["part"] == "ab"]
cols = [c for c in (rows[0] if rows else {}) if c and c[:2] in ("t_", "i_")]
print("molecule method | section | A | B | B - A   (means in s; only sections that differ by more than 0.05 s)")
for case in sorted({(r["xyz"], r["method"]) for r in rows}):
    for c in cols:
        try:
            a, b = (statistics.fmean(float(r[c]) for r in rows if (r["xyz"], r["method"]) == case and r["arm"] == arm) for arm in "AB")
        except (TypeError, ValueError, statistics.StatisticsError):
            continue
        if abs(b - a) > 0.05:
            print(f"{os.path.basename(case[0])[:-4]} {case[1]} | {c} | {a:.2f} | {b:.2f} | {b - a:+.2f}")
