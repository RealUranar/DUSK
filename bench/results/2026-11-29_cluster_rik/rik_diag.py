# Which K path ran: mean seconds per arm of the sections that tell in-core, direct RI-K and exact K apart.
import csv, statistics, sys

cols = ["wall_run", "i_jk_build", "t_ri_btensor", "t_ri_btensor_direct", "t_ri_k_dgemm", "t_ri_k_dsyrk", "t_exact_k", "t_ri_fit_coulomb"]
rows = [r for r in csv.DictReader(open(sys.argv[1], newline="")) if r["part"] == "ab"]
cols = [c for c in cols if rows and c in rows[0]]
print("arm | n | " + " | ".join(cols))
for arm in "AB":
    rs = [r for r in rows if r["arm"] == arm]
    try:
        print(f"{arm} | {len(rs)} | " + " | ".join(f"{statistics.fmean(float(r[c]) for r in rs):.2f}" for c in cols))
    except (ValueError, TypeError, statistics.StatisticsError) as e:
        print(f"{arm} | {len(rs)} | unreadable: {e}")
