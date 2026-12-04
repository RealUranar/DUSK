"""Largest |difference| and largest |difference|/tolerance per (case group, quantity) from results.md."""
import re
from pathlib import Path

g = {}
for ln in (Path(__file__).resolve().parent / "results.md").read_text().splitlines():
    if not ln.startswith("| ") or ln.startswith(("| case", "| run")):
        continue
    t = [x.strip() for x in ln.strip("|").split("|")]
    if len(t) < 7:
        continue
    case, qty, diff, tol = t[0], t[1], t[-3], t[-2]
    grp = case.split()[0] if " " in case else case.split("_")[0]
    q = re.split(r"[ (]", qty)[0] if not qty.startswith(("dipole", "field")) else qty.split()[0]
    try:
        d, tv = abs(float(diff)), float(tol.split()[0])
    except ValueError:
        continue
    k = (grp, q)
    n, md, mr = g.get(k, (0, 0.0, 0.0))
    g[k] = (n + 1, max(md, d), max(mr, d / tv))
for (grp, q), (n, md, mr) in sorted(g.items()):
    print(f"{grp:22s} {q:12s} n={n:2d} max|diff|={md:.1e} max diff/tol={mr:.2f}")
