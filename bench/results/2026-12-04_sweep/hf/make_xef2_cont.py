"""Continuity probe: XeF2 (def2-TZVP from DUSK's file, DUSK's ECP) with one F moved by d = +-0.01, +-0.02 A along the axis.
Writes geom/xef2_d*.xyz and cases_probe2.json; E(0) is then extrapolated from the symmetric averages."""
import json, os
here = os.path.dirname(os.path.abspath(__file__))
cases = []
for d in (-0.02, -0.01, 0.01, 0.02):
    g = f"xef2_d{d:+.2f}"
    open(os.path.join(here, "geom", g + ".xyz"), "w").write(f"3\n{g}\nXe 0 0 0\nF 0 0 1.977\nF 0 0 {-1.977 + d:.6f}\n")
    cases.append(dict(id=f"x_d{d:+.2f}", geom=g, basis="xp_full", ref="rhf", charge=0, mult=1, jk="auto", orca=False))
json.dump(cases, open(os.path.join(here, "cases_probe2.json"), "w"), indent=1)
