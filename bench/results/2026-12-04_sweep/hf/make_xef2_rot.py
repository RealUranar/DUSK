"""Rotation-invariance probe: XeF2 (xp_full basis/ECP) in two generic orientations. Writes geom/xef2_rot*.xyz, cases_probe3.json"""
import json, os
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(7)
cases = []
for k in range(2):
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    xyz = np.array([[0, 0, 0], [0, 0, 1.977], [0, 0, -1.977]]) @ q.T + np.array([0.3, -0.2, 0.1])
    g = f"xef2_rot{k}"
    open(os.path.join(here, "geom", g + ".xyz"), "w").write(
        f"3\n{g}\n" + "".join(f"{s} {x:.12f} {y:.12f} {z:.12f}\n" for s, (x, y, z) in zip(["Xe", "F", "F"], xyz)))
    cases.append(dict(id=f"x_rot{k}", geom=g, basis="xp_full", ref="rhf", charge=0, mult=1, jk="auto", orca=False))
json.dump(cases, open(os.path.join(here, "cases_probe3.json"), "w"), indent=1)
