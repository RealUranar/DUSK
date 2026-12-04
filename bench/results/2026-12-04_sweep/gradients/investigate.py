"""Finite-difference failures: rerun one coordinate with variant settings. Usage: python investigate.py <case> <atom> <xyz 0-2> key=value...
Prints the analytic component and the central / Richardson differences; files in investigate/<case>_<tag>/."""
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

import cases
from run_dusk import EXE, HERE, STEPS, read_xyz, write_xyz

cid, a, k, extra = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4:]
c = next(c for c in cases.CASES if c["id"] == cid)
tag = "_".join(e.replace("=", "") for e in extra) or "base"
d = HERE / "investigate" / f"{cid}_{tag}"
d.mkdir(parents=True, exist_ok=True)
atoms = read_xyz(HERE / "geom" / f"{c['mol']}.xyz")
jobs = [("0", 0.0, True)] + [(f"{s:+d}_{h:g}", s * h, False) for h in STEPS for s in (1, -1)]


def run(j):
    name, dx, grad = j
    disp = [(s, list(x)) for s, x in atoms]
    disp[a][1][k] += dx
    write_xyz(d / f"{name}.xyz", disp)
    out = d / f"{name}.json"
    subprocess.run([str(EXE), str(HERE / "in" / f"{cid}.inp"), f"xyz={d / f'{name}.xyz'}", f"gradient={str(grad).lower()}",
                    *extra, f"out={out}"], capture_output=True)
    return json.loads(out.read_text())


with ThreadPoolExecutor(4) as ex:
    r = dict(zip([j[0] for j in jobs], ex.map(run, jobs)))
E = {n: v["scf"]["energy"] for n, v in r.items()}
g = r["0"]["gradient"][a][k]
fd = [(E[f"+1_{h:g}"] - E[f"-1_{h:g}"]) / (2 * h) for h in STEPS]
rich = (4 * fd[1] - fd[0]) / 3
print(f"{cid} atom {a} {'xyz'[k]} {' '.join(extra)}: analytic {g:.10f}  fd(1e-3)-an {fd[0]-g:.2e}  fd(5e-4)-an {fd[1]-g:.2e}  rich-an {rich-g:.2e}")
