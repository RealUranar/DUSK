"""pyscf PBE RI-J energy of the first n waters of the water50 lattice on several atom grids (issue #17 grid study).
    python -I tools/scan_grid_water.py <n waters> <threads> <radial,angular> [<radial,angular> ...]
Uses run_pyscf of gen_pyscf_unverified_refs.py (same basis, fitting basis, conventions); prints one line per grid."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gen_pyscf_unverified_refs as g

n, threads = int(sys.argv[1]), int(sys.argv[2])
g.GEOM[f"water{n}"] = g.water50()[:3 * n]
for spec in sys.argv[3:]:
    grid = tuple(int(x) for x in spec.split(","))
    r = g.run_pyscf(g.C(f"w{n}", f"water{n}", "sto-3g", "pbe", ri=True, grid=grid), threads)
    print(n, grid, repr(r.get("pyscf_energy", r)), flush=True)
