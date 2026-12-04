"""Does pyscf see the same non-smooth HSE06 energy? Central differences of the water HSE06 energy along O z
(h = 1e-3, 5e-4 bohr) against pyscf's analytic gradient with grid_response=True; same for HJS-PBE as a control."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
from pyscf import dft, gto, lib  # noqa: E402

import pyscf_ref  # noqa: E402

lib.num_threads(4)
lines = (HERE / "geom" / "water.xyz").read_text().splitlines()
atoms = [(t[0], [float(x) for x in t[1:4]]) for t in (s.split() for s in lines[2:5])]


def mf_at(dz, xc):
    at = [(s, list(x)) for s, x in atoms]
    at[0][1][2] += dz
    mol = gto.M(atom=at, unit="Bohr", basis={s: pyscf_ref.gbs("def2-svp", s) for s in ("O", "H")}, verbose=0)
    mf = dft.RKS(mol)
    mf.xc = xc
    mf.grids.atom_grid, mf.grids.prune, mf.small_rho_cutoff = (300, 1454), None, 0
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol = 1e-12, 1e-9, 1e-14
    mf.kernel()
    return mf


for xc in ("HYB_GGA_XC_HSE06", "HYB_GGA_XC_HJS_PBE"):
    m0 = mf_at(0.0, xc)
    g = m0.nuc_grad_method()
    g.grid_response = True
    an = g.kernel()[0, 2]
    fd = [(mf_at(h, xc).e_tot - mf_at(-h, xc).e_tot) / (2 * h) for h in (1e-3, 5e-4)]
    rich = (4 * fd[1] - fd[0]) / 3
    print(f"pyscf {xc}: analytic {an:.10f} fd(1e-3)-an {fd[0]-an:.2e} fd(5e-4)-an {fd[1]-an:.2e} rich-an {rich-an:.2e}", flush=True)
