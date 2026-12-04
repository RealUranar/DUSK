"""pyscf reference for one case of cases.py: python -I run_pyscf.py <case id> <threads> -> pyscf_<id>.json"""
import json, sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import cases as C

cid, threads = sys.argv[1], int(sys.argv[2])
case = {c[0]: c for c in C.cases()}[cid]
_, molname, xc, _ = case
from pyscf import gto, scf, dft, lib
lib.num_threads(threads)
xyz, charge, mult, ref = C.MOL[molname]
atoms = [(s, tuple(x * C.BOHR_PER_ANGSTROM for x in p)) for s, p in C.read_xyz(xyz)]
mol = gto.M(atom=atoms, unit="Bohr", basis="def2-svp", charge=charge, spin=mult - 1, cart=False, verbose=0)
t0 = time.time()
if xc == "hf":
    mf = (scf.RHF if ref == "rhf" else scf.UHF)(mol)
else:
    mf = (dft.RKS if ref == "rhf" else dft.UKS)(mol)
    mf.xc = C.XC[xc][1].upper()
    mf.grids.atom_grid, mf.grids.prune, mf.small_rho_cutoff = (300, 1454), None, 0
    if xc in C.VV10:
        mf.nlcgrids.atom_grid, mf.nlcgrids.prune = (75, 302), None
mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-11, float(sys.argv[3]) if len(sys.argv) > 3 else 1e-7, 1e-14, 200
e = mf.kernel()
out = {"id": cid, "converged": bool(mf.converged), "energy": float(e), "time": time.time() - t0}
if xc != "hf":
    ni = mf._numint
    out["xc_string"] = mf.xc
    out["hyb"] = [float(x) for x in ni.rsh_and_hybrid_coeff(mf.xc, mol.spin)]  # omega, alpha, hyb
    out["nlc"] = bool(ni.libxc.is_nlc(mf.xc))
    out["ngrid"] = int(mf.grids.weights.size)
eps = mf.mo_energy if ref == "rhf" else mf.mo_energy[0]
out["homo"] = float(eps[mol.nelec[0] - 1])
out["dipole"] = [float(x) for x in mf.dip_moment(unit="AU", verbose=0)]
if ref == "uhf":
    out["s2"] = float(mf.spin_square()[0])
from pyscf.dft import libxc
out["libxc"] = libxc.libxc_version() if callable(getattr(libxc, "libxc_version", None)) else ""
json.dump(out, open(f"pyscf_{cid}.json", "w"), indent=1)
print(cid, out["converged"], out["energy"], round(out["time"], 1))
