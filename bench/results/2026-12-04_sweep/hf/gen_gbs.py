"""Write Gaussian-94 basis files from pyscf's built-in data for the bases DUSK does not ship.
Usage: python gen_gbs.py <outdir>"""
import sys, os
from pyscf import gto

ELEMENTS = ["H", "C", "N", "O", "F"]
NAMES = {"6-31gs": "6-31g*", "def2-qzvp": "def2-qzvp", "aug-cc-pvdz": "aug-cc-pvdz"}
L = "SPDFGHI"
out = sys.argv[1]
os.makedirs(out, exist_ok=True)
for fname, pname in NAMES.items():
    lines = [f"! {fname}: written from pyscf {__import__('pyscf').__version__} built-in '{pname}' by gen_gbs.py", ""]
    for el in ELEMENTS:
        lines.append(f"{el}     0")
        for sh in gto.basis.load(pname, el):
            l = sh[0]
            prims = sh[1:]
            if isinstance(prims[0], (int, float)):  # kappa entry (relativistic); not expected here
                prims = prims[1:]
            ncol = len(prims[0]) - 1
            for k in range(ncol):
                pk = [(p[0], p[1 + k]) for p in prims if p[1 + k] != 0.0]
                lines.append(f"{L[l]}   {len(pk)}   1.00")
                lines += [f"   {e:.12E}   {cf:.12E}" for e, cf in pk]
        lines.append("****")
    with open(os.path.join(out, fname + ".gbs"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("wrote", fname)
