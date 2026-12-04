"""Why did pyscf's stability loop not break the H2 (2.0 A) UHF symmetry? Print what stability() returns."""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ref_pyscf as R  # noqa: E402

wd = Path(sys.argv[1])
c = next(x for x in json.loads((wd / "cases.json").read_text()) if x["id"] == "st_h2_bs")
mol = R.make_mol(c, wd)
mf = R.make_mf(mol, c, wd)
mf.verbose = 4
from pyscf import scf
rhf = scf.RHF(mol); rhf.conv_tol = 1e-12; rhf.kernel()
dm = rhf.make_rdm1()
mf.kernel(np.array([dm / 2, dm / 2]))
res = mf.stability(return_status=True)
print("stability returned", len(res), [type(x) for x in res], res[2:])
print("lowest pyscf-convention hessian (DUSK conv):", R.hess_lowest(mf))
mo = res[0]
mf.kernel(mf.make_rdm1(mo, mf.mo_occ))
print("after following:", mf.e_tot, mf.spin_square()[0])
