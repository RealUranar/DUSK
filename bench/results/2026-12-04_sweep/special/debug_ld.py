"""pyscf did not converge ld_w_svpd_1e2 (canonical orthogonalisation at 1e-2): show the last iterations, then try a
second-stage run from the last density with a smaller DIIS space and more cycles."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ref_pyscf as R  # noqa: E402

wd = Path(sys.argv[1])
for cid in sys.argv[2:]:
    c = next(x for x in json.loads((wd / "cases.json").read_text()) if x["id"] == cid)
    mol = R.make_mol(c, wd)
    mf = R.make_mf(mol, c, wd)
    mf.verbose = 4
    mf.max_cycle = 60
    mf.kernel()
    print(cid, "first", mf.converged, mf.e_tot, mf.mo_coeff.shape)
    dm = mf.make_rdm1()
    mf.max_cycle, mf.diis_space, mf.diis_start_cycle = 500, 6, 1
    mf.kernel(dm)
    print(cid, "second", mf.converged, repr(mf.e_tot))
    mf2 = R.make_mf(mol, c, wd)
    mf2.diis = False
    mf2.damp, mf2.max_cycle = 0.0, 1000
    mf2.level_shift = 0.5
    mf2.kernel(dm)
    print(cid, "level-shift 0.5 no DIIS", mf2.converged, repr(mf2.e_tot))
