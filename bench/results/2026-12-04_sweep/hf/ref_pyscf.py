"""pyscf reference for one case of cases.json.  Usage: python ref_pyscf.py <cases.json> <case id> <outdir>
Writes <outdir>/<id>.json. Needs geom/ and dusk_basis/ next to cases.json."""
import sys, os, json, time
import numpy as np
from pyscf import gto, scf, lib
from pyscf.gto.basis import parse_gaussian

cases_file, cid, outdir = sys.argv[1:4]
root = os.path.dirname(os.path.abspath(cases_file))
case = next(c for c in json.load(open(cases_file)) if c["id"] == cid)
PNAME = {"6-31gs": "6-31g*"}
BUNDLED = {"sto-3g", "def2-svp", "def2-tzvp", "cc-pvdz", "cc-pvtz"}
AUX = "def2-universal-jkfit"
LINDEP = case.get("lindep", 1e-7)  # DUSK's default linear_dependence

def load_gbs(path, el):
    """first basis block of element el in a Gaussian-94 file (ECP blocks come later and are skipped)"""
    rows = open(path).read().splitlines()
    i = next(k for k, r in enumerate(rows) if r.split()[:2] == [el, "0"])
    out, k = [], i + 1
    while rows[k].strip() != "****":
        t = rows[k].split()
        n = int(t[1])
        prims = [[float(x.replace("D", "E")) for x in rows[k + 1 + j].split()[:3]] for j in range(n)]
        if t[0].upper() == "SP":
            out.append([0] + [p[:2] for p in prims])
            out.append([1] + [[p[0], p[2]] for p in prims])
        else:
            out.append(["SPDFGHI".index(t[0].upper())] + [p[:2] for p in prims])
        k += n + 1
    return out

def read_xyz(name):
    with open(os.path.join(root, "geom", name + ".xyz")) as f:
        rows = f.read().split("\n")[2:]
    return [r.split()[:4] for r in rows if r.strip()]

atoms = read_xyz(case["geom"])
els = sorted({a[0] for a in atoms})
heavy = [e for e in els if gto.charge(e) > 36]

def make_mol(dusk_gbs):
    b = PNAME.get(case["basis"], case["basis"])
    if dusk_gbs:
        f = os.path.join(root, "dusk_basis", case["basis"] + ".gbs")
        b = {e: load_gbs(f, e) for e in els}
    ecp = {e: PNAME.get(case["basis"], case["basis"]) for e in heavy} if heavy else None
    return gto.M(atom=[[a[0], tuple(float(x) for x in a[1:])] for a in atoms], unit="Angstrom", basis=b, ecp=ecp,
                 charge=case["charge"], spin=case["mult"] - 1, cart=False, symmetry=False, max_memory=12000, verbose=0)

def make_mf(mol, ri, aux=AUX):
    mf = {"rhf": scf.RHF, "uhf": scf.UHF, "rohf": scf.ROHF}[case["ref"]](mol)
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle, mf.direct_scf_tol = 1e-12, 1e-9, 300, 1e-14
    mf = scf.addons.remove_linear_dep_(mf, threshold=LINDEP, lindep=LINDEP)
    if ri:
        mf = mf.density_fit(auxbasis=aux)
    return mf

def follow_stability(mf):
    """internal stability; re-converge downhill until stable (UHF/ROHF/RHF internal)"""
    hist = []
    for _ in range(10):
        r = mf.stability(return_status=True)
        mo_i, stable = r[0], r[2]
        hist.append((float(mf.e_tot), bool(stable)))
        if stable:
            break
        mf.kernel(mf.make_rdm1(mo_i, mf.mo_occ))
    return hist

def props(mf, mol):
    dm = mf.make_rdm1()
    dmt = dm if dm.ndim == 2 else dm[0] + dm[1]
    e1 = float(np.einsum("ij,ji->", mf.get_hcore(), dmt))
    eps = mf.mo_energy
    occ = mf.mo_occ
    if case["ref"] == "uhf":
        eps_l, occ_l = [eps[0], eps[1]], [occ[0], occ[1]]
    else:
        eps_l, occ_l = [eps], [occ]
    s = mol.intor("int1e_ovlp")
    out = dict(e_tot=float(mf.e_tot), e_nuc=float(mol.energy_nuc()), e1=e1, e2=float(mf.e_tot - mol.energy_nuc() - e1),
               converged=bool(mf.converged), nbf=int(mol.nao), nmo=int(len(eps_l[0])),
               mo_energy=[e.tolist() for e in eps_l], mo_occ=[o.tolist() for o in occ_l],
               s2=float(mf.spin_square()[0]) if case["ref"] != "rhf" else 0.0,
               dipole=mf.dip_moment(unit="AU", verbose=0).tolist(),
               mulliken=mf.mulliken_pop(verbose=0)[1].tolist(),
               smin=float(np.linalg.eigvalsh(s).min()), atom_charges=mol.atom_charges().tolist())
    return out

t0 = time.time()
lib.num_threads(int(os.environ.get("OMP_NUM_THREADS", "4")))
res = dict(id=cid, pyscf=__import__("pyscf").__version__, case=case)
mol = make_mol(False)
ri = case["jk"] == "ri"
mf = make_mf(mol, ri)
if case.get("broken"):
    # plain UHF from the default guess first, then a mixed (HOMO/LUMO-rotated) guess, both stability-followed
    mf.kernel()
    res["plain_first"] = float(mf.e_tot)
    res["plain_stability"] = follow_stability(mf)
    plain = props(mf, mol)
    mf2 = make_mf(mol, ri)
    # mixed guess: rotate HOMO/LUMO of the plain solution by +45 deg (alpha) and -45 deg (beta)
    mo = [mf.mo_coeff[0].copy(), mf.mo_coeff[1].copy()]
    h, l = mol.nelec[0] - 1, mol.nelec[0]
    for s, sg in ((0, 1.0), (1, -1.0)):
        a, b = mo[s][:, h].copy(), mo[s][:, l].copy()
        mo[s][:, h] = (a + sg * b) / np.sqrt(2.0)
        mo[s][:, l] = (-sg * a + b) / np.sqrt(2.0)
    mf2.kernel(mf2.make_rdm1(mo, mf.mo_occ))
    res["mixed_first"] = float(mf2.e_tot)
    res["mixed_stability"] = follow_stability(mf2)
    if mf2.e_tot < mf.e_tot:
        mf = mf2
    res["plain"] = plain
else:
    mf.kernel()
    res["first_e"] = float(mf.e_tot)
    res["stability"] = follow_stability(mf)
res.update(props(mf, mol))
if ri:  # exact J/K energy of the same case, for the RI error
    mfx = make_mf(mol, False)
    mfx.kernel(mf.make_rdm1())
    res["e_exact"] = float(mfx.e_tot)
if case["basis"] in BUNDLED:  # diagnostic: the same calculation with DUSK's .gbs file (ECP from pyscf)
    try:
        mold = make_mol(True)
        mfd = make_mf(mold, False)
        if ri:
            mfd = mfd.density_fit(auxbasis={e: load_gbs(os.path.join(root, "dusk_basis", AUX + ".gbs"), e) for e in els})
        mfd.kernel(mf.make_rdm1())
        if case["ref"] == "uhf" or case.get("broken"):
            follow_stability(mfd)
        res["dgbs"] = dict(e_tot=float(mfd.e_tot), nbf=int(mold.nao), converged=bool(mfd.converged),
                           smin=float(np.linalg.eigvalsh(mold.intor("int1e_ovlp")).min()))
    except Exception as ex:
        res["dgbs"] = dict(error=repr(ex))
res["seconds"] = time.time() - t0
with open(os.path.join(outdir, cid + ".json"), "w") as f:
    json.dump(res, f, indent=1)
print(cid, res["e_tot"], res["converged"], f"{res['seconds']:.1f}s")
