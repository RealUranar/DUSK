"""Follow-up pyscf references.  Usage: python ref_extra.py <task> ...   (run from the sweep directory)
  lindep <case id>          RHF in the canonically orthogonalised basis (eigenvalues of S below the case's threshold
                            dropped, as DUSK does), own DIIS loop on X^T(FDS-SDF)X, converged to 1e-12
  tight <case id>           the case again with conv_tol 1e-13, conv_tol_grad 1e-11 (components)
  duskecp <case id>         the case with DUSK's basis AND DUSK's ECP data (from dusk_basis/<basis>.gbs)
  molden <case id> <file>   internal stability of the UHF orbitals in a DUSK molden file
Prints one JSON line."""
import sys, os, json, re
import numpy as np
from pyscf import gto, scf, lib
from pyscf.gto.basis import parse_nwchem

sys.argv = [sys.argv[0], os.environ.get("CASES", "cases.json"), sys.argv[2], "/tmp"] + sys.argv[1:]
task, cid = sys.argv[4], sys.argv[5]
src = open("ref_pyscf.py").read()
src = src[:src.index("t0 = time.time()")]  # helpers only
exec(src)

def dusk_ecp(el, path):
    """DUSK's Gaussian-94 ECP block of el converted to NWChem text, parsed by pyscf"""
    rows = open(path).read().splitlines()
    i = next(k for k, r in enumerate(rows) if r.split()[:1] == [f"{el}-ECP"])
    lmax, ncore = int(rows[i].split()[1]), int(rows[i].split()[2])
    out, k = [f"{el} nelec {ncore}"], i + 1
    names = ["ul", "S", "P", "D", "F", "G"]
    for b in range(lmax + 1):
        k += 1  # "x-ul potential" title
        n = int(rows[k].split()[0]); k += 1
        out.append(f"{el} {names[b]}")
        for j in range(n):
            p, e, c = rows[k + j].split()[:3]
            out.append(f"{p} {e} {c}")
        k += n
    return parse_nwchem.parse_ecp("\n".join(out))

res = dict(task=task, id=cid)
if task == "lindep":
    mol = make_mol(False)
    S, H = mol.intor("int1e_ovlp"), scf.hf.get_hcore(mol)
    w, v = np.linalg.eigh(S)
    keep = w >= LINDEP
    X = v[:, keep] / np.sqrt(w[keep])
    mf = scf.RHF(mol); mf.direct_scf_tol = 1e-14
    nocc = mol.nelectron // 2
    e, C = np.linalg.eigh(X.T @ H @ X); C = X @ C
    D = 2 * C[:, :nocc] @ C[:, :nocc].T
    diis, E_old = lib.diis.DIIS(), 0.0
    diis.space = 10
    for it in range(200):
        F = H + mf.get_veff(mol, D)
        E = 0.5 * np.einsum("ij,ji->", D, H + F) + mol.energy_nuc()
        err = X.T @ (F @ D @ S - S @ D @ F) @ X
        if abs(E - E_old) < 1e-13 and np.abs(err).max() < 1e-10:
            break
        E_old = E
        Fo = diis.update(X.T @ F @ X, err)
        e, Co = np.linalg.eigh(Fo); C = X @ Co
        D = 2 * C[:, :nocc] @ C[:, :nocc].T
    res.update(e_tot=float(E), iterations=it, err=float(np.abs(err).max()), nmo=int(keep.sum()),
               smin_kept=float(w[keep].min()), e1=float(np.einsum("ij,ji->", H, D)), mo_energy=e.tolist())
    mf.mo_coeff, mf.mo_occ = C, np.array([2.0] * nocc + [0.0] * (C.shape[1] - nocc))
    res.update(dipole=mf.dip_moment(mol, D, unit="AU", verbose=0).tolist(), mulliken=mf.mulliken_pop(mol, D, verbose=0)[1].tolist())
elif task == "tight":
    mol = make_mol(False)
    mf = make_mf(mol, case["jk"] == "ri")
    mf.conv_tol, mf.conv_tol_grad = 1e-13, 1e-11
    mf.kernel()
    follow_stability(mf)
    p = props(mf, mol)
    res.update({k: p[k] for k in ("e_tot", "e1", "e2", "converged", "dipole", "mulliken")})
elif task == "duskecp":
    f = os.path.join(root, "dusk_basis", case["basis"] + ".gbs")
    mol = gto.M(atom=[[a[0], tuple(float(x) for x in a[1:])] for a in atoms], unit="Angstrom",
                basis={e: load_gbs(f, e) for e in els}, ecp={e: dusk_ecp(e, f) for e in heavy},
                charge=case["charge"], spin=case["mult"] - 1, cart=False, verbose=0, max_memory=12000)
    mf = make_mf(mol, False); mf.kernel()
    res.update(e_tot=float(mf.e_tot), converged=bool(mf.converged), e1=float(np.einsum("ij,ji->", mf.get_hcore(), mf.make_rdm1())))
    if case["basis"].startswith("xp_"):
        print(json.dumps(res)); sys.exit()
    mol2 = make_mol(False)
    res.update(ecp_data_equal=all(np.allclose(np.array(sum([sum(x[1], []) for x in mol._ecp[e][1]], []), dtype=float).ravel(),
                                              np.array(sum([sum(x[1], []) for x in mol2._ecp[e][1]], []), dtype=float).ravel())
                                  if len(mol._ecp[e][1]) == len(mol2._ecp[e][1]) else False for e in heavy))
elif task == "molden":
    from pyscf.tools import molden
    # the molden file carries DUSK's basis; use that molecule so the AO order matches the coefficients
    mol, mo_e, mo_c, mo_occ, _, spins = molden.load(sys.argv[6])
    mol.verbose = 0
    mf = make_mf(mol, False)
    if isinstance(mo_c, (tuple, list)) or np.ndim(mo_c) == 3:
        ca, cb = np.asarray(mo_c[0]), np.asarray(mo_c[1])
        oa, ob = np.asarray(mo_occ[0]), np.asarray(mo_occ[1])
    else:
        sp = np.asarray(spins)
        ca, cb = np.asarray(mo_c)[:, sp == 0], np.asarray(mo_c)[:, sp == 1]
        oa, ob = np.asarray(mo_occ)[sp == 0], np.asarray(mo_occ)[sp == 1]
    dm = mf.make_rdm1((ca, cb), (oa, ob))
    e0 = float(mf.energy_tot(dm))
    mf.max_cycle = 0
    mf.kernel(dm)
    mf.max_cycle = 300
    r = mf.stability(return_status=True)
    res.update(e_from_molden=e0, occ_sums=[float(oa.sum()), float(ob.sum())], stable=bool(r[2]))
    mf.kernel(mf.make_rdm1(r[0], mf.mo_occ))
    res["e_after_one_downhill_step"] = float(mf.e_tot)
print(json.dumps(res))
