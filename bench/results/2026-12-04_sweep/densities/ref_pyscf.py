"""pyscf references of the densities sweep: SCF and unrelaxed post-HF densities (dipole, Mulliken) directly, relaxed ones
as energy finite differences with the operator in the SCF hcore. Usage: python -I ref_pyscf.py <data/basis dir> <out.json> [run ids]"""
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cases import RUNS, MOLS, atoms_bohr  # noqa: E402

from pyscf import cc, dft, gto, lib, mp, scf  # noqa: E402
from pyscf.cc import ccsd_rdm, ccsd_t_lambda_slow, ccsd_t_rdm_slow, uccsd_rdm, uccsd_t_lambda, uccsd_t_rdm  # noqa: E402

lib.num_threads(4)
BASIS_DIR = Path(sys.argv[1])
XC = {"b3lyp": "hyb_gga_xc_b3lyp", "pbe": "gga_x_pbe,gga_c_pbe", "pbe0": "hyb_gga_xc_pbeh"}
STEPS = (1e-3, 2e-3)


def gbs(name, sym):
    lines = (BASIS_DIR / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split()[1:] == ["0"] and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        out.append(["SPDFGHI".index(t.upper())] + [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(int(n))])
        i += 1 + int(n)
    return out


def make_mol(molname, basis):
    atoms = atoms_bohr(molname)
    _, charge, mult = MOLS[molname]
    syms = sorted({s for s, _ in atoms})
    return gto.M(atom=atoms, unit="Bohr", basis={s: gbs(basis, s) for s in syms}, charge=charge, spin=mult - 1, cart=False, verbose=0)


def props(mol, D):
    """dipole about the origin (nuclear + electronic) and Mulliken charges of a total AO density."""
    D = D if np.ndim(D) == 2 else D[0] + D[1]
    with mol.with_common_orig((0, 0, 0)):
        r = mol.intor_symmetric("int1e_r", comp=3)
    Z, R = mol.atom_charges().astype(float), mol.atom_coords()
    dip = Z @ R - np.einsum("xij,ji->x", r, D)
    pop = np.einsum("ij,ji->i", D, mol.intor_symmetric("int1e_ovlp"))
    q = Z.copy()
    for i, (a, _, b0, b1) in enumerate(mol.aoslice_by_atom()):
        q[i] -= pop[b0:b1].sum()
    return {"dipole": dip.tolist(), "mulliken": q.tolist(), "electrons": float(pop.sum())}


def run_scf(mol, ref, method, op=None, dm0=None):
    if method == "hf":
        mf = {"rhf": scf.RHF, "uhf": scf.UHF, "rohf": scf.ROHF}[ref](mol)
    else:
        mf = {"rhf": dft.RKS, "uhf": dft.UKS}[ref](mol)
        mf.xc = XC[method]
        mf.grids.atom_grid, mf.grids.prune, mf.small_rho_cutoff = (150, 974), None, 0
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-9, 1e-14, 300
    if op is not None:
        h = mol.intor_symmetric("int1e_kin") + mol.intor_symmetric("int1e_nuc") + op
        mf.get_hcore = lambda *a, **k: h
    mf.kernel(dm0)
    if not mf.converged:
        raise RuntimeError("SCF not converged")
    if ref == "uhf" and op is None:  # make sure it is the stable UHF solution
        mo, _, stable, _ = mf.stability(return_status=True)
        if not stable:
            raise RuntimeError("UHF unstable")
    return mf


def make_cc(mf, ref, fc):
    mycc = (cc.UCCSD if ref == "uhf" else cc.RCCSD)(mf, frozen=fc or None)
    mycc.conv_tol, mycc.conv_tol_normt, mycc.max_cycle = 1e-12, 1e-10, 300
    mycc.kernel()
    if not mycc.converged:
        raise RuntimeError("CCSD not converged")
    return mycc


def post_energies(mf, ref, fc, posts):
    e = {}
    if "mp2" in posts:
        m = (mp.UMP2 if ref == "uhf" else mp.MP2)(mf, frozen=fc or None)
        m.kernel()
        e["mp2"] = m.e_tot
    if "ccsd" in posts or "ccsd(t)" in posts:
        mycc = make_cc(mf, ref, fc)
        e["ccsd"] = mycc.e_tot
        if "ccsd(t)" in posts:
            e["ccsd(t)"] = mycc.e_tot + mycc.ccsd_t()
    return e


def unrelaxed(mf, ref, fc, posts, invariant):
    out = {}
    if "mp2" in posts:
        m = (mp.UMP2 if ref == "uhf" else mp.MP2)(mf, frozen=fc or None)
        m.kernel()
        out["mp2"] = {"e_corr": m.e_corr, **props(mf.mol, m.make_rdm1(ao_repr=True))}
    if "ccsd" in posts or "ccsd(t)" in posts:
        mycc = make_cc(mf, ref, fc)
        eris = mycc.ao2mo()
        if "ccsd" in posts:
            mycc.solve_lambda(eris=eris)
            out["ccsd"] = {"e_corr": mycc.e_corr, **props(mf.mol, mycc.make_rdm1(ao_repr=True))}
        if "ccsd(t)" in posts:
            et = mycc.ccsd_t(eris=eris)
            if ref == "uhf":
                conv, l1, l2 = uccsd_t_lambda.kernel(mycc, eris, mycc.t1, mycc.t2, tol=1e-10, max_cycle=300, verbose=0)
                d1 = uccsd_t_rdm._gamma1_intermediates(mycc, mycc.t1, mycc.t2, l1, l2, eris, for_grad=invariant)
                D = uccsd_rdm._make_rdm1(mycc, d1, True, ao_repr=True)
            else:
                conv, l1, l2 = ccsd_t_lambda_slow.kernel(mycc, eris, mycc.t1, mycc.t2, tol=1e-10, max_cycle=300, verbose=0)
                d1 = ccsd_t_rdm_slow._gamma1_intermediates(mycc, mycc.t1, mycc.t2, l1, l2, eris, for_grad=invariant)
                D = ccsd_rdm._make_rdm1(mycc, d1, True, ao_repr=True)
            if not conv:
                raise RuntimeError("(T) Lambda not converged")
            out["ccsd(t)"] = {"e_corr": mycc.e_corr + et, "e_triples": et, **props(mf.mol, D)}
    return out


def relaxed_fd(mol, ref, fc, posts, dm0):
    """dipole and Mulliken of the relaxed densities as energy derivatives (Richardson of steps 1e-3 and 2e-3)."""
    with mol.with_common_orig((0, 0, 0)):
        r = mol.intor_symmetric("int1e_r", comp=3)
    S = mol.intor_symmetric("int1e_ovlp")
    ops = [("dip", k, r[k]) for k in range(3)]
    for i, (_, _, b0, b1) in enumerate(mol.aoslice_by_atom()):
        P = np.zeros(mol.nao)
        P[b0:b1] = 1
        ops.append(("mul", i, 0.5 * (P[:, None] * S + S * P[None, :])))
    Z, R = mol.atom_charges().astype(float), mol.atom_coords()
    want = [p for p in posts if p in ("mp2", "ccsd", "ccsd(t)")]
    res = {p: {"dipole": [0.0] * 3, "mulliken": [0.0] * mol.natm, "cd_h1": {}, "cd_h2": {}} for p in want}
    for kind, k, V in ops:
        E = {}
        for lam in (STEPS[0], -STEPS[0], STEPS[1], -STEPS[1]):
            E[lam] = post_energies(run_scf(mol, ref, "hf", lam * V, dm0), ref, fc, want)
        for p in want:
            d1 = (E[STEPS[0]][p] - E[-STEPS[0]][p]) / (2 * STEPS[0])
            d2 = (E[STEPS[1]][p] - E[-STEPS[1]][p]) / (2 * STEPS[1])
            rich = (4 * d1 - d2) / 3
            base = Z @ R[:, k] if kind == "dip" else Z[k]
            key = "dipole" if kind == "dip" else "mulliken"
            res[p][key][k] = base - rich
            res[p]["cd_h1"][f"{key}{k}"] = base - d1
            res[p]["cd_h2"][f"{key}{k}"] = base - d2
    return res


def main():
    out_path = Path(sys.argv[2])
    ids = sys.argv[3:]
    res = json.loads(out_path.read_text()) if out_path.exists() else {}
    for rid, molname, basis, ref, method, post, fc, dens, inv in RUNS:
        if (ids and rid not in ids) or (not ids and rid in res):
            continue
        t0 = time.time()
        posts = [p for p in post.split(",") if p]
        try:
            mol = make_mol(molname, basis)
            mf = run_scf(mol, ref, method)
            r = {"e_scf": mf.e_tot, "nbf": mol.nao, "scf": props(mol, mf.make_rdm1()), "post": {}}
            pyposts = [p for p in posts if p in ("mp2", "ccsd", "ccsd(t)")]
            if dens in ("unrelaxed", "both"):
                r["unrelaxed"] = unrelaxed(mf, ref, fc, pyposts, inv)
            if pyposts:
                r["post"] = post_energies(mf, ref, fc, pyposts)
            if dens in ("relaxed", "both"):
                r["relaxed"] = relaxed_fd(mol, ref, fc, pyposts, mf.make_rdm1())
        except Exception as e:  # noqa: BLE001
            r = {"error": repr(e)}
        r["seconds"] = time.time() - t0
        res[rid] = r
        out_path.write_text(json.dumps(res, indent=1))
        print(rid, "error" if "error" in r else "ok", f"{r['seconds']:.1f}s", r.get("error", ""), flush=True)


if __name__ == "__main__":
    main()
