"""pyscf 2.15.1 references of the special sweep. Run on the cluster head node:
   nice python -I ref_pyscf.py <workdir> [--only substr ...] [--extras] [--threads 4]
<workdir> holds cases.json, basis/*.gbs, geom/*.xyz; writes ref/<id>.json (and ref/extras.json with --extras)."""
import argparse
import json
import sys
import traceback
from pathlib import Path

import numpy as np

A2B = 1.8897261246257702
XC = {"pbe": "GGA_X_PBE,GGA_C_PBE", "b3lyp": "HYB_GGA_XC_B3LYP", "pbe0": "HYB_GGA_XC_PBEH"}
LETTERS = "SPDFGHI"


def gbs_block(path, sym):
    lines = Path(path).read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split()[1:] == ["0"] and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        out.append([LETTERS.index(t.upper())] + [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(int(n))])
        i += 1 + int(n)
    return out


def gbs_ecp(path, sym):
    """The ECP of `sym` in a Gaussian94 file, in pyscf's format [ncore, [[l, [r^0.., r^1.., r^2..]], ...]] (local part l = -1)."""
    lines = Path(path).read_text().splitlines()
    hits = [k for k, s in enumerate(lines) if s.split()[:1] == [f"{sym}-ECP"]]
    if not hits:
        return None
    k = hits[0]
    lmax, ncore = int(lines[k].split()[1]), int(lines[k].split()[2])
    k += 1
    blocks = []
    for j in range(lmax + 1):
        k += 1  # title line ("f-ul potential", ...)
        n = int(lines[k].split()[0])
        terms = [[] for _ in range(5)]
        for row in lines[k + 1:k + 1 + n]:
            p, e, c = row.split()
            terms[int(p)].append([float(e), float(c)])
        blocks.append([-1 if j == 0 else j - 1, terms])
        k += n + 1
    return [ncore, blocks]


def make_mol(c, wd, atoms=None):
    from pyscf import gto
    atoms = atoms or [(s, (x * A2B, y * A2B, z * A2B)) for s, x, y, z in c["atoms"]]
    syms = sorted({s for s, _ in atoms})
    bf = wd / "basis" / f"{c['basis']}.gbs"
    ecp = {s: e for s in syms if (e := gbs_ecp(bf, s))}
    return gto.M(atom=atoms, unit="Bohr", basis={s: gbs_block(bf, s) for s in syms}, ecp=ecp, charge=c["charge"],
                 spin=c["multiplicity"] - 1, cart=False, verbose=0, max_memory=16000)


def make_mf(mol, c, wd):
    from pyscf import dft, scf
    from pyscf.scf import addons
    ref, m = c["reference"], c["method"]
    if m == "hf":
        mf = {"rhf": scf.RHF, "uhf": scf.UHF, "rohf": scf.ROHF}[ref](mol)
    else:
        mf = {"rhf": dft.RKS, "uhf": dft.UKS, "rohf": dft.ROKS}[ref](mol)
        mf.xc = XC[m]
        mf.grids.atom_grid, mf.grids.prune, mf.small_rho_cutoff = (150, 974), None, 0
    if c["dusk"].get("jk") == "ri":
        syms = sorted(set(mol.elements))
        mf = mf.density_fit(auxbasis={s: gbs_block(wd / "basis" / "def2-universal-jkfit.gbs", s) for s in syms})
    thr = float(c["dusk"].get("linear_dependence", 1e-7))
    mf._eigh = addons._eigh_with_canonical_orth(thr)
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-8, 1e-14, 300
    if "linear_dependence" in c["dusk"]:
        # pyscf's DIIS stalls at |g| ~ 1e-3 with functions projected out (debug_ld.py); level shift without DIIS converges
        mf.diis, mf.level_shift, mf.max_cycle = False, 0.5, 2000
    if c.get("field"):
        F = np.array(c["field"])
        with mol.with_common_orig((0, 0, 0)):
            h = mf.get_hcore() + np.einsum("xij,x->ij", mol.intor("int1e_r"), F)
        enuc = mol.energy_nuc() - F @ (mol.atom_charges() @ mol.atom_coords())
        mf.get_hcore = lambda *a, **k: h
        mf.energy_nuc = lambda *a, **k: enuc
    if c.get("pcs"):
        from pyscf import qmmm
        pc = np.array(c["pcs"])
        mf = qmmm.mm_charge(mf, pc[:, 1:] * A2B, pc[:, 0], unit="Bohr")
    return mf


def hess_lowest(mf):
    """Lowest eigenvalue of DUSK's orbital Hessian: 4 lambda_min(A+B) restricted, 2 lambda_min(A+B) unrestricted."""
    from pyscf.tdscf import rhf, uhf
    if mf.mo_coeff.ndim == 2:
        a, b = rhf.get_ab(mf)
        n = a.shape[0] * a.shape[1]
        return 4 * np.linalg.eigvalsh((a + b).reshape(n, n))[0]
    (aaa, aab, abb), (baa, bab, bbb) = uhf.get_ab(mf)
    na, nb = aaa.shape[0] * aaa.shape[1], abb.shape[0] * abb.shape[1]
    M = np.block([[(aaa + baa).reshape(na, na), (aab + bab).reshape(na, nb)],
                  [(aab + bab).reshape(na, nb).T, (abb + bbb).reshape(nb, nb)]])
    return 2 * np.linalg.eigvalsh(M)[0]


def run_case(c, wd):
    mol = make_mol(c, wd)
    mf = make_mf(mol, c, wd)
    if c["pyscf"].get("bs"):
        # closed-shell UHF start, then follow pyscf's internal UHF stability until stable
        from pyscf import scf
        rhf = scf.RHF(mol)
        rhf.conv_tol = 1e-12
        rhf.kernel()
        dm = rhf.make_rdm1()
        # pyscf's uhf_internal Davidson keeps alpha = beta symmetry from a closed-shell start and misses the
        # negative (triplet-like) mode (seen: lowest eig 0.778 while the full A+B has -0.459). So: start from RHF
        # orbitals with the alpha HOMO/LUMO rotated by 45 degrees (ORCA GuessMix) and check the Hessian afterwards.
        C = rhf.mo_coeff.copy()
        h = mol.nelectron // 2 - 1
        ca = C.copy()
        ca[:, h], ca[:, h + 1] = (C[:, h] + C[:, h + 1]) / np.sqrt(2), (C[:, h + 1] - C[:, h]) / np.sqrt(2)
        occ = np.zeros((2, C.shape[1])); occ[:, :h + 1] = 1
        mf.kernel(mf.make_rdm1(np.array([ca, C]), occ))
    else:
        mf.kernel()
    r = {"converged": bool(mf.converged), "energy": float(mf.e_tot)}
    q = c["q"]
    if "dipole" in q:
        r["dipole"] = [float(v) for v in mf.dip_moment(unit="AU", origin=(0, 0, 0), verbose=0)]
    if "s2" in q:
        r["s2"] = float(mf.spin_square()[0])
    if "hess" in q or c["pyscf"].get("bs"):
        r["hess"] = float(hess_lowest(mf))
    if "gradient" in q:
        r["gradient"] = mf.nuc_grad_method().kernel().tolist()
    if "nmo" in q or "smin" in q:
        s = np.linalg.eigvalsh(mol.intor("int1e_ovlp"))
        thr = float(c["dusk"].get("linear_dependence", 1e-7))
        r["nmo"] = int(mf.mo_coeff.shape[-1])
        r["smin"] = float(s[s >= thr].min())
        r["s_all_min"] = float(s.min())
    return r


def extras(wd):
    """References of the example programs (C API, field scan) and of the CE check."""
    from pyscf import gto, scf, dft, lib
    out = {}
    base = {"basis": "def2-svp", "charge": 0, "multiplicity": 1, "reference": "rhf", "method": "hf", "dusk": {}, "pyscf": {}}
    # c_api_demo: water, angstrom * 1.8897261246 (the demo's truncated constant), default options
    a = 1.8897261246
    at = [("O", (0, 0, 0.117790 * a)), ("H", (0, 0.755453 * a, -0.471161 * a)), ("H", (0, -0.755453 * a, -0.471161 * a))]
    mol = make_mol(base, wd, at)
    mf = make_mf(mol, base, wd)
    mf.kernel()
    out["capi_rhf_energy"] = mf.e_tot
    out["capi_rhf_dEdz_O"] = float(mf.nuc_grad_method().kernel()[0, 2])
    mf2 = make_mf(mol, base, wd)
    mf2.direct_scf = False
    orig = mf2.get_veff

    def veff(mol=None, dm=None, *args, **kw):
        v = orig(mol, dm, *args, **kw)
        x = np.zeros_like(dm)
        x[0, 0] = 0.01 * dm[0, 0]  # dE_p/dD00 for E_p = 0.01 * D00^2 / 2; 0.5 Tr(D x) in energy_elec gives E_p
        return lib.tag_array(v + x, ecoul=getattr(v, "ecoul", None), exc=getattr(v, "exc", None), vj=None, vk=None) \
            if hasattr(v, "ecoul") else v + x
    mf2.get_veff = veff
    mf2.kernel()
    d00 = mf2.make_rdm1()[0, 0]
    out["capi_cb_energy"] = mf2.e_tot
    out["capi_cb_term"] = 0.01 * 0.5 * d00 * d00
    # c_tour: PBE, bohr coordinates of the guide
    at = [("O", (0, 0, 0.2226)), ("H", (0, 1.4276, -0.8904)), ("H", (0, -1.4276, -0.8904))]
    c = dict(base, method="pbe")
    mol = make_mol(c, wd, at)
    mf = make_mf(mol, c, wd)
    mf.kernel()
    out["ctour_pbe_energy"] = mf.e_tot
    # field_scan water def2-svp, F_z = 0 .. 0.02
    w = [(s, (x * A2B, y * A2B, z * A2B)) for s, x, y, z in
         [(t[0], *map(float, t[1:4])) for t in (l.split() for l in (wd / "geom" / "water.xyz").read_text().splitlines()[2:5])]]
    for k in range(5):
        c = dict(base, field=[0, 0, 0.005 * k])
        mf = make_mf(make_mol(c, wd, w), c, wd)
        mf.kernel()
        out[f"scan_{0.005 * k:.3f}"] = mf.e_tot
    # CE: water dimer (A = atoms 0-2, B = 3-5) and water + Na+ (2.4 A above O); alpha O 5.24, H 4.5, Na+ 0.986
    alpha = {"O": 5.24, "H": 4.5, "Na+": 0.986}
    wdl = [l.split() for l in (wd / "geom" / "water_dimer.xyz").read_text().splitlines()[2:8]]
    wd_at = [(t[0], tuple(float(v) * A2B for v in t[1:4])) for t in wdl]
    na = [("Na", (w[0][1][0], w[0][1][1], w[0][1][2] + 2.4 * A2B))]
    for tag, A, B, qa, qb in (("wd", wd_at[:3], wd_at[3:], 0, 0), ("wna", w, na, 0, 1)):
        dens = []
        for at, q in ((A, qa), (B, qb)):
            c = dict(base, charge=q)
            m = make_mol(c, wd, at)
            mf = make_mf(m, c, wd)
            mf.kernel()
            dens.append((m, mf.make_rdm1(), mf.e_tot))

        def field(m, D, R, h=1e-3):
            def pot(P):
                with m.with_rinv_origin(P):
                    ve = -np.einsum("ij,ij", m.intor("int1e_rinv"), D)
                return ve + sum(Z / np.linalg.norm(np.array(P) - X) for Z, X in zip(m.atom_charges(), m.atom_coords()))
            F = []
            for k in range(3):  # 4th-order central difference, F = -dphi/dR
                e = np.zeros(3); e[k] = h
                R0 = np.array(R)
                F.append(-(-pot(R0 + 2 * e) + 8 * pot(R0 + e) - 8 * pot(R0 - e) + pot(R0 - 2 * e)) / (12 * h))
            return np.array(F)

        def epol(atoms, ion, partner):
            m, D, _ = partner
            tot = 0
            for s, X in atoms:
                al = alpha["Na+"] if ion else alpha[s]
                tot += -0.5 * al * field(m, D, X) @ field(m, D, X)
            return tot
        ea = epol(A, False, dens[1])
        eb = epol(B, tag == "wna", dens[0])
        out[f"{tag}_energy"], out[f"{tag}_energy_a"], out[f"{tag}_energy_b"] = ea + eb, ea, eb
        out[f"{tag}_fieldA_0_0_5"] = field(dens[0][0], dens[0][1], (0.0, 0.0, 5.0)).tolist()
        out[f"{tag}_e_scf"] = [dens[0][2], dens[1][2]]
    return out


def main():
    from pyscf import lib
    ap = argparse.ArgumentParser()
    ap.add_argument("wd")
    ap.add_argument("--only", nargs="*", default=[])
    ap.add_argument("--skip", nargs="*", default=[])
    ap.add_argument("--extras", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    lib.num_threads(a.threads)
    wd = Path(a.wd)
    (wd / "ref").mkdir(exist_ok=True)
    if a.extras:
        try:
            r = extras(wd)
        except Exception:
            r = {"error": traceback.format_exc()}
        (wd / "ref" / "extras.json").write_text(json.dumps(r, indent=1, default=float))
    for c in json.loads((wd / "cases.json").read_text()):
        if c["q"] in (["d4"], ["error"]):
            continue
        if a.only and not any(o in c["id"] for o in a.only):
            continue
        if any(s in c["id"] for s in a.skip):
            continue
        try:
            r = run_case(c, wd)
        except Exception:
            r = {"error": traceback.format_exc()}
        (wd / "ref" / f"{c['id']}.json").write_text(json.dumps(r, indent=1))
        print(c["id"], r.get("energy", r.get("error", "")[-200:]), flush=True)


if __name__ == "__main__":
    main()
