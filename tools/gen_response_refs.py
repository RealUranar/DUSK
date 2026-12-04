"""pyscf references for the linear-response products of include/dusk/response.hpp (issue #40): tests/ref/response_pyscf.json.

Run on the cluster head node (pyscf 2.15.1):  nice python gen_response_refs.py <DUSK checkout or a copy of data/basis> <out.json>
(about 30 min at 4 threads), then locally:  python tools/gen_response_refs.py --inc tests/ref/response_pyscf.json tests/ref/response_pyscf.inc
One water case again:  python gen_response_refs.py --redo <root> <json> <xc> [ri]
The density-fitted case builds A and B from mf.gen_response, not get_ab (which uses exact integrals for a DF mf).

Only quantities that do not depend on the AO order or the MO phases are stored, so DUSK's tests need no basis mapping:
* "jk": traces tr(Y^T M[X]) with X = S^-1 T S^-1 V S^-1 (non-symmetric, transforms like a density) and Y = T S^-1 V
  (non-symmetric, transforms like a Fock matrix); M = J, K (1/r), the wB97X exchange as pyscf builds it
  (hyb K + (alpha - hyb) K_lr(omega)) and the density-fitted J, K (def2-universal-jkfit). No SCF enters.
* "tddft": the lowest excitation energies of the full TDA (A) and RPA ((A - B)^1/2 (A + B) (A - B)^1/2) matrices of
  pyscf.tdscf get_ab, restricted singlet and triplet (from the UKS form: A_aa +- A_ab) and unrestricted, each checked
  against pyscf's own Davidson solver. Grid (150, 974) unpruned, small_rho_cutoff 0 (as tools/gen_pyscf_orca_refs.py).
"""
import json
import sys
from pathlib import Path

import numpy as np

BOHR_PER_ANGSTROM = 1.8897261246257702  # bite::bohr_per_angstrom
GRID = (150, 974)
NROOT = 6
# tests/common.hpp, angstrom
GEOM = {
    "water": [("O", (0, 0, 0.117790)), ("H", (0, 0.755453, -0.471161)), ("H", (0, -0.755453, -0.471161))],
    "methyl": [("C", (0, 0, 0)), ("H", (1.079, 0, 0)), ("H", (-0.5395, 0.934441, 0)), ("H", (-0.5395, -0.934441, 0))],
}
SPIN = {"water": 0, "methyl": 1}
# DUSK method string = pyscf xc string (libxc names)
RKS = ["hf", "lda_x,lda_c_vwn", "gga_x_pbe,gga_c_pbe", "hyb_gga_xc_b3lyp", "hyb_gga_xc_cam_b3lyp", "hyb_gga_xc_wb97x",
       "mgga_x_tpss,mgga_c_tpss", "mgga_x_r2scan,mgga_c_r2scan"]
UKS = ["hf", "gga_x_pbe,gga_c_pbe", "hyb_gga_xc_b3lyp", "hyb_gga_xc_wb97x", "mgga_x_tpss,mgga_c_tpss"]


def gbs(root, name, sym):
    """One element of a Gaussian94 file of data/basis in pyscf's list format."""
    lines = (root / "data" / "basis" / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split()[1:] == ["0"] and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        out.append(["SPDFGHI".index(t.upper())] + [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(int(n))])
        i += 1 + int(n)
    return out


def molecule(root, name):
    from pyscf import gto
    atoms = [(s, tuple(x * BOHR_PER_ANGSTROM for x in p)) for s, p in GEOM[name]]
    syms = sorted({s for s, _ in atoms})
    mol = gto.M(atom=atoms, unit="Bohr", basis={s: gbs(root, "def2-svp", s) for s in syms}, spin=SPIN[name], cart=False, verbose=0)
    return mol, {s: gbs(root, "def2-universal-jkfit", s) for s in syms}


def jk_traces(root):
    from pyscf import dft, scf
    mol, aux = molecule(root, "water")
    S, T, V = mol.intor("int1e_ovlp"), mol.intor("int1e_kin"), mol.intor("int1e_nuc")
    Si = np.linalg.inv(S)
    X = Si @ T @ Si @ V @ Si
    Y = T @ Si @ V
    tr = lambda M: float(np.einsum("ij,ij", Y, M))
    mf = scf.RHF(mol)
    mf.direct_scf_tol = 1e-14
    J, K = mf.get_jk(mol, X, hermi=0)
    # pyscf's own consistency: K[X^T] = K[X]^T, J depends on the symmetric part only
    J2, K2 = mf.get_jk(mol, X.T.copy(), hermi=0)
    assert np.abs(K2 - K.T).max() < 1e-10 and np.abs(J2 - J).max() < 1e-10
    out = {"X": "S^-1 T S^-1 V S^-1", "Y": "T S^-1 V", "j": tr(J), "k": tr(K),
           "k_antisymmetric": tr(0.5 * (K - K.T)), "max_abs_X_antisymmetric": float(np.abs(X - X.T).max() / 2)}
    ks = dft.RKS(mol)
    ks.xc = "hyb_gga_xc_wb97x"
    omega, alpha, hyb = ks._numint.rsh_and_hybrid_coeff(ks.xc, spin=0)
    Klr = mf.get_k(mol, X, hermi=0, omega=omega)
    out.update(wb97x_omega=float(omega), wb97x_alpha=float(alpha), wb97x_hyb=float(hyb),
               k_wb97x=tr(hyb * K + (alpha - hyb) * Klr))
    df = scf.RHF(mol).density_fit(auxbasis=aux)
    Jd, Kd = df.get_jk(mol, X, hermi=0)
    out.update(j_ri=tr(Jd), k_ri=tr(Kd), k_ri_antisymmetric=tr(0.5 * (Kd - Kd.T)))
    return out


def rpa(A, B):
    w, U = np.linalg.eigh(A - B)
    assert w.min() > 0, "A - B not positive definite"
    h = U @ np.diag(np.sqrt(w)) @ U.T
    return np.sqrt(np.sort(np.linalg.eigvalsh(h @ (A + B) @ h)))


def scf_run(root, name, xc, ri, unrestricted):
    from pyscf import dft, scf
    mol, aux = molecule(root, name)
    if xc == "hf":
        mf = (scf.UHF if unrestricted else scf.RHF)(mol)
    else:
        mf = (dft.UKS if unrestricted else dft.RKS)(mol)
        mf.xc = xc
        mf.grids.atom_grid, mf.grids.prune, mf.small_rho_cutoff = GRID, None, 0
    if ri:
        mf = mf.density_fit(auxbasis=aux)
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-8, 1e-14, 200
    e = mf.kernel()
    assert mf.converged
    return mol, mf, float(e)


def davidson(mf, kind, nroot, singlet=None):
    from pyscf import tdscf
    td = tdscf.TDA(mf) if kind == "tda" else (tdscf.TDDFT if hasattr(mf, "xc") else tdscf.TDHF)(mf)
    if singlet is not None:
        td.singlet = singlet
    td.nstates, td.conv_tol = nroot, 1e-10
    td.kernel()
    return np.sort(td.e)


def ab_from_response(mf, singlet):
    """A and B column by column from mf.gen_response (the products pyscf's Davidson solver uses): with the density
    fitting of mf, unlike get_ab, which takes exact four-index integrals even for a density-fitted mf (found
    2026-12-04: 6e-6 in a column of A for water B3LYP / def2-universal-jkfit)."""
    C, e = mf.mo_coeff, mf.mo_energy
    nocc = int((mf.mo_occ > 0).sum())
    o, v = C[:, :nocc], C[:, nocc:]
    nvir = v.shape[1]
    vresp = mf.gen_response(singlet=singlet, hermi=0)
    A, B = np.zeros((nocc * nvir,) * 2), np.zeros((nocc * nvir,) * 2)
    for j in range(nocc):
        for b in range(nvir):
            k = j * nvir + b
            A[:, k] = (o.T @ vresp(2 * np.outer(o[:, j], v[:, b])) @ v).ravel()
            B[:, k] = (o.T @ vresp(2 * np.outer(v[:, b], o[:, j])) @ v).ravel()
    A += np.diag((e[nocc:][None, :] - e[:nocc, None]).ravel())
    return A, B


def tddft_rks(root, xc, ri):
    from pyscf.tdscf import rhf as tdr, uhf as tdu
    mol, mf, e = scf_run(root, "water", xc, ri, False)
    nocc = mol.nelectron // 2
    nvir = mf.mo_coeff.shape[1] - nocc
    n = nocc * nvir
    if ri:
        As, Bs = ab_from_response(mf, True)
        At, Bt = ab_from_response(mf, False)
    else:
        a, b = tdr.get_ab(mf)
        As, Bs = a.reshape(n, n), b.reshape(n, n)
        (aaa, aab, abb), (baa, bab, bbb) = tdu.get_ab(mf.to_uhf() if xc == "hf" else mf.to_uks())
        A1, A2, B1, B2 = (m.reshape(n, n) for m in (aaa, aab, baa, bab))
        assert np.abs(A1 + A2 - As).max() < 1e-9 and np.abs(B1 + B2 - Bs).max() < 1e-9, "RKS and UKS get_ab disagree"
        At, Bt = A1 - A2, B1 - B2
        if xc in ("hf", "hyb_gga_xc_b3lyp"):  # the construction used for RI, checked where get_ab is right
            for s, (A, B) in ((True, (As, Bs)), (False, (At, Bt))):
                Ar, Br = ab_from_response(mf, s)
                assert np.abs(Ar - A).max() < 1e-9 and np.abs(Br - B).max() < 1e-9, "gen_response and get_ab disagree"
    out = {"id": f"water_{xc}{'_ri' if ri else ''}", "molecule": "water", "method": xc, "ri": ri, "reference": "rks",
           "pyscf_energy": e, "nocc": nocc, "nvir": nvir,
           "tda_singlet": np.sort(np.linalg.eigvalsh(As))[:NROOT].tolist(),
           "tda_triplet": np.sort(np.linalg.eigvalsh(At))[:NROOT].tolist(),
           "rpa_singlet": rpa(As, Bs)[:NROOT].tolist(), "rpa_triplet": rpa(At, Bt)[:NROOT].tolist()}
    dav = {"tda_singlet": davidson(mf, "tda", NROOT, True), "tda_triplet": davidson(mf, "tda", NROOT, False),
           "rpa_singlet": davidson(mf, "rpa", NROOT, True), "rpa_triplet": davidson(mf, "rpa", NROOT, False)}
    out["davidson_max_diff"] = max(float(np.abs(np.array(out[k]) - v).max()) for k, v in dav.items())
    return out


def tddft_uks(root, xc):
    from pyscf.tdscf import uhf as tdu
    mol, mf, e = scf_run(root, "methyl", xc, False, True)
    na, nb = mol.nelec
    nmo = mf.mo_coeff[0].shape[1]
    (aaa, aab, abb), (baa, bab, bbb) = tdu.get_ab(mf)
    oa, ob = na * (nmo - na), nb * (nmo - nb)
    A = np.block([[aaa.reshape(oa, oa), aab.reshape(oa, ob)], [aab.reshape(oa, ob).T, abb.reshape(ob, ob)]])
    B = np.block([[baa.reshape(oa, oa), bab.reshape(oa, ob)], [bab.reshape(oa, ob).T, bbb.reshape(ob, ob)]])
    out = {"id": f"methyl_{xc}", "molecule": "methyl", "method": xc, "ri": False, "reference": "uks", "pyscf_energy": e,
           "nalpha": na, "nbeta": nb, "tda": np.sort(np.linalg.eigvalsh(A))[:NROOT + 2].tolist(),
           "rpa": rpa(A, B)[:NROOT + 2].tolist()}
    dav = {"tda": davidson(mf, "tda", NROOT + 2), "rpa": davidson(mf, "rpa", NROOT + 2)}
    out["davidson_max_diff"] = max(float(np.abs(np.array(out[k]) - v).max()) for k, v in dav.items())
    return out


def write_inc(src, dest):
    """The C++ form the tests include: tests/ref/response_pyscf.inc."""
    r = json.loads(Path(src).read_text())
    f = lambda v: repr(float(v))
    arr = lambda v: "{" + ", ".join(f(x) for x in v) + "}"
    jk = r["jk"]
    lines = [f"// generated by tools/gen_response_refs.py --inc from tests/ref/response_pyscf.json (pyscf {r['pyscf']}, grid {r['grid']})",
             "// traces tr(Y^T M[X]), X = S^-1 T S^-1 V S^-1, Y = T S^-1 V (water, def2-SVP)",
             "struct ResponseJKRef { double j, k, k_antisymmetric, k_wb97x, j_ri, k_ri, k_ri_antisymmetric; };",
             f"constexpr ResponseJKRef kResponseJK{{{f(jk['j'])}, {f(jk['k'])}, {f(jk['k_antisymmetric'])}, {f(jk['k_wb97x'])}, "
             f"{f(jk['j_ri'])}, {f(jk['k_ri'])}, {f(jk['k_ri_antisymmetric'])}}};",
             "// lowest excitation energies (Eh) of the full A / RPA matrices; rks: [0] singlet, [1] triplet; uks: [0] only",
             "struct ResponseTDRef { const char* id; const char* molecule; const char* method; bool ri, uks; double energy; int nroot;",
             "                       double tda[2][8], rpa[2][8]; };",
             "constexpr ResponseTDRef kResponseTD[] = {"]
    for c in r["tddft"]:
        uks = c["reference"] == "uks"
        tda = [c["tda"], []] if uks else [c["tda_singlet"], c["tda_triplet"]]
        rpa = [c["rpa"], []] if uks else [c["rpa_singlet"], c["rpa_triplet"]]
        lines.append(f'    {{"{c["id"]}", "{c["molecule"]}", "{c["method"]}", {str(c["ri"]).lower()}, {str(uks).lower()}, '
                     f'{f(c["pyscf_energy"])}, {len(tda[0])},\n     {{{arr(tda[0])}, {arr(tda[1])}}},\n     {{{arr(rpa[0])}, {arr(rpa[1])}}}}},')
    lines.append("};")
    Path(dest).write_text("\n".join(lines) + "\n")


def main():
    if sys.argv[1] == "--inc":
        return write_inc(sys.argv[2], sys.argv[3])
    if sys.argv[1] == "--redo":  # --redo <root> <json> <xc> [ri]: recompute one water case in place
        root, dest = Path(sys.argv[2]), Path(sys.argv[3])
        res = json.loads(dest.read_text())
        c = tddft_rks(root, sys.argv[4], len(sys.argv) > 5)
        print(c["id"], c["davidson_max_diff"], flush=True)
        res["tddft"] = [c if t["id"] == c["id"] else t for t in res["tddft"]]
        dest.write_text(json.dumps(res, indent=1) + "\n")
        return
    import pyscf
    from pyscf import lib
    root, dest = Path(sys.argv[1]), Path(sys.argv[2])
    lib.num_threads(4)
    res = {"pyscf": pyscf.__version__, "basis": "def2-svp", "aux_basis": "def2-universal-jkfit",
           "grid": f"{GRID[0]}x{GRID[1]} unpruned, small_rho_cutoff 0", "bohr_per_angstrom": BOHR_PER_ANGSTROM,
           "jk": jk_traces(root), "tddft": []}
    for xc in RKS:
        res["tddft"].append(tddft_rks(root, xc, False))
        print(res["tddft"][-1]["id"], res["tddft"][-1]["davidson_max_diff"], flush=True)
    res["tddft"].append(tddft_rks(root, "hyb_gga_xc_b3lyp", True))
    for xc in UKS:
        res["tddft"].append(tddft_uks(root, xc))
        print(res["tddft"][-1]["id"], res["tddft"][-1]["davidson_max_diff"], flush=True)
    dest.write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main()
