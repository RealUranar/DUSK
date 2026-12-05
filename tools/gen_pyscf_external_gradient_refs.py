"""pyscf analytic nuclear gradients with an electric field and point charges, for tests/test_gradient.cpp (Linux only,
pyscf 2.15.1 was used).
    python -I tools/gen_pyscf_external_gradient_refs.py [--threads 2] [--fd] > tests/ref/pyscf_external_gradients.inc
prints one C++ initialiser row per gradient, {"id", {[atom or charge][xyz] in hartree/bohr}}.

Same molecules, basis files and ECP as tools/gen_pyscf_gradient_refs.py (geometries of the test file, angstrom converted
with bite's constant). Point charges: pyscf.qmmm.mm_charge (bare point charges); `<id>` is the nuclear gradient
(qmmm's own gradient class), `<id>_mm` the gradient on the charges (grad_hcore_mm + grad_nuc_mm). Field F about the
origin O, as dusk::electric_field: hcore += F . <mu|r - O|nu>, energy_nuc -= F . sum_A Z_A (R_A - O) with pyscf's
effective (ECP) charges; its gradient through the hooks of the gradient object: get_hcore += the bra derivative of the
dipole integrals, grad_nuc -= Z_A F. With --fd every case also checks its analytic gradient against pyscf's own central
differences (two steps, Richardson) along one direction and prints that difference to stderr.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gen_pyscf_orca_refs import BOHR_PER_ANGSTROM, gbs  # noqa: E402
from gen_pyscf_gradient_refs import GEOM  # noqa: E402

FIELD = (0.01, -0.02, 0.015)  # atomic units, as in tests/test_gradient.cpp
ORIGIN = (0.1, -0.2, 0.3)     # bohr
CHARGES = [(0.5, (3.0, 1.0, -2.0)), (-0.7, (-2.5, 2.0, 2.5)), (0.3, (1.0, -3.5, 1.5))]  # q, bohr
# id, geometry, unrestricted, multiplicity, field, charges
CASES = [
    ("water_svp_hf_field", "water", False, 1, True, False),
    ("water_svp_hf_pc", "water", False, 1, False, True),
    ("ch3_svp_uhf_field_pc", "ch3", True, 2, True, True),
    ("hi_svp_hf_field_pc", "hi", False, 1, True, True),
]


def dipole_bra_deriv(mol, origin):
    """X[b][c][mu][nu] = <d/dr_b mu | r_c - O | nu> (electron-coordinate derivative of the bra), checked numerically."""
    n = mol.nao
    with mol.with_common_orig(origin):
        irp = mol.intor("int1e_irp", comp=9).reshape(3, 3, n, n)
    # int1e_irp[c][b] = <mu| r_c d/dr_b |nu> (found by trying the readings against the numerical derivative below), so
    # <d_b mu| r_c |nu> = its transpose (hermiticity); checked again on every call
    X = np.array([[irp[c, b].T for c in range(3)] for b in range(3)])
    # numerical centre derivative of <mu|r_c|nu> w.r.t. atom 0, x/y/z, compared with -(X restricted to the bra on atom 0
    # plus its transpose)
    p0, p1 = mol.aoslice_by_atom()[0][2:]
    h = 1e-4
    coords = mol.atom_coords()
    num = np.empty((3, 3, n, n))
    for b in range(3):
        rr = []
        for s in (h, -h):
            c2 = coords.copy()
            c2[0, b] += s
            m2 = mol.set_geom_(c2, unit="Bohr", inplace=False)
            with m2.with_common_orig(origin):
                rr.append(m2.intor_symmetric("int1e_r", comp=3))
        num[b] = (rr[0] - rr[1]) / (2 * h)
    err = 0
    for b in range(3):
        for c in range(3):
            Y = np.zeros((n, n))
            Y[p0:p1] = X[b, c, p0:p1]
            err = max(err, abs(-(Y + Y.T) - num[b, c]).max())
    print(f"# dipole derivative against central differences: max err {err:.2e}", file=sys.stderr)
    if err > 1e-6:
        raise RuntimeError("int1e_irp does not have the layout assumed here")
    return X


def build(mol, uhf, field, charges, threads):
    from pyscf import lib, qmmm, scf
    lib.num_threads(threads)
    mf = (scf.UHF if uhf else scf.RHF)(mol)
    if charges:
        mf = qmmm.mm_charge(mf, np.array([p for _, p in CHARGES]), np.array([q for q, _ in CHARGES]), unit="Bohr")
    if field:
        F, O = np.array(FIELD), np.array(ORIGIN)
        with mol.with_common_orig(O):
            V = np.einsum("x,xij->ij", F, mol.intor_symmetric("int1e_r", comp=3))
        h0, e0 = mf.get_hcore, mf.energy_nuc
        Z, R = mol.atom_charges(), mol.atom_coords()
        mf.get_hcore = lambda *a, **k: h0(*a, **k) + V
        mf.energy_nuc = lambda *a, **k: e0(*a, **k) - F @ (Z @ (R - O))
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-9, 1e-14, 200
    return mf


def gradients(mf, field):
    mol = mf.mol
    g = mf.nuc_grad_method()
    if field:
        F = np.array(FIELD)
        X = dipole_bra_deriv(mol, ORIGIN)
        h1 = -np.einsum("c,bcij->bij", F, X)  # pyscf's convention: minus the bra-centre derivative, as -(ipkin + ipnuc)
        hc, gn = g.get_hcore, g.grad_nuc
        Z = mol.atom_charges()
        g.get_hcore = lambda *a, **k: hc(*a, **k) + h1
        g.grad_nuc = lambda *a, **k: gn(*a, **k) - np.outer(Z, F)
    de = g.kernel()
    mm = None
    if hasattr(g, "grad_hcore_mm"):
        dm = mf.make_rdm1()
        if dm.ndim == 3:
            dm = dm[0] + dm[1]
        mm = g.grad_hcore_mm(dm) + g.grad_nuc_mm()
    return de, mm


def run(case, threads, fd):
    from pyscf import gto
    cid, geom, uhf, mult, field, charges = case
    atoms = [(s, tuple(x * BOHR_PER_ANGSTROM for x in p)) for s, p in GEOM[geom]]
    syms = sorted({s for s, _ in atoms})

    def make(coords):
        return gto.M(atom=[(s, tuple(c)) for (s, _), c in zip(atoms, coords)], unit="Bohr",
                     basis={s: gbs("def2-svp", s) for s in syms}, spin=mult - 1,
                     ecp={s: "def2-svp" for s in syms if gto.charge(s) > 36}, cart=False, verbose=0)

    x0 = np.array([p for _, p in atoms])
    mf = build(make(x0), uhf, field, charges, threads)
    mf.kernel()
    if not mf.converged:
        raise RuntimeError(cid + ": SCF not converged")
    de, mm = gradients(mf, field)
    print('    {"%s", {%s}},  // E = %.10f' % (cid, ", ".join("%.12f" % x for x in de.ravel()), mf.e_tot), flush=True)
    if mm is not None:
        print('    {"%s_mm", {%s}},' % (cid, ", ".join("%.12f" % x for x in mm.ravel())), flush=True)
    if fd:
        rng = np.random.default_rng(7)
        v = rng.standard_normal(x0.shape)
        v /= np.linalg.norm(v)
        h, E = 5e-3, []
        for s in (h, -h, 2 * h, -2 * h):
            m2 = build(make(x0 + s * v), uhf, field, charges, threads)
            m2.kernel(dm0=mf.make_rdm1())
            E.append(m2.e_tot)
        num = (8 * (E[0] - E[1]) - (E[2] - E[3])) / (12 * h)
        print(f"# {cid}: pyscf analytic - finite difference = {np.sum(de * v) - num:.3e}", file=sys.stderr)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--fd", action="store_true")
    a = ap.parse_args()
    print("// pyscf 2.15.1 gradients with a field and point charges, written by tools/gen_pyscf_external_gradient_refs.py:")
    print("// {id, {[atom][xyz]}} nuclear, {id_mm, {[charge][xyz]}} on the point charges, hartree/bohr")
    for c in CASES:
        run(c, a.threads, a.fd)
