#!/usr/bin/env python3
"""Issue #46: which unrelaxed CCSD(T) density is the fixed-orbital derivative of the CCSD(T) energy? (pyscf only.)

Two candidate densities (pyscf ccsd_t_rdm_slow.make_rdm1):
  for_grad=False  (T) adds only the Fock diagonal (denominator) and f_ia: the derivative of the canonical (T) formula
                  evaluated with the diagonal of f + V (what dusk::cc gave before issue #46);
  for_grad=True   (T) also adds the occupied-occupied and virtual-virtual off-diagonal blocks.

Arbiter: the energy E(x) of H + x V with the HF orbitals of x = 0 kept, CCSD solved with the full Fock matrix f + x V
(CCSD is invariant to occupied-occupied and virtual-virtual rotations), and (T) evaluated
  semicanonical: in the basis that diagonalises the occupied-occupied and the virtual-virtual blocks of f + x V
                 (the orbital-invariant (T); f_ia stays in the disconnected triples), or
  diagonal:      with the canonical formula and the diagonal of f + x V (not invariant to those rotations).
dE/dx by central differences (two steps, Richardson) is compared with Tr(D V) of both densities, for
  V_oovv: a random symmetric MO matrix with only occupied-occupied and virtual-virtual off-diagonal elements,
  V_z:    the z component of the position operator (all blocks).
Also: the natural occupations and |gamma_MO| of both densities against ORCA 6.1 AUTOCI-CCSD(T) (unrelaxed, cc-pVDZ, all
electrons, NoRI) when its orca_2json export is given, and the ORCA occupations written to tests/ref/cc_t_orca_autoci.inc.

    python tools/check_cc_t_invariance.py [path/to/water_ccsdt_autoci.json]
"""
import json
import sys
from pathlib import Path

import numpy as np
from pyscf import cc, gto, lib, scf
from pyscf.cc import ccsd_rdm, ccsd_t_lambda_slow, ccsd_t_rdm_slow, ccsd_t_slow

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
from gen_cc_t_refs import BOHR_PER_ANGSTROM, gbs  # noqa: E402

# NoSpherA2 tests/ccsd_water/water.xyz (= the ORCA input), angstrom
WATER = [("O", (0.0, 0.0, 0.1173)), ("H", (0.0, 0.7572, -0.4692)), ("H", (0.0, -0.7572, -0.4692))]


def mean_field():
    atoms = [(s, tuple(x * BOHR_PER_ANGSTROM for x in p)) for s, p in WATER]
    mol = gto.M(atom=atoms, unit="Bohr", basis={s: gbs("cc-pvdz", s) for s in ("O", "H")}, cart=False, verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-13, 1e-10, 1e-14, 200
    mf.kernel()
    assert mf.converged
    return mol, mf


def tight(mycc):
    mycc.conv_tol, mycc.conv_tol_normt, mycc.max_cycle = 1e-13, 1e-11, 300
    return mycc


def energy(mf, vmo, x, semicanonical):
    """E_HF + E_CCSD,c + E_(T) of H + x V at the HF orbitals of x = 0 (see the docstring)."""
    n, nocc = vmo.shape[0], mf.mol.nelectron // 2
    f = np.diag(mf.mo_energy) + x * vmo
    u = np.eye(n)
    if semicanonical:
        for b in (slice(0, nocc), slice(nocc, n)):
            u[b, b] = np.linalg.eigh(f[b, b])[1]
    c = mf.mo_coeff @ u
    mycc = tight(cc.CCSD(mf, mo_coeff=c))
    eris = mycc.ao2mo(c)
    eris.fock = u.T @ f @ u
    eris.mo_energy = eris.fock.diagonal().copy()
    mycc.kernel(eris=eris)
    assert mycc.converged
    e_t = ccsd_t_slow.kernel(mycc, eris, mycc.t1, mycc.t2, verbose=0)
    return mf.e_tot + 2 * x * np.trace(vmo[:nocc, :nocc]) + mycc.e_corr, e_t


def derivative(mf, vmo, semicanonical, h=2e-3):
    def e(x):
        a, b = energy(mf, vmo, x, semicanonical)
        return np.array([a, a + b])
    d1 = (e(h) - e(-h)) / (2 * h)
    d2 = (e(h / 2) - e(-h / 2)) / h
    return (4 * d2 - d1) / 3  # [dE_CCSD/dx, dE_CCSD(T)/dx]


def main():
    lib.num_threads(2)
    mol, mf = mean_field()
    n, nocc = mf.mo_coeff.shape[1], mol.nelectron // 2
    mycc = tight(cc.CCSD(mf))
    mycc.kernel()
    e_t = mycc.ccsd_t()
    eris = mycc.ao2mo()
    conv, l1, l2 = ccsd_t_lambda_slow.kernel(mycc, eris, mycc.t1, mycc.t2, max_cycle=300, tol=1e-11, verbose=0)
    assert conv
    dm = {g: ccsd_rdm._make_rdm1(mycc, ccsd_t_rdm_slow._gamma1_intermediates(mycc, mycc.t1, mycc.t2, l1, l2, eris, for_grad=g), True)
          for g in (False, True)}
    dm = {g: 0.5 * (d + d.T) for g, d in dm.items()}
    l1c, l2c = mycc.solve_lambda(eris=eris)
    dm_ccsd = mycc.make_rdm1(l1=l1c, l2=l2c)
    occ = {g: np.linalg.eigvalsh(d)[::-1] for g, d in dm.items()}
    print("E_HF %.10f  E_CCSD,c %.10f  E_(T) %.10f" % (mf.e_tot, mycc.e_corr, e_t))
    print("for_grad True vs False: max |occupation diff| %.2e, max |gamma_MO diff| %.2e"
          % (np.abs(occ[True] - occ[False]).max(), np.abs(dm[True] - dm[False]).max()))
    print("smallest occupations: for_grad=False %.4e  for_grad=True %.4e" % (occ[False][-1], occ[True][-1]))

    rng = np.random.default_rng(46)
    v_oovv = rng.standard_normal((n, n)) * 0.1
    v_oovv = v_oovv + v_oovv.T
    v_oovv[:nocc, nocc:] = v_oovv[nocc:, :nocc] = 0
    np.fill_diagonal(v_oovv, 0)
    v_z = mf.mo_coeff.T @ mol.intor("int1e_r")[2] @ mf.mo_coeff
    for name, v in (("V_oovv", v_oovv), ("V_z", v_z)):
        semi, diag = derivative(mf, v, True), derivative(mf, v, False)
        tr = {g: float(np.einsum("pq,pq", dm[g], v)) for g in dm}
        tr_ccsd = float(np.einsum("pq,pq", dm_ccsd, v))
        print("%s: dE_CCSD/dx FD semicanonical %.10f, FD diagonal %.10f, Tr(D_CCSD V) %.10f" % (name, semi[0], diag[0], tr_ccsd))
        print("%s: dE_CCSD(T)/dx FD semicanonical %.10f  FD diagonal %.10f" % (name, semi[1], diag[1]))
        for g in (True, False):
            print("   Tr(D V) for_grad=%-5s %.10f   - FD semicanonical %.2e   - FD diagonal %.2e"
                  % (g, tr[g], tr[g] - semi[1], tr[g] - diag[1]))

    if len(sys.argv) > 1:
        js = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8", errors="replace"))["Molecule"]
        c = np.array([m["MOCoefficients"] for m in js["MolecularOrbitals"]["MOs"]]).T  # [ao][mo]
        e_orca = np.array([m["OrbitalEnergy"] for m in js["MolecularOrbitals"]["MOs"]])
        d_ao = np.array(js["Densities"]["autocipur"])
        ci = np.linalg.inv(c)
        d_mo = ci @ d_ao @ ci.T  # C^T S D S C with S = (C C^T)^-1
        occ_orca = np.linalg.eigvalsh(0.5 * (d_mo + d_mo.T))[::-1]
        print("ORCA: max |orbital energy - pyscf| %.2e, trace %.10f" % (np.abs(e_orca - mf.mo_energy).max(), np.trace(d_mo)))
        for g in (True, False):
            k = int(np.argmax(np.abs(occ[g] - occ_orca)))
            print("ORCA vs pyscf for_grad=%-5s: max |occupation diff| %.2e (orbital %d of %d, ORCA %.6e), max ||gamma_MO| diff| %.2e"
                  % (g, abs(occ[g][k] - occ_orca[k]), k + 1, n, occ_orca[k], np.abs(np.abs(d_mo) - np.abs(dm[g])).max()))
        out = ["// generated by tools/check_cc_t_invariance.py from ORCA 6.1 AUTOCI-CCSD(T) unrelaxed density",
               "// (NoSpherA2 tests/ccsd_water/water_ccsdt_autoci.json): water cc-pVDZ, all electrons, spin-summed natural",
               "// occupations in descending order. Do not edit.",
               "{" + ", ".join("%.12e" % x for x in occ_orca) + "}"]
        (ROOT / "tests" / "ref" / "cc_t_orca_autoci.inc").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
