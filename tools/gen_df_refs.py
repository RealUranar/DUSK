"""pyscf references for DUSK's density-fitted correlation energies (issue #10, stage 4; tests/test_local.cpp).

RHF with exact integrals (tight), then with every correlation integral fitted in DUSK's own auxiliary basis file
(data/basis/def2-svp-rifit.gbs, read with pyscf's Gaussian94 parser so that both programs fit with the same functions):
  DF-MP2      pyscf.mp.dfmp2
  DF-CCSD     pyscf.cc.dfccsd.RCCSD (all integral blocks from the fitted three-index tensor), DF-(T) via its ccsd_t
and the exact MP2 / CCSD for the size of the fitting error. Writes tests/ref/df_corr_pyscf.txt.
Usage (pyscf 2.15.1): python tools/gen_df_refs.py   (from the repository root)
"""
import os
import sys

import pyscf
from pyscf import cc, df, gto, mp, scf
from pyscf.cc import dfccsd
from pyscf.gto.basis import parse_gaussian

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AUX = os.path.join(ROOT, "data", "basis", "def2-svp-rifit.gbs")
CASES = [("water", "water.xyz", 1), ("water dimer", "water_dimer.xyz", 2)]


def read_xyz(name):
    with open(os.path.join(ROOT, "tests", "ref", "geom", name)) as f:
        lines = f.read().splitlines()
    n = int(lines[0])
    return "\n".join(lines[2:2 + n])


def main():
    out = ["# pyscf %s, def2-SVP RHF (exact), correlation fitted with data/basis/def2-svp-rifit.gbs" % pyscf.__version__,
           "# case nfc naux e_hf e_dfmp2 e_dfccsd e_dft e_mp2_exact e_ccsd_exact"]
    for label, xyz, nfc in CASES:
        mol = gto.M(atom=read_xyz(xyz), basis="def2-svp", unit="Angstrom", verbose=0)
        aux = {s: parse_gaussian.load(AUX, s) for s in set(mol.elements)}
        mf = scf.RHF(mol)
        # 1e-13 / 1e-10 (the first setting) did not converge for the water dimer in pyscf
        mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-12, 1e-8, 200
        mf.kernel()
        assert mf.converged
        auxmol_df = df.DF(mol, auxbasis=aux)
        naux = auxmol_df.get_naoaux()

        m = mp.dfmp2.DFMP2(mf, frozen=nfc)
        m.with_df = df.DF(mol, auxbasis=aux)
        e_dfmp2 = m.kernel()[0]

        c = dfccsd.RCCSD(mf, frozen=nfc)
        c.with_df = df.DF(mol, auxbasis=aux)
        c.conv_tol, c.conv_tol_normt, c.max_cycle = 1e-12, 1e-10, 200
        e_dfccsd = c.kernel()[0]
        assert c.converged
        e_dft = c.ccsd_t()

        e_mp2 = mp.MP2(mf, frozen=nfc).kernel()[0]
        ce = cc.CCSD(mf, frozen=nfc)
        ce.conv_tol, ce.conv_tol_normt, ce.max_cycle = 1e-12, 1e-10, 200
        e_ccsd = ce.kernel()[0]
        line = "%s|%d|%d|%.12f|%.12f|%.12f|%.12f|%.12f|%.12f" % (label, nfc, naux, mf.e_tot, e_dfmp2, e_dfccsd, e_dft, e_mp2, e_ccsd)
        print(line)
        out.append(line)
    with open(os.path.join(ROOT, "tests", "ref", "df_corr_pyscf.txt"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    sys.exit(main())
