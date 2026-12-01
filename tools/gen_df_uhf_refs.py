"""pyscf references for DUSK's density-fitted open-shell correlation energies (issue #10, stage 5c; tests/test_local.cpp).

UHF with exact integrals (tight), then with every correlation integral fitted in DUSK's own auxiliary basis file
(data/basis/def2-svp-rifit.gbs, read with pyscf's Gaussian94 parser so that both programs fit with the same functions):
  DF-UMP2     pyscf.mp.dfump2.DFUMP2
  DF-UCCSD    pyscf.cc.dfuccsd.UCCSD, DF-(T) via its ccsd_t
and the exact UMP2 / UCCSD / (T) for the size of the fitting error. One frozen core orbital per spin.
Writes tests/ref/df_uhf_pyscf.txt.
Usage (pyscf 2.15.1): python tools/gen_df_uhf_refs.py   (from the repository root)
"""
import os
import sys

import pyscf
from pyscf import cc, df, gto, mp, scf
from pyscf.cc import dfuccsd
from pyscf.gto.basis import parse_gaussian
from pyscf.mp import dfump2

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AUX = os.path.join(ROOT, "data", "basis", "def2-svp-rifit.gbs")
# the geometries of tests/test_cc.cpp (OH) and tests/common.hpp (CH3), Angstrom
CASES = [
    ("OH", "O 0 0 0; H 0 0 0.9697", 1),
    ("CH3", "C 0 0 0; H 1.079 0 0; H -0.5395 0.934441 0; H -0.5395 -0.934441 0", 1),
]


def main():
    out = ["# pyscf %s, def2-SVP UHF doublets (exact), correlation fitted with data/basis/def2-svp-rifit.gbs, frozen core per spin"
           % pyscf.__version__,
           "# case nfc naux e_hf e_dfmp2 e_dfccsd e_dft e_mp2_exact e_ccsd_exact e_t_exact"]
    for label, atom, nfc in CASES:
        mol = gto.M(atom=atom, basis="def2-svp", unit="Angstrom", spin=1, verbose=0)
        aux = {s: parse_gaussian.load(AUX, s) for s in set(mol.elements)}
        mf = scf.UHF(mol)
        mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-12, 1e-8, 200
        mf.kernel()
        assert mf.converged
        naux = df.DF(mol, auxbasis=aux).get_naoaux()

        m = dfump2.DFUMP2(mf, frozen=nfc)
        m.with_df = df.DF(mol, auxbasis=aux)
        e_dfmp2 = m.kernel()[0]

        c = dfuccsd.UCCSD(mf, frozen=nfc)
        c.with_df = df.DF(mol, auxbasis=aux)
        c.conv_tol, c.conv_tol_normt, c.max_cycle = 1e-12, 1e-10, 200
        e_dfccsd = c.kernel()[0]
        assert c.converged
        e_dft = c.ccsd_t()

        e_mp2 = mp.UMP2(mf, frozen=nfc).kernel()[0]
        ce = cc.UCCSD(mf, frozen=nfc)
        ce.conv_tol, ce.conv_tol_normt, ce.max_cycle = 1e-12, 1e-10, 200
        e_ccsd = ce.kernel()[0]
        assert ce.converged
        e_t = ce.ccsd_t()
        line = "%s|%d|%d|%.12f|%.12f|%.12f|%.12f|%.12f|%.12f|%.12f" % (label, nfc, naux, mf.e_tot, e_dfmp2, e_dfccsd, e_dft, e_mp2,
                                                                     e_ccsd, e_t)
        print(line, flush=True)
        out.append(line)
    with open(os.path.join(ROOT, "tests", "ref", "df_uhf_pyscf.txt"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    sys.exit(main())
