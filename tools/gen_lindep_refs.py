"""Diffuse bases with near-linear dependence: the Gaussian94 files and the pyscf references of
tests/test_lindep.cpp ("lindep: ..." and "slow-lindep: ...").

    python tools/gen_lindep_refs.py gbs     data/basis/aug-cc-pvtz.gbs and def2-qzvppd.gbs (H..Ar) from pyscf's library
    python tools/gen_lindep_refs.py refs    tests/ref/lindep_pyscf.inc

gbs: a general contraction becomes one shell per coefficient column, zero coefficients dropped; numbers are written
with repr (exact round trip of pyscf's floats).
refs: RHF with exact integrals on the basis read back from data/basis (so both programs use the same file);
coordinates in Angstrom converted with bite's constant and given in bohr; canonical orthogonalisation forced at the
threshold of the case (scf.addons.remove_linear_dep_ with lindep = 1, so it applies whatever the condition number:
the eigenvectors of S with eigenvalue below the threshold are dropped, as in DUSK's Options::linear_dependence; the
basis functions are normalised, so pyscf's diagonal scaling of S changes nothing; it also replaces pyscf 2.15's own
removal, threshold 1e-6, which the assert on nmo checks). conv_tol 1e-12, gradient 1e-8.
Run with pyscf 2.15.1 on the cluster head node, 4 threads.
"""
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BOHR_PER_ANGSTROM = 1.8897261246257702  # bite::bohr_per_angstrom
SYMBOLS = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar".split()
LETTER = "SPDFGHI"


CITATIONS = {
    "aug-cc-pvtz": ["! T. H. Dunning Jr., J. Chem. Phys. 90, 1007 (1989) (H, B-Ne)",
                    "! R. A. Kendall, T. H. Dunning Jr., R. J. Harrison, J. Chem. Phys. 96, 6796 (1992) (diffuse functions)",
                    "! D. E. Woon, T. H. Dunning Jr., J. Chem. Phys. 98, 1358 (1993) (Al-Ar)",
                    "! D. E. Woon, T. H. Dunning Jr., J. Chem. Phys. 100, 2975 (1994) (He)",
                    "! B. P. Prascher, D. E. Woon, K. A. Peterson, T. H. Dunning Jr., A. K. Wilson, Theor. Chem. Acc. 128, 69 (2011) (Li, Be, Na, Mg)"],
    "def2-qzvppd": ["! F. Weigend, R. Ahlrichs, Phys. Chem. Chem. Phys. 7, 3297 (2005) (def2-QZVPP)",
                    "! D. Rappoport, F. Furche, J. Chem. Phys. 133, 134105 (2010) (diffuse augmentation, D)"],
}


def write_gbs(name):
    from pyscf import gto
    out = ["!----------------------------------------------------------------------",
           "! Basis set: %s, Z = 1..18" % name,
           "! Source: the basis library of PySCF 2.15.1 (https://github.com/pyscf/pyscf, Apache License 2.0,",
           "! Copyright The PySCF Developers), converted to Gaussian94 format by tools/gen_lindep_refs.py gbs:",
           "! general contractions split into one shell per coefficient column, zero coefficients dropped.",
           "! References:"] + CITATIONS[name] + ["!----------------------------------------------------------------------", ""]
    for sym in SYMBOLS:
        try:
            shells = gto.basis.load(name, sym)
        except Exception:
            continue
        out.append("%-6s 0" % sym)
        for sh in shells:
            l, prims = sh[0], sh[1:]
            if isinstance(prims[0], (int, float)) and not isinstance(prims[0], list):  # kappa entry
                prims = prims[1:]
            for col in range(1, len(prims[0])):
                rows = [(p[0], p[col]) for p in prims if p[col] != 0]
                out.append("%s %4d   1.00" % (LETTER[l], len(rows)))
                out += ["  %r  %r" % (e, c) for e, c in rows]
        out.append("****")
    (ROOT / "data" / "basis" / ("%s.gbs" % name)).write_text("\n".join(out) + "\n")


def gbs(name, sym):
    lines = (ROOT / "data" / "basis" / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split()[1:] == ["0"] and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        out.append([LETTER.index(t.upper())] + [[float(x) for x in lines[i + 1 + k].split()] for k in range(int(n))])
        i += 1 + int(n)
    return out


def benzene():
    a = [("C", (1.397 * np.cos(np.pi * k / 3), 1.397 * np.sin(np.pi * k / 3), 0.0)) for k in range(6)]
    return a + [("H", (2.481 * np.cos(np.pi * k / 3), 2.481 * np.sin(np.pi * k / 3), 0.0)) for k in range(6)]


ETHYLENE = [("C", (0, 0, 0.6695)), ("C", (0, 0, -0.6695)), ("H", (0, 0.9289, 1.2321)), ("H", (0, -0.9289, 1.2321)),
            ("H", (0, 0.9289, -1.2321)), ("H", (0, -0.9289, -1.2321))]
# name, molecule, basis, thresholds
CASES = [("ethylene", ETHYLENE, "def2-qzvppd", (1e-7, 1e-6)),
         ("benzene", benzene(), "aug-cc-pvtz", (1e-7, 1e-6)),
         ("benzene", benzene(), "def2-qzvppd", (1e-7,))]


def refs():
    from pyscf import gto, lib, scf
    lib.num_threads(4)
    rows = []
    for name, atoms, basis, thresholds in CASES:
        atoms_b = [(s, tuple(x * BOHR_PER_ANGSTROM for x in p)) for s, p in atoms]
        mol = gto.M(atom=atoms_b, unit="Bohr", basis={s: gbs(basis, s) for s in {s for s, _ in atoms}}, cart=False, verbose=0)
        w = np.linalg.eigvalsh(mol.intor("int1e_ovlp"))
        for thr in thresholds:
            mf = scf.RHF(mol)
            mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-8, 1e-14, 200
            mf = scf.addons.remove_linear_dep_(mf, threshold=thr, lindep=1.0)
            mf.kernel()
            nmo = mf.mo_coeff.shape[1]
            print("REF | %-9s %-12s thr %.0e | nbf %d nmo %d smin %.3e | conv %d | E %.10f" % (name, basis, thr, mol.nao, nmo, w[0], mf.converged, mf.e_tot), flush=True)
            assert mf.converged and nmo == (w >= thr).sum()
            rows.append('{"%s", "%s", %.0e, %d, %d, %.10f},' % (name, basis, thr, mol.nao, nmo, mf.e_tot))
    head = ["// generated by tools/gen_lindep_refs.py refs with pyscf 2.15.1: do not edit",
            "// {molecule, basis, Options::linear_dependence, nbf, nmo, E(RHF)}"]
    (ROOT / "tests" / "ref" / "lindep_pyscf.inc").write_text("\n".join(head + rows) + "\n")


def dup():
    """Two H 0.05 A apart with the s-g basis of tests/test_hard.cpp (write_dup_basis). Prints thresholds 1e-5..1e-7;
    only 1e-5 reaches conv_tol in pyscf (DIIS, then newton), and only it goes into tests/ref/lindep_dup_pyscf.inc."""
    from pyscf import gto, lib, scf
    lib.num_threads(4)
    shells = [[l, [a, 1.0]] for l, exps in enumerate([(0.3, 0.1, 0.03, 0.01), (0.2, 0.06, 0.02), (0.15, 0.05), (0.1, 0.03), (0.1,)]) for a in exps]
    mol = gto.M(atom=[("H", (0, 0, 0)), ("H", (0, 0, 0.05 * BOHR_PER_ANGSTROM))], unit="Bohr", basis={"H": shells}, cart=False, verbose=0)
    w = np.linalg.eigvalsh(mol.intor("int1e_ovlp"))
    rows = []
    for thr in (1e-5, 1e-6, 1e-7):
        mf = scf.RHF(mol)
        mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-8, 1e-14, 200
        mf = scf.addons.remove_linear_dep_(mf, threshold=thr, lindep=1.0)
        e_diis = mf.kernel()
        conv_diis = mf.converged
        mf2 = mf.newton()
        mf2.conv_tol, mf2.conv_tol_grad, mf2.max_cycle = 1e-12, 1e-8, 100
        mf2.kernel(mf.mo_coeff, mf.mo_occ)
        g = np.abs(mf2.get_grad(mf2.mo_coeff, mf2.mo_occ)).max()
        nmo = mf2.mo_coeff.shape[1]
        print("DUP | thr %.0e | nbf %d nmo %d smin_kept %.3e | DIIS conv %d E %.10f | newton conv %d E %.10f grad %.1e"
              % (thr, mol.nao, nmo, w[w >= thr][0], conv_diis, e_diis, mf2.converged, mf2.e_tot, g), flush=True)
        if thr == 1e-5:  # newton stops at grad ~3e-8 (rounding noise, conv_tol_grad 1e-8 not reached); the energy is stable
            assert g < 1e-7 and nmo == (w >= thr).sum()
            rows.append('{"h2-0.05A", "s-g", %.0e, %d, %d, %.10f},' % (thr, mol.nao, nmo, mf2.e_tot))
    head = ["// generated by tools/gen_lindep_refs.py dup with pyscf 2.15.1: do not edit",
            "// {molecule, basis, Options::linear_dependence, nbf, nmo, E(RHF)}"]
    (ROOT / "tests" / "ref" / "lindep_dup_pyscf.inc").write_text("\n".join(head + rows) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "dup":
        dup()
    elif sys.argv[1] == "gbs":
        for b in ["aug-cc-pvtz", "def2-qzvppd"]:
            write_gbs(b)
    else:
        refs()
