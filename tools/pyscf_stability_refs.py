"""pyscf references for the TiO and N2 cases of issue #20 in tests/test_solver.cpp ("slow-solver: TiO triplet, core
guess without ADIIS ...", "solver: N2 at 2.2 A, UHF with second order and stability_check ...", and the second run() in
"solver: stability analysis follows a saddle point at most twice ..."): UHF/def2-SVP, exact integrals, coordinates in
Angstrom, pyscf's internal stability analysis followed until it reports a stable solution.
    python tools/pyscf_stability_refs.py tio     TiO triplet at 1.620 A from the guesses minao, atom, 1e, huckel
    python tools/pyscf_stability_refs.py n2      N2 at 2.2 A from 8 starts (3 guesses, one antiferromagnetic, 4 random)
    python tools/pyscf_stability_refs.py o2      O2 singlet (Ms = 0) at 1.208 A, the same 8 kinds of start; RHF, triplet
Prints one "REF |" line per SCF; the numbers are copied into the tests and docs/conventions.md by hand.
Run with pyscf 2.15.1 on 2026-12-01 (Linux, 2 threads): TiO lowest -923.0939506922 (<S^2> 2.09233), N2 lowest
-108.6643743014 (2.89371), N2 minima -108.5536859839 (2.79475) and -108.5453106422 (2.85858), N2 RHF -108.1167004868."""
import sys
import numpy as np
from pyscf import gto, scf, lib

lib.num_threads(2)


def follow(mf, dm0, tag, maxcyc=12):
    mf.kernel(dm0)
    for i in range(maxcyc):
        mo, _, stable, _ = mf.stability(internal=True, external=False, return_status=True)
        s2 = mf.spin_square()[0]
        print("REF | %-34s | step %d | conv %d | E %.10f | S2 %.5f | stable %s" % (tag, i, mf.converged, mf.e_tot, s2, stable), flush=True)
        if stable:
            break
        mf.kernel(mf.make_rdm1(mo, mf.mo_occ))
    return mf.e_tot


def uhf(mol, newton=True):
    mf = scf.UHF(mol)
    mf.conv_tol = 1e-12
    mf.conv_tol_grad = 1e-7
    mf.max_cycle = 300
    mf.verbose = 0
    return mf.newton() if newton else mf


which = sys.argv[1]
if which == "tio":
    mol = gto.M(atom="Ti 0 0 0; O 0 0 1.620", basis="def2-svp", spin=2, verbose=0)
    res = {}
    for g in ["minao", "atom", "1e", "huckel"]:
        for newton in [True, False]:
            tag = "TiO %s %s" % (g, "newton" if newton else "diis")
            try:
                mf = uhf(mol, newton)
                res[tag] = follow(mf, mf.get_init_guess(mol, g), tag)
            except Exception as e:
                print("REF | %s FAILED %s" % (tag, e), flush=True)
    print("REF | TiO lowest %.10f" % min(res.values()))
elif which == "o2":
    # O2 at 1.208 A as a singlet (Ms = 0): the closed-shell solution is a saddle; the broken-symmetry UHF solution
    # lies below it (and above the triplet). Starts: the closed-shell guesses, an antiferromagnetic one, random spin
    mol = gto.M(atom="O 0 0 0; O 0 0 1.208", basis="def2-svp", spin=0, verbose=0)
    res = {}
    for g in ["minao", "atom", "1e"]:
        tag = "O2 singlet %s" % g
        mf = uhf(mol)
        res[tag] = follow(mf, mf.get_init_guess(mol, g), tag)
    mf = uhf(mol)
    dm = np.array(mf.get_init_guess(mol, "atom"))
    n = mol.nao // 2
    da, db = dm[0].copy(), dm[1].copy()
    tot = da + db
    da[:] = 0
    db[:] = 0
    da[:n, :n] = tot[:n, :n] * (5.0 / 8)
    db[:n, :n] = tot[:n, :n] * (3.0 / 8)
    da[n:, n:] = tot[n:, n:] * (3.0 / 8)
    db[n:, n:] = tot[n:, n:] * (5.0 / 8)
    res["O2 afm"] = follow(mf, np.array([da, db]), "O2 singlet afm")
    rng = np.random.default_rng(1)
    for k in range(4):
        mf = uhf(mol)
        dm = np.array(mf.get_init_guess(mol, "minao"))
        p = rng.normal(size=dm[0].shape) * 0.05
        p = p + p.T
        dm[0] += p
        dm[1] -= p
        tag = "O2 singlet random %d" % k
        res[tag] = follow(mf, dm, tag)
    print("REF | O2 singlet lowest %.10f" % min(res.values()))
    mr = scf.RHF(mol)
    mr.conv_tol = 1e-12
    mr.verbose = 0
    mr.kernel()
    print("REF | O2 RHF %.10f" % mr.e_tot)
    mt = uhf(gto.M(atom="O 0 0 0; O 0 0 1.208", basis="def2-svp", spin=2, verbose=0))
    follow(mt, None, "O2 triplet")
else:
    mol = gto.M(atom="N 0 0 0; N 0 0 2.2", basis="def2-svp", spin=0, verbose=0)
    res = {}
    for g in ["minao", "atom", "1e"]:
        tag = "N2 %s" % g
        mf = uhf(mol)
        res[tag] = follow(mf, mf.get_init_guess(mol, g), tag)
    # broken-symmetry starts: atomic quartets up/down, and random spin perturbations
    mf = uhf(mol)
    dm = mf.get_init_guess(mol, "atom")
    n = mol.nao // 2
    da, db = dm[0].copy(), dm[1].copy()
    tot = da + db
    da[:] = 0
    db[:] = 0
    da[:n, :n] = tot[:n, :n] * (5.0 / 7)
    db[:n, :n] = tot[:n, :n] * (2.0 / 7)
    da[n:, n:] = tot[n:, n:] * (2.0 / 7)
    db[n:, n:] = tot[n:, n:] * (5.0 / 7)
    res["N2 afm"] = follow(mf, np.array([da, db]), "N2 afm quartets")
    rng = np.random.default_rng(1)
    for k in range(4):
        mf = uhf(mol)
        dm = np.array(mf.get_init_guess(mol, "minao"))
        p = rng.normal(size=dm[0].shape) * 0.05
        p = p + p.T
        dm[0] += p
        dm[1] -= p
        tag = "N2 random %d" % k
        res[tag] = follow(mf, dm, tag)
    print("REF | N2 lowest %.10f" % min(res.values()))
    # the spin-symmetric (RHF) solution for comparison
    mr = scf.RHF(mol)
    mr.conv_tol = 1e-12
    mr.verbose = 0
    mr.kernel()
    print("REF | N2 RHF %.10f" % mr.e_tot)
