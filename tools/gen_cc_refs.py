#!/usr/bin/env python3
"""pyscf references of tests/test_cc.cpp (Linux; pyscf has no Windows build; pyscf 2.15.1).

Water (tests/ref/geom/water.xyz) RHF and OH (O at origin, H at (0, 0, 0.9697) A, doublet) UHF, def2-SVP from data/basis
(spherical), exact integrals, tightly converged. Per case and frozen_core in (0, 1): E_HF, CCSD correlation energy, (T),
and the dipole of the unrelaxed CCSD density about the origin (atomic units, nuclei included, electrons negative).

frozen=<n> on the CCSD object freezes the n lowest canonical HF orbitals per spin (O 1s). make_rdm1() (Lambda equations
solved first) returns the one-particle density in the full MO basis; with its default with_frozen=True the frozen
occupied orbitals are filled in as doubly occupied (HF block, 1 per spin orbital), so the result is the complete
unrelaxed density, which is back-transformed with the full mo_coeff. (T) is computed on the same frozen space.

    python tools/gen_cc_refs.py
"""
from pathlib import Path

import numpy as np
from pyscf import cc, gto, lib, scf

ROOT = Path(__file__).resolve().parent.parent
BOHR_PER_ANGSTROM = 1.0 / 0.529177210903


def gbs(name, sym):
    lines = (ROOT / "data" / "basis" / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split()[1:] == ["0"] and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        out.append(["SPDFGHI".index(t.upper())] + [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(int(n))])
        i += 1 + int(n)
    return out


def geometry(name):
    if name == "oh":
        rows = [("O", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 0.9697))]
    else:
        lines = (ROOT / "tests" / "ref" / "geom" / f"{name}.xyz").read_text().splitlines()
        rows = [(t[0], tuple(map(float, t[1:4]))) for t in (s.split() for s in lines[2:2 + int(lines[0])])]
    return [(s, tuple(x * BOHR_PER_ANGSTROM for x in p)) for s, p in rows]


def run(name, uhf, spin, frozen):
    atoms = geometry(name)
    syms = sorted({s for s, _ in atoms})
    mol = gto.M(atom=atoms, unit="Bohr", basis={s: gbs("def2-svp", s) for s in syms}, spin=spin, cart=False, verbose=0)
    mf = (scf.UHF if uhf else scf.RHF)(mol)
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-9, 1e-14, 200
    mf.kernel()
    assert mf.converged
    mycc = (cc.UCCSD if uhf else cc.CCSD)(mf, frozen=frozen)
    mycc.conv_tol, mycc.conv_tol_normt, mycc.max_cycle = 1e-12, 1e-10, 200
    mycc.kernel()
    assert mycc.converged
    e_t = mycc.ccsd_t()
    mycc.solve_lambda()
    assert mycc.converged_lambda
    dm = mycc.make_rdm1()  # MO basis, frozen orbitals included
    if uhf:
        D = [mf.mo_coeff[s] @ dm[s] @ mf.mo_coeff[s].T for s in range(2)]
    else:
        D = [0.5 * mf.mo_coeff @ dm @ mf.mo_coeff.T] * 2
    S = mol.intor("int1e_ovlp")
    r = mol.intor("int1e_r")  # electronic dipole operator without the charge, origin (0, 0, 0)
    mu = -np.einsum("sij,xij->x", np.array(D), r) + sum(mol.atom_charge(i) * mol.atom_coord(i) for i in range(mol.natm))
    trace = [float(np.sum(D[s] * S)) for s in range(2)]
    return dict(e_hf=mf.e_tot, e_ccsd_corr=mycc.e_corr, e_t=e_t, mu=mu.tolist(), trace=trace, nelec=list(mol.nelec))


# stored all-electron values of tests/test_cc.cpp (E_HF, E_CCSD,c, E_(T), dipole)
STORED = {"water": (-75.9609698336, -0.2129908408, -0.0030095207, [0, 0, -0.79951681]),
          "oh": (-75.3251084180, -0.1651718224, -0.0017769626, [0, 0, 0.68818437])}

if __name__ == "__main__":
    lib.num_threads(2)
    print("pyscf", __import__("pyscf").__version__)
    for name, uhf, spin in (("water", False, 0), ("oh", True, 1)):
        for frozen in (0, 1):
            d = run(name, uhf, spin, frozen)
            print(name, "frozen", frozen)
            for k, v in d.items():
                print("  %-11s" % k, v if isinstance(v, list) else "%.10f" % v)
            if frozen == 0:
                e = STORED[name]
                dev = max(abs(d["e_hf"] - e[0]), abs(d["e_ccsd_corr"] - e[1]), abs(d["e_t"] - e[2]), *(abs(a - b) for a, b in zip(d["mu"], e[3])))
                print("  max deviation from the stored all-electron reference (limited by its printed digits): %.2e" % dev)
