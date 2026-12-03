#!/usr/bin/env python3
"""pyscf references of tests/test_cc_t_density.cpp: the unrelaxed CCSD(T) one-particle density (pyscf 2.15.1, Linux).

Definition (the one dusk::cc implements with CCOptions::triples_density and the default triples_semicanonical):
  - Lagrangian L = E_CCSD(t) + E_(T)(t) + lambda * Omega(t); the Lambda equations have dE_(T)/dt as an extra source
    (pyscf: ccsd_t_lambda_slow for RHF, uccsd_t_lambda for UHF);
  - density = dL/df with the orbitals fixed (no orbital response), E_(T) the orbital-invariant (semicanonical) (T):
    it depends on the Fock matrix through the triples denominator, including the occupied-occupied and
    virtual-virtual off-diagonal elements, and through f_ia in the disconnected triples (pyscf:
    ccsd_t_rdm_slow / uccsd_t_rdm _gamma1_intermediates with for_grad=True; issue #46, tools/check_cc_t_invariance.py).
    Until issue #46 these references used for_grad=False (diagonal elements only).

Molecules: water (tests/ref/geom/water.xyz) RHF, water at NoSpherA2's / ORCA's geometry (tests/ref/geom/water_orca.xyz)
RHF, OH (O at origin, H at (0, 0, 0.9697) A, doublet) UHF, CH3 (planar, C-H 1.079 A, doublet) UHF; basis sets from
data/basis (spherical), exact integrals, tightly converged.
frozen=<n> freezes the n lowest canonical orbitals per spin; make_rdm1 fills them in as occupied (HF block).

Per case: E_HF, CCSD correlation energy, (T), dipole about the origin (a.u., nuclei included), the natural
occupation numbers per spin (eigenvalues of the MO-basis spin density, ascending) and, for the small RHF cases, the
absolute values of the alpha density in the canonical MO basis (row-major; MO phases drop out).

    python tools/gen_cc_t_refs.py            # prints a summary, writes tests/ref/cc_t_density.inc
"""
from pathlib import Path

import numpy as np
from pyscf import cc, gto, lib, scf
from pyscf.cc import ccsd_rdm, ccsd_t_lambda_slow, ccsd_t_rdm_slow, uccsd_rdm, uccsd_t_lambda, uccsd_t_rdm

ROOT = Path(__file__).resolve().parent.parent
BOHR_PER_ANGSTROM = 1.0 / 0.529177210903


def gbs(name, sym):
    lines = (ROOT / "data" / "basis" / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if len(s.split()) == 2 and s.split()[1] == "0" and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        out.append(["SPDFGHI".index(t.upper())] + [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(int(n))])
        i += 1 + int(n)
    return out


def geometry(name):
    if name == "oh":
        rows = [("O", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 0.9697))]
    elif name == "ch3":
        rows = [("C", (0.0, 0.0, 0.0)), ("H", (1.079, 0.0, 0.0)), ("H", (-0.5395, 0.934441, 0.0)), ("H", (-0.5395, -0.934441, 0.0))]
    else:
        lines = (ROOT / "tests" / "ref" / "geom" / f"{name}.xyz").read_text().splitlines()
        rows = [(t[0], tuple(map(float, t[1:4]))) for t in (s.split() for s in lines[2:2 + int(lines[0])])]
    return [(s, tuple(x * BOHR_PER_ANGSTROM for x in p)) for s, p in rows]


def solve(mf, uhf, frozen):
    """CCSD, (T), (T) Lambda and the CCSD(T) density of one mean field: energies and the MO-basis spin densities."""
    mycc = (cc.UCCSD if uhf else cc.CCSD)(mf, frozen=frozen)
    mycc.conv_tol, mycc.conv_tol_normt, mycc.max_cycle = 1e-12, 1e-10, 200
    mycc.kernel()
    assert mycc.converged
    e_t = mycc.ccsd_t()
    eris = mycc.ao2mo()
    lam, rdm, base = (uccsd_t_lambda, uccsd_t_rdm, uccsd_rdm) if uhf else (ccsd_t_lambda_slow, ccsd_t_rdm_slow, ccsd_rdm)
    conv, l1, l2 = lam.kernel(mycc, eris, mycc.t1, mycc.t2, max_cycle=200, tol=1e-10, verbose=0)
    assert conv
    # make_rdm1 of these modules has no for_grad argument: its two steps, MO basis, frozen orbitals included
    dm = base._make_rdm1(mycc, rdm._gamma1_intermediates(mycc, mycc.t1, mycc.t2, l1, l2, eris, for_grad=True), True)
    dm = [np.asarray(dm[0]), np.asarray(dm[1])] if uhf else [0.5 * np.asarray(dm)] * 2
    return mycc.e_corr, e_t, dm


def run(name, basis, uhf, spin, frozen):
    atoms = geometry(name)
    mol = gto.M(atom=atoms, unit="Bohr", basis={s: gbs(basis, s) for s in sorted({s for s, _ in atoms})}, spin=spin, cart=False, verbose=0)
    mf = (scf.UHF if uhf else scf.RHF)(mol)
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-9, 1e-14, 200
    mf.kernel()
    assert mf.converged
    e_corr, e_t, dm = solve(mf, uhf, frozen)
    C = mf.mo_coeff if uhf else [mf.mo_coeff] * 2
    D = [C[s] @ dm[s] @ C[s].T for s in range(2)]
    r = mol.intor("int1e_r")
    mu = -np.einsum("sij,xij->x", np.array(D), r) + sum(mol.atom_charge(i) * mol.atom_coord(i) for i in range(mol.natm))
    d = dict(name=name, basis=basis, frozen=frozen, e_hf=mf.e_tot, e_ccsd_corr=e_corr, e_t=e_t, mu=mu.tolist(),
             occ=[np.linalg.eigvalsh(0.5 * (dm[s] + dm[s].T)).tolist() for s in range(2)],
             trace=[float(np.trace(dm[s])) for s in range(2)], asym=max(float(np.abs(dm[s] - dm[s].T).max()) for s in range(2)),
             abs_mo=np.abs(0.5 * (dm[0] + dm[0].T)).ravel().tolist() if not uhf and mol.nao <= 30 else [])
    if not uhf and frozen == 0 and mol.nao <= 30:  # pyscf's two programs against each other: RHF route vs UHF route
        _, e_t_u, dm_u = solve(mf.to_uhf(), True, 0)
        d["rhf_vs_uhf"] = max(abs(e_t_u - e_t), float(np.abs(dm_u[0] - dm[0]).max()), float(np.abs(dm_u[1] - dm[1]).max()))
    return d


CASES = [  # molecule, basis, UHF, 2S, frozen core
    ("water", "def2-svp", False, 0, 0), ("water", "def2-svp", False, 0, 1), ("water_orca", "cc-pvdz", False, 0, 0),
    ("oh", "def2-svp", True, 1, 0), ("oh", "def2-svp", True, 1, 1),
    ("water", "def2-svpd", False, 0, 1), ("ch3", "def2-svp", True, 1, 1),
]


def fmt(v):
    return "{" + ", ".join("%.12f" % x for x in v) + "}"


if __name__ == "__main__":
    lib.num_threads(2)
    out = ["// generated by tools/gen_cc_t_refs.py with pyscf %s: do not edit" % __import__("pyscf").__version__,
           "// {molecule, basis, frozen core, E_HF, E_CCSD corr, E_(T), dipole, natural occupations alpha, beta, |gamma_MO| alpha}"]
    for name, basis, uhf, spin, frozen in CASES:
        d = run(name, basis, uhf, spin, frozen)
        print(name, basis, "frozen", frozen)
        for k in ("e_hf", "e_ccsd_corr", "e_t", "mu", "trace", "asym", "rhf_vs_uhf"):
            if k in d:
                print("  %-11s" % k, d[k] if isinstance(d[k], list) else ("%.3e" if k in ("asym", "rhf_vs_uhf") else "%.10f") % d[k])
        out.append('{"%s", "%s", %d, %.12f, %.12f, %.12f, %s,\n %s,\n %s,\n %s},' % (
            name, basis, frozen, d["e_hf"], d["e_ccsd_corr"], d["e_t"], fmt(d["mu"]), fmt(d["occ"][0]), fmt(d["occ"][1]), fmt(d["abs_mo"])))
    (ROOT / "tests" / "ref" / "cc_t_density.inc").write_text("\n".join(out) + "\n")
