#!/usr/bin/env python3
"""pyscf references of tests/test_ci.cpp: CASCI / FCI energies, <S^2>, RDM1 and RDM2 (pyscf 2.15.1, Linux).

Definition (the one dusk::ci implements): orbitals of a converged SCF (RHF, or ROHF for one case), the first
`frozen` columns doubly occupied, the next `nact` active, `nelec` active electrons with na - nb = spin; the lowest
`nroots` eigenstates of the active-space Hamiltonian at that Ms (mcscf.CASCI with fci.direct_spin1, every S >= Ms).
RDMs in pyscf's convention (make_rdm12s): dm1[s][t,u] = <t+ u> of spin s, dm2[t,u,v,w] = <t+ v+ w u> (aa, ab, bb).

Orbital phases: the MO-basis RDMs are compared with the sign of every active orbital fixed by phi_t(R0) > 0 at the
generic point R0 (bohr); the generator checks |phi_t(R0)| > 1e-3. MO-basis RDMs are written only where the orbitals
are unique (non-degenerate RHF orbitals); every case also has the invariants: energies, <S^2>, natural occupations
(descending), alpha and beta density at POINTS (core included), and the active-space pair densities
P(r1, r2) = sum dm2_tuvw phi_t(r1) phi_u(r1) phi_v(r2) phi_w(r2) (spin-summed and alpha-beta) at PAIRS.
For FCI cases these are independent of the orbitals (also of RHF vs ROHF orbitals).

Davidson: conv_tol 1e-14, conv_tol_residual 1e-10, two extra roots; spaces up to 4000 determinants are also
diagonalised exactly (H from contract_2e on unit vectors): energies must agree to 1e-10, and the RDMs are those of
the exact eigenvectors (pyscf's Davidson vectors were up to 2.5e-8 off in the RDMs of water_fci_sto3g).

    python tools/gen_ci_refs.py       # prints a summary, writes tests/ref/ci_pyscf.inc
"""
from pathlib import Path

import numpy as np
from pyscf import ao2mo, fci, gto, lib, mcscf, scf

ROOT = Path(__file__).resolve().parent.parent
BOHR_PER_ANGSTROM = 1.0 / 0.529177210903
R0 = (0.41, 0.27, 0.13)
POINTS = [(0.1, 0.2, 0.3), (0.5, -0.4, 1.0), (-0.7, 0.9, -0.6)]
PAIRS = [(0, 1), (1, 2), (2, 2), (0, 0)]


def gbs(name, sym):
    lines = (ROOT / "data" / "basis" / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if len(s.split()) == 2 and s.split()[1] == "0" and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        rows = [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(int(n))]
        if t.upper() == "SP":  # Pople shells (sto-3g): an s and a p shell with shared exponents
            out += [[0] + [r[:2] for r in rows], [1] + [[r[0], r[2]] for r in rows]]
        else:
            out.append(["SPDFGHI".index(t.upper())] + rows)
        i += 1 + int(n)
    return out


GEOM = {  # angstrom; water = tests/common.hpp water()
    "water": [("O", (0, 0, 0.117790)), ("H", (0, 0.755453, -0.471161)), ("H", (0, -0.755453, -0.471161))],
    "lih": [("Li", (0, 0, 0)), ("H", (0, 0, 1.6))],
    "ch2": [("C", (0, 0, 0)), ("H", (0, 0.99231, -0.42121)), ("H", (0, -0.99231, -0.42121))],
}

# name, molecule, basis, reference spin of the SCF (2S, ROHF if > 0), frozen, nact, nelec, CI spin (na - nb), nroots, MO-basis RDMs
CASES = [
    ("water_cas66", "water", "cc-pvdz", 0, 2, 6, 6, 0, 3, True),
    ("water_cas66_triplet", "water", "cc-pvdz", 0, 2, 6, 6, 2, 2, True),
    ("water_fci_sto3g", "water", "sto-3g", 0, 0, 7, 10, 0, 4, True),
    ("water_cas812", "water", "cc-pvdz", 0, 1, 12, 8, 0, 2, False),
    ("lih_fci", "lih", "cc-pvdz", 0, 0, 19, 4, 0, 2, False),
    ("ch2_fci_rhf_triplet", "ch2", "sto-3g", 0, 0, 7, 8, 2, 2, True),
    ("ch2_fci_rohf_triplet", "ch2", "sto-3g", 2, 0, 7, 8, 2, 2, False),
]


def run(name, molname, basis, ref_spin, frozen, nact, nelec, spin, nroots, mo_rdms):
    atoms = [(s, tuple(x * BOHR_PER_ANGSTROM for x in p)) for s, p in GEOM[molname]]
    mol = gto.M(atom=atoms, unit="Bohr", basis={s: gbs(basis, s) for s in sorted({s for s, _ in atoms})}, spin=ref_spin,
                cart=False, verbose=0)
    mf = (scf.ROHF if ref_spin else scf.RHF)(mol)
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-9, 1e-14, 200
    mf.kernel()
    assert mf.converged
    C = mf.mo_coeff
    eps = mf.mo_energy
    for b in (frozen, frozen + nact):  # orbital gaps at the active-space boundaries: the space must be unique
        if 0 < b < len(eps):
            assert eps[b] - eps[b - 1] > 1e-3, (name, b, eps[b - 1], eps[b])
    na, nb = (nelec + spin) // 2, (nelec - spin) // 2
    mc = mcscf.CASCI(mf, nact, (na, nb))
    assert mc.ncore == frozen
    mc.fcisolver = fci.direct_spin1.FCI(mol)
    mc.fcisolver.nroots = nroots + 2
    mc.fcisolver.conv_tol, mc.fcisolver.conv_tol_residual, mc.fcisolver.max_cycle = 1e-14, 1e-10, 500
    mc.fcisolver.lindep, mc.fcisolver.max_space = 1e-16, 40
    mc.verbose = 0
    mc.kernel()
    e = np.array(mc.e_tot)[:nroots]
    cis = mc.ci[:nroots]
    h1, ecore = mc.get_h1eff()
    h2 = mc.get_h2eff()
    ndet = fci.cistring.num_strings(nact, na) * fci.cistring.num_strings(nact, nb)
    exact = None
    if ndet <= 4000:
        h2e = fci.direct_spin1.absorb_h1e(h1, h2, nact, (na, nb), 0.5)
        H = np.array([fci.direct_spin1.contract_2e(h2e, u, nact, (na, nb)).ravel() for u in np.eye(ndet)])
        w, U = np.linalg.eigh(0.5 * (H + H.T))
        exact = w[:nroots] + ecore
        assert np.abs(exact - e).max() < 1e-10, (name, exact, e)
        assert np.min(np.diff(w[:nroots + 1])) > 1e-6, (name, w[:nroots + 1])  # non-degenerate: unique vectors
        # the exact eigenvectors replace the Davidson ones; how far the RDMs of the two are apart is printed
        dav = cis
        cis = [U[:, k].reshape(np.shape(dav[k])) for k in range(nroots)]
        dev = max(float(np.abs(np.array(mc.fcisolver.make_rdm12(a, nact, (na, nb))[1]) -
                               np.array(mc.fcisolver.make_rdm12(b, nact, (na, nb))[1])).max()) for a, b in zip(dav, cis))
        print("   %s: max |dm2(Davidson) - dm2(exact)| = %.2e" % (name, dev))
    Cc, Ca = C[:, :frozen], C[:, frozen:frozen + nact]
    ao_pts = mol.eval_gto("GTOval_sph", np.array(POINTS))
    phi = ao_pts @ Ca  # [point][t]
    core = ((ao_pts @ Cc) ** 2).sum(axis=1)
    phi0 = (mol.eval_gto("GTOval_sph", np.array([R0])) @ Ca)[0]
    if mo_rdms:
        assert np.abs(phi0).min() > 1e-3, (name, phi0)
    sgn = np.sign(phi0)
    roots = []
    for k, ci in enumerate(cis):
        (d1a, d1b), (d2aa, d2ab, d2bb) = mc.fcisolver.make_rdm12s(ci, nact, (na, nb))
        d2 = d2aa + d2bb + d2ab + d2ab.transpose(2, 3, 0, 1)
        s2 = fci.spin_op.spin_square0(ci, nact, (na, nb))[0]
        e_rdm = ecore + np.einsum("tu,tu", h1, d1a + d1b) + 0.5 * np.einsum("tuvw,tuvw", ao2mo.restore(1, h2, nact), d2)
        assert abs(e_rdm - e[k]) < 1e-10, (name, k, e_rdm, e[k])
        nocc = np.sort(np.linalg.eigvalsh(d1a + d1b))[::-1]
        rho = [core + np.einsum("pt,tu,pu->p", phi, d, phi) for d in (d1a, d1b)]
        pair = [float(np.einsum("t,u,tuvw,v,w", phi[i], phi[i], d2, phi[j], phi[j])) for i, j in PAIRS]
        pair_ab = [float(np.einsum("t,u,tuvw,v,w", phi[i], phi[i], d2ab, phi[j], phi[j])) for i, j in PAIRS]
        r = dict(e=float(e[k]), s2=float(s2), nocc=nocc.tolist(), rho_a=rho[0].tolist(), rho_b=rho[1].tolist(), pair=pair,
                 pair_ab=pair_ab)
        if mo_rdms:
            s1, s4 = np.einsum("t,u->tu", sgn, sgn), np.einsum("t,u,v,w->tuvw", sgn, sgn, sgn, sgn)
            r.update(dm1a=(s1 * d1a).ravel().tolist(), dm1b=(s1 * d1b).ravel().tolist(), dm2aa=(s4 * d2aa).ravel().tolist(),
                     dm2ab=(s4 * d2ab).ravel().tolist(), dm2bb=(s4 * d2bb).ravel().tolist())
        roots.append(r)
    return dict(name=name, e_scf=float(mf.e_tot), ndet=ndet, exact=exact, abs_phi0=np.abs(phi0).tolist(), roots=roots)


def fmt(v):
    return "{" + ", ".join("%.13f" % x for x in v) + "}"


if __name__ == "__main__":
    lib.num_threads(4)
    out = ["// generated by tools/gen_ci_refs.py with pyscf %s: do not edit" % __import__("pyscf").__version__,
           "// {case, E_SCF, |phi_t(R0)| active, roots: {E, <S^2>, natural occupations (descending), rho_alpha(POINTS),",
           "//  rho_beta(POINTS), P(PAIRS), P_ab(PAIRS), dm1a, dm1b, dm2aa, dm2ab, dm2bb (phase-fixed, empty: not compared)}}"]
    for case in CASES:
        d = run(*case)
        print(d["name"], "ndet", d["ndet"], "E_SCF %.10f" % d["e_scf"], "exact" if d["exact"] is not None else "")
        for r in d["roots"]:
            print("   E %.10f  S2 %.6f  nocc %s" % (r["e"], r["s2"], " ".join("%.4f" % x for x in r["nocc"][:8])))
        rs = []
        for r in d["roots"]:
            rs.append("  {%.13f, %.13f, %s,\n   %s, %s, %s, %s,\n   %s,\n   %s,\n   %s,\n   %s,\n   %s}" % (
                r["e"], r["s2"], fmt(r["nocc"]), fmt(r["rho_a"]), fmt(r["rho_b"]), fmt(r["pair"]), fmt(r["pair_ab"]),
                fmt(r.get("dm1a", [])), fmt(r.get("dm1b", [])), fmt(r.get("dm2aa", [])), fmt(r.get("dm2ab", [])), fmt(r.get("dm2bb", []))))
        out.append('{"%s", %.13f, %s, {\n%s}},' % (d["name"], d["e_scf"], fmt(d["abs_phi0"]), ",\n".join(rs)))
    (ROOT / "tests" / "ref" / "ci_pyscf.inc").write_text("\n".join(out) + "\n")
