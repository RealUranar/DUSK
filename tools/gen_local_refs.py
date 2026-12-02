"""Reference values of the occupied-orbital localisation (issue #10) from pyscf.

Usage (Linux, pyscf 2.15.1):  python tools/gen_local_refs.py [tests/ref/geom]
Prints one line per (molecule, method, start) with the localisation functionals of pyscf's localised orbitals,
computed here with the definitions DUSK uses (src/post/localize.cpp):
  Boys:  F = sum_i |<i|r|i>|^2 (origin 0, bohr^2);  spread = sum_i <i|r^2|i> - |<i|r|i>|^2
  PM:    F = sum_i sum_A (Q_A,ii)^2, Mulliken charges Q_A,ij = 1/2 sum_{mu on A} (C_mu,i (S C)_mu,j + C_mu,j (S C)_mu,i)
Only the valence occupied orbitals are localised (frozen core = lowest canonical orbitals, 1 per O / C atom).
The orbitals themselves are not compared (a local maximum is defined up to orbital order and sign).
The "+stability" lines are the references: without pyscf's stability step its result from a symmetric start can be
a saddle point (water: Boys F 1.1795 instead of 2.5814; DUSK's Jacobi sweeps leave such points by construction).
"""
import sys
import numpy as np
from pyscf import gto, scf, lo

geom = sys.argv[1] if len(sys.argv) > 1 else "tests/ref/geom"
CASES = [("water.xyz", 1), ("water_dimer.xyz", 2), ("ethane.xyz", 2)]


def read_xyz(path):
    lines = open(path).read().splitlines()
    n = int(lines[0])
    return "\n".join(lines[2:2 + n])


def functionals(mol, C):
    r = mol.intor("int1e_r")  # origin 0
    rr = mol.intor("int1e_r2")
    S = mol.intor("int1e_ovlp")
    d = np.array([np.einsum("mi,mn,ni->i", C, r[x], C) for x in range(3)])
    fb = float((d ** 2).sum())
    spread = float(np.einsum("mi,mn,ni->i", C, rr, C).sum() - (d ** 2).sum())
    SC = S @ C
    fpm = 0.0
    for a, (p0, p1) in enumerate(mol.aoslice_by_atom()[:, 2:4]):
        q = np.einsum("mi,mi->i", C[p0:p1], SC[p0:p1])
        fpm += float((q ** 2).sum())
    return fb, spread, fpm


for name, nfc in CASES:
    mol = gto.M(atom=read_xyz(f"{geom}/{name}"), basis="def2-svp", unit="Angstrom", verbose=0)
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-12
    mf.conv_tol_grad = 1e-9
    mf.kernel()
    nocc = mol.nelectron // 2
    Cv = mf.mo_coeff[:, nfc:nocc]
    fb, sp, fpm = functionals(mol, Cv)
    print(f"{name} canonical E_HF {mf.e_tot:.10f} boys {fb:.10f} spread {sp:.10f} pm {fpm:.10f}")
    for method in ("boys", "pm"):
        for start in ("canonical", "atomic"):
            if method == "boys":
                loc = lo.Boys(mol, Cv)
            else:
                loc = lo.PM(mol, Cv, pop_method="mulliken")
                loc.exponent = 2
            loc.init_guess = None if start == "canonical" else "atomic"
            loc.conv_tol = 1e-10
            C = loc.kernel()
            fb, sp, fpm = functionals(mol, C)
            print(f"{name} {method} start={start} boys {fb:.10f} spread {sp:.10f} pm {fpm:.10f}")
            # pyscf's optimiser stops at any stationary point; symmetric starts end on saddle points. pyscf's own
            # stability analysis (Newton) moves off them; repeat until it reports a stable maximum.
            for rounds in range(1, 21):
                C, stable = loc.stability(return_status=True)  # pyscf 2.15: (mo_coeff, stable)
                if stable:
                    break
                loc.init_guess = None
                C = loc.kernel(C)
            fb, sp, fpm = functionals(mol, C)
            print(f"{name} {method} start={start}+stability({rounds}, stable={stable}) boys {fb:.10f} spread {sp:.10f} pm {fpm:.10f}")
