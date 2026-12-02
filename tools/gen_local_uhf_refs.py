"""Reference values of the per-spin occupied-orbital localisation of a UHF reference (issue #10) from pyscf.

Usage (Linux, pyscf 2.15.1):  python tools/gen_local_uhf_refs.py
OH doublet (O at 0, H at 0.9697 Angstrom on z, as `hydroxyl()` in tests/test_local.cpp), def2-SVP, UHF; per spin the
valence occupied orbitals (frozen core = the lowest canonical orbital) are localised with Foster-Boys and Pipek-Mezey
(Mulliken). Printed with DUSK's definitions (see tools/gen_local_refs.py): Boys F = sum_i |<i|r|i>|^2 (origin 0),
spread = sum_i <i|r^2|i> - |<i|r|i>|^2, PM F = sum_i sum_A Q_A,ii^2. The "+stability" lines (pyscf's Newton stability
step repeated until it reports a stable point) are the references.
"""
import numpy as np
from pyscf import gto, scf, lo


def functionals(mol, C):
    r = mol.intor("int1e_r")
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


mol = gto.M(atom="O 0 0 0; H 0 0 0.9697", basis="def2-svp", unit="Angstrom", spin=1, verbose=0)
mf = scf.UHF(mol)
mf.conv_tol = 1e-12
mf.conv_tol_grad = 1e-9
mf.kernel()
print(f"OH UHF E {mf.e_tot:.10f} converged {mf.converged}")
for s, name in enumerate(("alpha", "beta")):
    nocc = int(mf.mo_occ[s].sum())
    Cv = mf.mo_coeff[s][:, 1:nocc]
    fb, sp, fpm = functionals(mol, Cv)
    print(f"OH {name} canonical boys {fb:.10f} spread {sp:.10f} pm {fpm:.10f}")
    for method in ("boys", "pm"):
        for start in ("canonical", "atomic"):
            loc = lo.Boys(mol, Cv) if method == "boys" else lo.PM(mol, Cv, pop_method="mulliken")
            if method == "pm":
                loc.exponent = 2
            loc.init_guess = None if start == "canonical" else "atomic"
            loc.conv_tol = 1e-10
            C = loc.kernel()
            fb, sp, fpm = functionals(mol, C)
            print(f"OH {name} {method} start={start} boys {fb:.10f} spread {sp:.10f} pm {fpm:.10f}")
            for rounds in range(1, 21):
                C, stable = loc.stability(return_status=True)
                if stable:
                    break
                loc.init_guess = None
                C = loc.kernel(C)
            fb, sp, fpm = functionals(mol, C)
            print(f"OH {name} {method} start={start}+stability({rounds}, stable={stable}) boys {fb:.10f} spread {sp:.10f} pm {fpm:.10f}")
