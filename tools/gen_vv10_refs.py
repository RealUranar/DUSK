"""pyscf reference values for the VV10 and laplacian cases of tests/test_dft.cpp ("dft: VV10 ...", "slow-dft: VV10 ...").
Linux only:  python -I tools/gen_vv10_refs.py [water] [ar2] [nlgrid] [lapl]     (no argument: all parts)
The numbers are copied by hand into the tables of tests/test_dft.cpp; the settings are those of
tools/gen_pyscf_orca_refs.py (DUSK's own data/basis/*.gbs, bohr coordinates, conv_tol 1e-11, unpruned grids,
small_rho_cutoff 0). Geometries: water of tests/common.hpp, Ar2 at 3.76 angstrom.
Grids: XC (150, 974) unpruned; the VV10 double integral on (75, 302) unpruned during the SCF ("nlgrid" shows how
the VV10 energy of a fixed density moves with that grid)."""
import sys
import time
from pathlib import Path

import numpy as np
from pyscf import dft, gto, lib

ROOT = Path(__file__).resolve().parent.parent
B = 1.8897261246257702  # bite::bohr_per_angstrom
XC = {"vv10": "gga_xc_vv10", "lc-vv10": "hyb_gga_xc_lc_vv10", "wb97x-v": "hyb_gga_xc_wb97x_v",
      "wb97m-v": "hyb_mgga_xc_wb97m_v", "b97m-v": "mgga_xc_b97m_v", "scan-l": "mgga_x_scanl,mgga_c_scanl",
      "r2scan-l": "mgga_x_r2scanl,mgga_c_r2scanl"}
WATER = [("O", (0, 0, 0.117790)), ("H", (0, 0.755453, -0.471161)), ("H", (0, -0.755453, -0.471161))]
AR2 = [("Ar", (0, 0, 0)), ("Ar", (0, 0, 3.76))]
AR = [("Ar", (0, 0, 0))]


def gbs(name, sym):
    lines = (ROOT / "data" / "basis" / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split()[1:] == ["0"] and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        out.append(["SPDFGHI".index(t.upper())] + [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(int(n))])
        i += 1 + int(n)
    return out


def molecule(atoms, basis):
    at = [(s, tuple(x * B for x in p)) for s, p in atoms]
    return gto.M(atom=at, unit="Bohr", basis={s: gbs(basis, s) for s in {s for s, _ in at}}, cart=False, verbose=0)


def run(atoms, basis, method, grid=(150, 974), nlgrid=(75, 302)):
    mol = molecule(atoms, basis)
    mf = dft.RKS(mol)
    mf.xc = XC[method].upper()
    mf.grids.atom_grid, mf.grids.prune, mf.small_rho_cutoff = grid, None, 0
    mf.nlcgrids.atom_grid, mf.nlcgrids.prune = nlgrid, None
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-11, 1e-7, 1e-14, 200
    t = time.time()
    e = mf.kernel()
    return mf, e, time.time() - t


def nl_energy(mf, nlgrid, prune=None):
    g = dft.gen_grid.Grids(mf.mol)
    g.atom_grid, g.prune = nlgrid, prune
    g.build()
    _, e, _ = mf._numint.nr_nlc_vxc(mf.mol, g, mf.xc, mf.make_rdm1())
    return e, g.weights.size


def main():
    parts = sys.argv[1:] or ["water", "ar2", "nlgrid", "lapl"]
    lib.num_threads(2)
    if "water" in parts:
        for m in ("vv10", "b97m-v", "wb97x-v", "wb97m-v", "lc-vv10"):
            for grid, nlg in (((150, 974), (75, 302)), ((99, 590), (50, 194))):
                mf, e, t = run(WATER, "def2-svp", m, grid, nlg)
                print(f"water def2-svp {m:8s} grid {grid} nlc {nlg} nlc_on {mf.do_nlc()} conv {mf.converged} E = {e:.10f}"
                      f"  E_nlc({nlg}) = {nl_energy(mf, nlg)[0]:.10f}  {t:.0f} s", flush=True)
    if "nlgrid" in parts:
        mf, e, _ = run(WATER, "def2-svp", "vv10")
        for nlg, prune in (((50, 194), dft.gen_grid.sg1_prune), ((50, 194), None), ((75, 302), None), ((99, 590), None), ((150, 974), None)):
            en, n = nl_energy(mf, nlg, prune)
            print(f"water def2-svp vv10 density of E = {e:.10f}: E_nlc on {nlg}{' SG1' if prune else ''} ({n} points) = {en:.10f}", flush=True)
    if "ar2" in parts:
        for m in ("vv10", "wb97x-v", "b97m-v"):
            for grid, nlg in (((150, 974), (75, 302)), ((99, 590), (50, 194))):
                (_, e2, t2), (_, e1, _) = run(AR2, "def2-tzvp", m, grid, nlg), run(AR, "def2-tzvp", m, grid, nlg)
                print(f"Ar2 3.76 A def2-tzvp {m:8s} grid {grid} nlc {nlg}: E(Ar2) = {e2:.10f} E(Ar) = {e1:.10f} "
                      f"interaction = {e2 - 2 * e1:.10f}  {t2:.0f} s", flush=True)
    if "fine" in parts:  # not in the default list: a finer XC grid, to tell grid error from the rest
        grid, nlg = (200, 1454), (75, 302)
        _, e, t = run(WATER, "def2-svp", "b97m-v", grid, nlg)
        print(f"water def2-svp b97m-v grid {grid} nlc {nlg}: E = {e:.10f}  {t:.0f} s", flush=True)
        for m in ("vv10", "wb97x-v", "b97m-v"):
            (_, e2, t2), (_, e1, _) = run(AR2, "def2-tzvp", m, grid, nlg), run(AR, "def2-tzvp", m, grid, nlg)
            print(f"Ar2 3.76 A def2-tzvp {m:8s} grid {grid} nlc {nlg}: E(Ar2) = {e2:.10f} E(Ar) = {e1:.10f} "
                  f"interaction = {e2 - 2 * e1:.10f}  {t2:.0f} s", flush=True)
    if "lapl" in parts:
        for m in ("r2scan-l", "scan-l"):
            try:
                _, e, t = run(WATER, "def2-svp", m)
                print(f"water def2-svp {m}: E = {e:.10f}  {t:.0f} s", flush=True)
            except Exception as ex:  # pyscf has no laplacian-dependent meta-GGA
                print(f"water def2-svp {m}: pyscf refuses: {type(ex).__name__}: {ex}", flush=True)
        # pyscf refuses these functionals, so: E_xc of the HF density from the libxc that pyscf ships, called through
        # ctypes with pyscf's density, gradient, laplacian and tau on pyscf's grid. r2scan (no laplacian) checks the route
        # against pyscf's own evaluation.
        import ctypes
        L = dft.libxc._itrf
        L.xc_func_alloc.restype = ctypes.c_void_p
        L.xc_version_string.restype = ctypes.c_char_p
        mol = molecule(WATER, "def2-svp")
        hf = mol.RHF().run(conv_tol=1e-12)
        print(f"water def2-svp HF E = {hf.e_tot:.10f}, libxc {L.xc_version_string().decode()}")
        ptr = lambda v: v.ctypes.data_as(ctypes.c_void_p)
        for grid in ((99, 590), (150, 974)):
            g = dft.gen_grid.Grids(mol)
            g.atom_grid, g.prune = grid, None
            g.build()
            ao = dft.numint.eval_ao(mol, g.coords, deriv=2)
            rho = dft.numint.eval_rho(mol, ao, hf.make_rdm1(), xctype="MGGA", with_lapl=True)  # rho, 3 gradient, laplacian, tau
            n = rho.shape[1]
            r, sigma, lapl, tau = (np.ascontiguousarray(v) for v in (rho[0], (rho[1:4] ** 2).sum(0), rho[4], rho[5]))
            print(f"grid {grid}: N = {float(g.weights @ r):.10f}, integral of the laplacian = {float(g.weights @ lapl):.3e}")
            for m in ("mgga_x_r2scan,mgga_c_r2scan", "r2scan-l", "scan-l", "mgga_x_br89"):
                exc = np.zeros(n)
                for name in XC.get(m, m).split(","):
                    f, zk = ctypes.c_void_p(L.xc_func_alloc()), np.zeros(n)
                    assert L.xc_func_init(f, L.xc_functional_get_number(name.encode()), 1) == 0
                    L.xc_mgga_exc(f, ctypes.c_size_t(n), ptr(r), ptr(sigma), ptr(lapl), ptr(tau), ptr(zk))
                    L.xc_func_end(f)
                    exc += zk
                line = f"  E_xc[{m}](HF density) = {float(g.weights @ (r * exc)):.10f}"
                if "scan," in m:
                    own = dft.libxc.eval_xc(m, rho[[0, 1, 2, 3, 5]], spin=0, deriv=0)[0]
                    line += f"   pyscf's own evaluation: {float(g.weights @ (r * own)):.10f}"
                print(line, flush=True)

if __name__ == "__main__":
    main()
