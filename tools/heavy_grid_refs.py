"""Heavy-element DFT grid study (#16 follow-up, 2026-12-04): all-electron basis file and pyscf references.

    python -I tools/heavy_grid_refs.py basis <out.gbs>
        writes pyscf's dyall-v2z (uncontracted, all-electron) for the elements in HEAVY plus pyscf's def2-SVP for H, C,
        O, Cl. Used non-relativistically: an all-electron basis that reaches Rn, for grid tests only. (ANO-RCC cut to a few
        contractions was tried first: its 25-primitive contractions, written segmented, made each DUSK J/K build of Hg
        take minutes.)
    python -I tools/heavy_grid_refs.py pyscf <gbs> <threads> <case> [<case> ...]
        case = name[:method[:radial:angular]], default PBE on (400, 1454) unpruned; radial 0 = pyscf level <angular>.
        grids.cutoff = 1e-300 (pyscf drops weights below 1e-15 otherwise). Prints one JSON line per case.
    python -I tools/heavy_grid_refs.py xyz <dir>
        writes GEOM (Angstrom) as xyz files for DUSK's examples/run_scf (the *cl4 cases have charge -2).
Name suffix "_ecp": def2-SVP with its ECP instead of the basis file. Results: docs/crosscheck.md, "Grid for heavy
elements, rows 5 and 6" and "SCAN on converged grids" (the SCAN test reference is case water:scan:600:5810).
"""
import json
import math
import sys

GEOM = {
    "water": "O 0 0 0.11779; H 0 0.755453 -0.471161; H 0 -0.755453 -0.471161",  # tests/ref/geom/water.xyz
    "co": "C 0 0 0; O 0 0 1.128",
    "pd": "Pd 0 0 0",
    "hg": "Hg 0 0 0",
    "agh": "Ag 0 0 0; H 0 0 1.618",
    "hi": "I 0 0 0; H 0 0 1.609",
    "hgh2": "Hg 0 0 0; H 0 0 1.63; H 0 0 -1.63",
    "ch3i": "C 0 0 0; I 0 0 2.139; H 1.0278 0 -0.3277; H -0.5139 0.8901 -0.3277; H -0.5139 -0.8901 -0.3277",
}


def fe_co5():
    at = ["Fe 0 0 0", "C 0 0 1.811", "O 0 0 2.963", "C 0 0 -1.811", "O 0 0 -2.963"]
    for k in range(3):
        a = 2 * math.pi * k / 3
        at.append(f"C {1.833 * math.cos(a):.6f} {1.833 * math.sin(a):.6f} 0")
        at.append(f"O {2.985 * math.cos(a):.6f} {2.985 * math.sin(a):.6f} 0")
    return "; ".join(at)


GEOM["feco5"] = fe_co5()
GEOM["pdcl4"] = "Pd 0 0 0; Cl 2.31 0 0; Cl -2.31 0 0; Cl 0 2.31 0; Cl 0 -2.31 0"  # charge -2, D4h
GEOM["ptcl4"] = "Pt 0 0 0; Cl 2.32 0 0; Cl -2.32 0 0; Cl 0 2.32 0; Cl 0 -2.32 0"  # charge -2, D4h
HEAVY = ("Fe", "Sr", "Pd", "Ag", "Cd", "I", "Xe", "Ba", "Yb", "Pt", "Hg", "Rn")


def write_basis(path):
    from pyscf import gto
    out = []
    for el in HEAVY:
        out.append(f"{el}     0")
        for s in gto.basis.load("dyall-v2z", el):
            for p in (x for x in s[1:] if isinstance(x, list)):  # uncontracted: one primitive per shell
                assert len(p) == 2, (el, s)
                out += [f"{'SPDFGH'[s[0]]}   1   1.00", f"  {p[0]:.10E}  1.0000000000E+00"]
        out.append("****")
    for el in ("H", "C", "O", "Cl"):
        out.append(f"{el}     0")
        for s in gto.basis.load("def2-svp", el):
            out.append(f"{'SPDF'[s[0]]}   {len(s) - 1}   1.00")
            out += [f"  {p[0]:.10E}  {p[1]:.10E}" for p in s[1:]]
        out.append("****")
    open(path, "w").write("\n".join(out) + "\n")


def run_pyscf(gbs, threads, case):
    from pyscf import dft, gto, lib
    from pyscf.gto.basis import parse_gaussian
    lib.num_threads(threads)
    name, method, *grid = (case.split(":") + ["", "", ""])[:4]
    ecp = name.endswith("_ecp")
    geom = GEOM[name.removesuffix("_ecp")]
    els = {a.split()[0] for a in geom.split(";")}
    basis = "def2-svp" if ecp else {e: parse_gaussian.load(gbs, e) for e in els}
    charge = -2 if "cl4" in name else 0
    mol = gto.M(atom=geom, basis=basis, ecp="def2-svp" if ecp else None, charge=charge, verbose=0)
    mf = dft.RKS(mol)
    mf.xc = method or "pbe"
    rad, ang = (int(grid[0]), int(grid[1])) if grid[0] else (400, 1454)
    if rad > 0:
        mf.grids.atom_grid = (rad, ang)
        mf.grids.prune = None
    else:
        mf.grids.level = ang  # "h2o:scan:0:9": pyscf's own level 9 grid, pruned
    mf.grids.cutoff = 1e-300  # 0 breaks pyscf's screening bins (log 0)
    mf.small_rho_cutoff = 0  # as tools/gen_pyscf_orca_refs.py: no points dropped by density
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol = 1e-11, 1e-7, 1e-14
    e = mf.kernel()
    return {"case": case, "grid": [rad, ang], "converged": bool(mf.converged), "energy": e, "nelec_grid":
            float(mf._numint.nr_rks(mol, mf.grids, mf.xc, mf.make_rdm1())[0])}


if __name__ == "__main__":
    if sys.argv[1] == "basis":
        write_basis(sys.argv[2])
    elif sys.argv[1] == "xyz":
        for k, g in GEOM.items():
            at = [a.split() for a in g.split(";")]
            open(f"{sys.argv[2]}/{k}.xyz", "w").write(f"{len(at)}\n{k}\n" + "\n".join(" ".join(a) for a in at) + "\n")
    else:
        for c in sys.argv[4:]:
            print(json.dumps(run_pyscf(sys.argv[2], int(sys.argv[3]), c)), flush=True)
