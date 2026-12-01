"""pyscf reference values for the areas of issue #17 ("unverified areas") -> tests/ref/pyscf_unverified.json,
read by tests/test_unverified.cpp. Linux only (pyscf has no Windows build):
    python -I tools/gen_pyscf_unverified_refs.py [--only <part of an id>] [--threads 2] [--out file] [--merge old.json]

Same rules as tools/gen_pyscf_orca_refs.py: coordinates in bohr with bite's constant, the orbital and fitting basis are
DUSK's own data/basis/*.gbs, the ECP is pyscf's built-in def2 one (so the bundled ECP data are checked too), libxc
names of src/dft/xc.cpp, unpruned grids. A case that does not converge leaves an error text and no energy; nothing is
filled in by hand. One flat JSON object per case.

Cases:
* def2-TZVP with ECP (HI, AgH, AuH; HF exact, PBE, HF with RI-JK)
* lanthanides, def2-SVP, ECP28MWB with the 4f shell in the valence space: Yb atom (4f14 6s2, RHF and PBE),
  Gd3+ (4f7, octet, UHF), LuF (RHF)
* I2 PBE with RI-J (the +3.8e-5 Eh against occ), on two pyscf grids
* 50 water molecules (150 atoms), STO-3G: RHF with exact integrals and PBE with RI-J (pyscf on its (99, 590) grid, only
  reported); 4 of those waters, PBE with RI-J on a (300, 1454) grid, asserted at grid level 5
"""
import argparse
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BOHR_PER_ANGSTROM = 1.8897261246257702  # bite::bohr_per_angstrom
XC = {"pbe": "gga_x_pbe,gga_c_pbe", "tpss": "mgga_x_tpss,mgga_c_tpss"}
GRID = (150, 974)
# angstrom; everything else is a file in tests/ref/geom
GEOM = {"yb_atom": [("Yb", (0, 0, 0))], "gd_atom": [("Gd", (0, 0, 0))], "luf": [("Lu", (0, 0, 0)), ("F", (0, 0, 1.917))]}


def water50():
    """50 water molecules (the molecule of tests/common.hpp) on a 5 x 5 x 2 lattice, 3.2 / 3.6 / 3.4 angstrom apart."""
    w = [("O", (0, 0, 0.117790)), ("H", (0, 0.755453, -0.471161)), ("H", (0, -0.755453, -0.471161))]
    return [(s, (p[0] + 3.2 * i, p[1] + 3.6 * j, p[2] + 3.4 * k)) for k in range(2) for j in range(5) for i in range(5) for s, p in w]


def C(id, xyz, basis, method="hf", ref="rhf", ri=False, charge=0, mult=1, slow=False, grid=GRID):
    return dict(id=id, xyz=xyz, basis=basis, method=method, reference=ref, ri=ri, charge=charge, multiplicity=mult, slow=slow, grid=grid)


CASES = [
    C("hi_tzvp_hf", "hi", "def2-tzvp"), C("hi_tzvp_pbe", "hi", "def2-tzvp", "pbe"), C("hi_tzvp_hf_ri", "hi", "def2-tzvp", ri=True),
    C("agh_tzvp_hf", "agh", "def2-tzvp", slow=True), C("auh_tzvp_hf", "auh", "def2-tzvp", slow=True),
    C("yb_svp_hf", "yb_atom", "def2-svp"), C("yb_svp_pbe", "yb_atom", "def2-svp", "pbe", slow=True),
    C("gd3_svp_uhf", "gd_atom", "def2-svp", ref="uhf", charge=3, mult=8, slow=True),
    C("luf_svp_hf", "luf", "def2-svp", slow=True),
    C("i2_svp_pbe_ri", "i2", "def2-svp", "pbe", ri=True, slow=True),
    C("i2_svp_pbe_ri_grid2", "i2", "def2-svp", "pbe", ri=True, slow=True, grid=(300, 1454)),
    C("water50_sto3g_hf", "water50", "sto-3g", slow=True),
    C("water50_sto3g_pbe_ri", "water50", "sto-3g", "pbe", ri=True, slow=True, grid=(99, 590)),
    # the asserted grid-converged PBE RI-J case: 4 waters, pyscf grid converged to 2e-9 Eh (tools/scan_grid_water.py)
    C("water4_sto3g_pbe_ri", "water4", "sto-3g", "pbe", ri=True, slow=True, grid=(300, 1454)),
]


def atoms_angstrom(name):
    if name == "water50":
        return water50()
    if name == "water4":  # the first four molecules of water50.xyz
        return water50()[:12]
    if name in GEOM:
        return GEOM[name]
    lines = (ROOT / "tests" / "ref" / "geom" / f"{name}.xyz").read_text().splitlines()
    return [(t[0].capitalize(), tuple(map(float, t[1:4]))) for t in (s.split() for s in lines[2:2 + int(lines[0])])]


def gbs(name, sym):
    """One element of a Gaussian94 file of data/basis as pyscf's list format (first block of the element: the ECPs follow later)."""
    lines = (ROOT / "data" / "basis" / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split()[1:] == ["0"] and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        rows = [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(int(n))]
        if t.upper() == "SP":  # STO-3G: one exponent column, an s and a p coefficient column
            out += [[0] + [[r[0], r[1]] for r in rows], [1] + [[r[0], r[2]] for r in rows]]
        else:
            out.append(["SPDFGHI".index(t.upper())] + rows)
        i += 1 + int(n)
    return out


def gbs_ecp(name, sym):
    """The ECP of one element of a Gaussian94 file of data/basis, in NWChem format for pyscf's parser."""
    lines = (ROOT / "data" / "basis" / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split()[:1] == [f"{sym}-ECP"] or s.split()[:1] == [f"{sym.upper()}-ECP"])
    lmax, ncore = map(int, lines[i].split()[1:3])
    out, i = [f"{sym} nelec {ncore}"], i + 1
    for block in range(lmax + 1):  # the local part first, then l = 0 .. lmax-1
        n = int(lines[i + 1].split()[0])
        out.append(f"{sym} " + ("ul" if block == 0 else "SPDFGH"[block - 1]))
        out += [lines[i + 2 + k].replace("D", "E") for k in range(n)]
        i += 2 + n
    return "\n".join(out)


def run_pyscf(c, threads):
    from pyscf import dft, gto, lib, scf
    lib.num_threads(threads)
    atoms = [(s, tuple(x * BOHR_PER_ANGSTROM for x in p)) for s, p in atoms_angstrom(c["xyz"])]
    syms = sorted({s for s, _ in atoms})
    # ECP: pyscf's built-in def2 one where it has it (Rb-Rn without the lanthanides: an independent copy of the data);
    # pyscf 2.15.1 has no def2 ECP for La-Lu, there the ECP of DUSK's own file is given to pyscf
    ecp = {s: (gto.basis.parse_ecp(gbs_ecp(c["basis"], s)) if 57 <= gto.charge(s) <= 71 else c["basis"]) for s in syms if gto.charge(s) > 36}
    mol = gto.M(atom=atoms, unit="Bohr", basis={s: gbs(c["basis"], s) for s in syms}, charge=c["charge"], spin=c["multiplicity"] - 1,
                ecp=ecp, cart=False, verbose=0)
    hf, ref = c["method"] == "hf", c["reference"]
    if hf:
        mf = {"rhf": scf.RHF, "uhf": scf.UHF}[ref](mol)
    else:
        mf = {"rhf": dft.RKS, "uhf": dft.UKS}[ref](mol)
        mf.xc = XC[c["method"]].upper()
        mf.grids.atom_grid, mf.grids.prune, mf.small_rho_cutoff = tuple(c["grid"]), None, 0
    if c["ri"]:
        mf = mf.density_fit(auxbasis={s: gbs("def2-universal-jkfit", s) for s in syms})
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-11, 1e-7, 1e-14, 300
    e = mf.kernel()
    if not mf.converged:  # LuF: the default (minao) guess ends in an oscillation, the atomic-density guess converges
        mf.init_guess = "atom"
        e = mf.kernel()
    if not mf.converged:  # one more try with the second-order solver
        mf = mf.newton()
        mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-11, 1e-7, 100
        e = mf.kernel()
    if not mf.converged:
        return {"pyscf_error": "not converged"}
    out = {"pyscf_energy": float(e), "pyscf_nuclear": float(mol.energy_nuc()), "pyscf_nelectron": int(mol.nelectron),
           "pyscf_nbf": int(mol.nao)}
    # is it a minimum? (internal stability; the lanthanide states are easy to miss)
    if len(atoms) <= 2:
        follows = 0
        for _ in range(5):
            mo_i = mf.stability(verbose=0)[0]
            if np.allclose(np.asarray(mo_i), np.asarray(mf.mo_coeff)):
                break
            follows += 1
            e = mf.kernel(dm0=mf.make_rdm1(mo_i, mf.mo_occ))
        else:
            return {"pyscf_error": "still unstable after 5 follows"}
        if not mf.converged:
            return {"pyscf_error": "not converged after a stability follow"}
        out.update(pyscf_energy=float(e), pyscf_stability_follows=follows)
    if ref == "uhf":
        out["pyscf_s_squared"] = float(mf.spin_square()[0])
    else:
        out["pyscf_eps_homo"] = float(mf.mo_energy[mol.nelec[0] - 1])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--out", default=str(ROOT / "tests" / "ref" / "pyscf_unverified.json"))
    ap.add_argument("--merge", default="", help="keep the values of the cases of this file that are not run now")
    a = ap.parse_args()
    import pyscf
    old = {c["id"]: c for c in json.loads(Path(a.merge).read_text())["cases"]} if a.merge else {}
    cases = []
    for c in CASES:
        if a.only and not any(part in c["id"] for part in a.only.split(",")):
            if c["id"] in old:
                cases.append(old[c["id"]])
            continue
        r = dict(c)
        r["jk"] = "ri" if r.pop("ri") else "exact"
        g = r.pop("grid")
        r["grid_radial"], r["grid_angular"] = (g if c["method"] != "hf" else (0, 0))
        r.update(run_pyscf(c, a.threads))
        print(r, flush=True)
        cases.append(r)
    Path(a.out).write_text(json.dumps({"pyscf": pyscf.__version__, "cases": cases}, indent=1) + "\n")
    # the 150-atom geometry as a file, for the test
    xyz = water50()
    (ROOT / "tests" / "ref" / "geom" / "water4.xyz").write_text(
        "12\n4 water molecules, the first of water50.xyz (tools/gen_pyscf_unverified_refs.py)\n"
        + "".join(f"{s:2s} {p[0]:16.10f} {p[1]:16.10f} {p[2]:16.10f}\n" for s, p in xyz[:12]))
    (ROOT / "tests" / "ref" / "geom" / "water50.xyz").write_text(
        f"{len(xyz)}\n50 water molecules on a 5 x 5 x 2 lattice (tools/gen_pyscf_unverified_refs.py)\n"
        + "".join(f"{s:2s} {p[0]:16.10f} {p[1]:16.10f} {p[2]:16.10f}\n" for s, p in xyz))


if __name__ == "__main__":
    main()
