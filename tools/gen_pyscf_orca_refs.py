"""pyscf and ORCA reference values for tests/test_crosscheck.cpp -> pyscf_orca.json (copy it to tests/ref/).
Linux only (pyscf has no Windows build). On the AKL cluster, from a run directory under /work:
    sbatch <source tree>/tools/gen_pyscf_orca_refs.sbatch <source tree>
or by hand:  python -I tools/gen_pyscf_orca_refs.py [--only <part of an id>] [--no-orca] [--threads 8] [--out file]

What makes the three programs comparable:
* coordinates: tests/ref/geom/*.xyz converted to bohr with bite's constant, given to pyscf and ORCA in bohr;
* basis: pyscf reads DUSK's own data/basis/*.gbs (orbital and fitting basis); ORCA uses its built-in set of the
  same name (def2 ECPs: the built-in ones of both programs);
* functionals: pyscf gets the libxc names of src/dft/xc.cpp, ORCA the keyword in ORCA_XC (checked by the numbers,
  not by the manual: a keyword that turns out to be another functional shows as a difference in the test);
* grids: pyscf (150, 974) unpruned on every atom; ORCA DefGrid3 with AngularGrid 7 and IntAcc 8 (DefGrid3 alone
  leaves 2.8e-5 Eh for r2SCAN on water);
* PBE and PBE0 in ORCA get libxc's constants mu and beta: ORCA's own are rounded (0.21952, 0.066725) and move
  water by 1.4e-5 Eh (measured 2026-11-29: with libxc's constants ORCA and pyscf agree to 6e-8 Eh);
* a case with "pyscf_note" or "orca_note" is reported by the test, not asserted; the note says why.
A program that fails or does not converge leaves no energy (an "<program>_error" text instead); nothing is filled
in by hand. Every case is one flat JSON object so that the tests can read it without a JSON library."""
import argparse
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BOHR_PER_ANGSTROM = 1.8897261246257702  # bite::bohr_per_angstrom
# the aliases of src/dft/xc.cpp, and what ORCA calls the same functional
XC = {"lda": "lda_x,lda_c_vwn_3", "svwn5": "lda_x,lda_c_vwn", "pbe": "gga_x_pbe,gga_c_pbe", "blyp": "gga_x_b88,gga_c_lyp",
      "b3lyp": "hyb_gga_xc_b3lyp", "b3lyp5": "hyb_gga_xc_b3lyp5", "pbe0": "hyb_gga_xc_pbeh", "tpss": "mgga_x_tpss,mgga_c_tpss",
      "scan": "mgga_x_scan,mgga_c_scan", "r2scan": "mgga_x_r2scan,mgga_c_r2scan", "wb97x": "hyb_gga_xc_wb97x"}
ORCA_XC = {"lda_x,lda_c_vwn_rpa": "VWN3", "svwn5": "LDA", "pbe": "PBE", "blyp": "BLYP", "b3lyp": "B3LYP/G", "b3lyp5": "B3LYP", "pbe0": "PBE0",
           "tpss": "TPSS", "scan": "SCANfunc", "r2scan": "r2SCAN", "wb97x": "wB97X"}
HYBRID = {"hf", "b3lyp", "b3lyp5", "pbe0", "wb97x"}
ORCA_BASIS = {"def2-svp": "def2-SVP", "def2-tzvp": "def2-TZVP", "cc-pvtz": "cc-pVTZ"}
GEOM = {"o2": [("O", (0, 0, 0)), ("O", (0, 0, 1.208))]}  # angstrom; everything else is a file in tests/ref/geom
PYSCF_GRID = (150, 974)
# cases that took more than ~2 s at 2 threads (issue #21) are asserted by the slow-reference test case, not the fast one
SLOW_XC = ("tpss", "scan", "r2scan")


def C(id, xyz, basis, method="hf", ref="rhf", ri=False, charge=0, mult=1, slow=False, orca=True, field=None, charges=None,
      grid=PYSCF_GRID, pyscf_note="", orca_note=""):
    return dict(id=id, xyz=xyz, basis=basis, method=method, reference=ref, ri=ri, charge=charge, multiplicity=mult,
                slow=slow, orca=orca and field is None and charges is None, field=field, charges=charges, grid=grid,
                pyscf_note=pyscf_note, orca_note=orca_note)


# water, def2-SVP, SCAN (2026-11-29): pyscf -76.3273895 on (150, 974), -76.3273508 on (250, 1202), -76.3273498 on (400, 1454);
# ORCA -76.3273610 with AngularGrid 7 / IntAcc 8; DUSK -76.3273734 and -76.3273727 on grid levels 4 and 5.
# 2026-12-04: converged value -76.3273499 (+-1e-7; DUSK with 400 to 1000 radial points, pyscf on (600..1000, 1454) and
# (600, 5810)): DUSK's level 5 has too few radial points for SCAN, ORCA's grid too. Asserted in its own test.
SCAN_NOTE = ("SCAN: DUSK's grid level 5 (150 radial points) is 2.3e-5 Eh and this ORCA grid 1.1e-5 Eh above the converged "
             "value; asserted with 400 radial points in 'slow-reference: SCAN water/def2-SVP ...'")
RSH_RI_NOTE = "ORCA's RIJK of a range-separated hybrid is 3.6e-5 Eh from DUSK and pyscf, which agree; cause not established"


FIELD = (0.01, 0.0, 0.02)  # atomic units
CHARGES = [(0.5, 0.0, 0.0, 6.0), (-0.3, 4.0, 3.0, -2.0)]  # (q, x, y, z), bohr
CASES = [
    # exact four-centre integrals, HF
    C("water_svp_hf", "water", "def2-svp"), C("water_tzvp_hf", "water", "def2-tzvp"), C("water_ccpvtz_hf", "water", "cc-pvtz"),
    C("ch3f_svp_hf", "ch3f", "def2-svp"), C("ethane_svp_hf", "ethane", "def2-svp"),
    C("ch3_svp_uhf", "ch3", "def2-svp", ref="uhf", mult=2), C("ch3_svp_rohf", "ch3", "def2-svp", ref="rohf", mult=2),
    C("nh3cat_tzvp_uhf", "nh3_cation", "def2-tzvp", ref="uhf", charge=1, mult=2),
    C("o2_svp_uhf", "o2", "def2-svp", ref="uhf", mult=3), C("o2_svp_rohf", "o2", "def2-svp", ref="rohf", mult=3),
    C("alanine_svp_hf", "alanine", "def2-svp", slow=True),
    # density-fitted J and K (def2-universal-jkfit), HF
    C("water_svp_hf_ri", "water", "def2-svp", ri=True), C("ethane_svp_hf_ri", "ethane", "def2-svp", ri=True),
    C("ch3_svp_uhf_ri", "ch3", "def2-svp", ref="uhf", mult=2, ri=True),
    C("alanine_svp_hf_ri", "alanine", "def2-svp", ri=True, slow=True),
    # DFT with exact J (and exact K for hybrids): every functional alias on water
    # ("lda" = Slater + libxc's vwn_3 has no ORCA keyword: ORCA's "VWN3" is 0.195 Eh away, it is tried as vwn_rpa below)
    *[C(f"water_svp_{m}", "water", "def2-svp", m, orca=m != "lda", grid=(400, 1454) if m == "scan" else PYSCF_GRID, slow=m in SLOW_XC,
        pyscf_note=SCAN_NOTE if m == "scan" else "", orca_note=SCAN_NOTE if m == "scan" else "") for m in XC],
    C("water_svp_vwnrpa", "water", "def2-svp", "lda_x,lda_c_vwn_rpa"),
    C("ch3f_tzvp_pbe", "ch3f", "def2-tzvp", "pbe", slow=True),
    C("ch3_svp_pbe_uks", "ch3", "def2-svp", "pbe", ref="uhf", mult=2, slow=True), C("ch3_svp_b3lyp_uks", "ch3", "def2-svp", "b3lyp", ref="uhf", mult=2, slow=True),
    C("ch3_svp_r2scan_uks", "ch3", "def2-svp", "r2scan", ref="uhf", mult=2, slow=True),
    C("nh3cat_svp_pbe0_uks", "nh3_cation", "def2-svp", "pbe0", ref="uhf", charge=1, mult=2, slow=True),
    C("o2_svp_pbe_uks", "o2", "def2-svp", "pbe", ref="uhf", mult=3),
    # DFT with density fitting: RI-J for pure functionals, RI-JK for hybrids
    C("water_svp_pbe_ri", "water", "def2-svp", "pbe", ri=True), C("water_svp_b3lyp_ri", "water", "def2-svp", "b3lyp", ri=True),
    C("water_svp_wb97x_ri", "water", "def2-svp", "wb97x", ri=True, orca_note=RSH_RI_NOTE), C("water_svp_r2scan_ri", "water", "def2-svp", "r2scan", ri=True, slow=True),
    C("ch3_svp_b3lyp_uks_ri", "ch3", "def2-svp", "b3lyp", ref="uhf", mult=2, ri=True, slow=True),
    C("ethane_svp_tpss_ri", "ethane", "def2-svp", "tpss", ri=True, slow=True),
    C("alanine_svp_pbe_ri", "alanine", "def2-svp", "pbe", ri=True, slow=True),
    C("alanine_svp_b3lyp_ri", "alanine", "def2-svp", "b3lyp", ri=True, slow=True),
    # effective core potentials (def2 ECP on I and Ag)
    C("hi_svp_hf", "hi", "def2-svp"), C("hi_svp_pbe", "hi", "def2-svp", "pbe"), C("hi_svp_b3lyp_ri", "hi", "def2-svp", "b3lyp", ri=True),
    C("agh_svp_hf", "agh", "def2-svp"), C("ch3i_svp_hf_ri", "ch3i", "def2-svp", ri=True),
    # perturbations (pyscf only): homogeneous field E_p = -F.mu about the origin, point charges
    C("water_svp_hf_field", "water", "def2-svp", field=FIELD), C("water_svp_pbe_field", "water", "def2-svp", "pbe", field=FIELD),
    C("water_svp_hf_ri_field", "water", "def2-svp", ri=True, field=FIELD), C("hi_svp_hf_field", "hi", "def2-svp", field=FIELD),
    C("ch3_svp_uhf_field", "ch3", "def2-svp", ref="uhf", mult=2, field=FIELD),
    C("water_svp_hf_charges", "water", "def2-svp", charges=CHARGES), C("water_svp_b3lyp_charges", "water", "def2-svp", "b3lyp", charges=CHARGES),
]


def atoms_bohr(name):
    if name in GEOM:
        rows = GEOM[name]
    else:
        lines = (ROOT / "tests" / "ref" / "geom" / f"{name}.xyz").read_text().splitlines()
        rows = [(t[0], tuple(map(float, t[1:4]))) for t in (s.split() for s in lines[2:2 + int(lines[0])])]
    return [(s.capitalize(), tuple(x * BOHR_PER_ANGSTROM for x in p)) for s, p in rows]


def gbs(name, sym):
    """One element of a Gaussian94 file of data/basis as pyscf's list format (first block of the element: the ECPs follow later)."""
    lines = (ROOT / "data" / "basis" / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split()[1:] == ["0"] and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        out.append(["SPDFGHI".index(t.upper())] + [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(int(n))])
        i += 1 + int(n)
    return out


def run_pyscf(c, atoms, threads):
    import pyscf
    from pyscf import dft, gto, lib, scf
    lib.num_threads(threads)
    syms = sorted({s for s, _ in atoms})
    mol = gto.M(atom=atoms, unit="Bohr", basis={s: gbs(c["basis"], s) for s in syms}, charge=c["charge"], spin=c["multiplicity"] - 1,
                ecp={s: "def2-svp" for s in syms if gto.charge(s) > 36}, cart=False, verbose=0)
    hf, ref = c["method"] == "hf", c["reference"]
    if hf:
        mf = {"rhf": scf.RHF, "uhf": scf.UHF, "rohf": scf.ROHF}[ref](mol)
    else:
        mf = {"rhf": dft.RKS, "uhf": dft.UKS}[ref](mol)
        mf.xc = XC.get(c["method"], c["method"]).upper()
        mf.grids.atom_grid, mf.grids.prune, mf.small_rho_cutoff = c["grid"], None, 0
    if c["ri"]:
        mf = mf.density_fit(auxbasis={s: gbs("def2-universal-jkfit", s) for s in syms})
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-11, 1e-7, 1e-14, 200
    out = {}
    q, R = mol.atom_charges().astype(float), mol.atom_coords()
    h, enuc = mf.get_hcore(), mol.energy_nuc()
    if c["field"]:  # electrons: +F.r, nuclei: -F.sum(Z R)
        F = np.array(c["field"])
        mol.set_common_orig([0, 0, 0])
        h = h + np.einsum("x,xij->ij", F, mol.intor("int1e_r", comp=3))
        enuc -= F @ (q @ R)
    if c["charges"]:  # electrons: -q/|r - p|, nuclei: +Z q/|R - p|; no charge-charge term
        e_nq = 0.0
        for qp, *p in c["charges"]:
            with mol.with_rinv_origin(p):
                h = h - qp * mol.intor("int1e_rinv")
            e_nq += qp * float(np.sum(q / np.linalg.norm(R - np.array(p), axis=1)))
        enuc += e_nq
        out["pyscf_nuclear_point_charge"] = e_nq
    if c["field"] or c["charges"]:
        mf.get_hcore = lambda *a, **k: h
        mf.energy_nuc = lambda *a, **k: enuc
    e = mf.kernel()
    if not mf.converged:
        return {"pyscf_error": "not converged"}
    dm = mf.make_rdm1()
    D = dm if dm.ndim == 2 else dm[0] + dm[1]
    out.update(pyscf_energy=float(e))
    if not (c["field"] or c["charges"]):
        out.update(pyscf_nuclear=float(enuc), pyscf_one_electron=float(np.einsum("ij,ji", h, D)),
                   pyscf_coulomb=float(0.5 * np.einsum("ij,ji", mf.get_j(dm=D), D)))
    mu = mf.dip_moment(unit="AU", verbose=0)  # about the origin, nuclear (effective) charges included
    out.update(pyscf_dipole_x=float(mu[0]), pyscf_dipole_y=float(mu[1]), pyscf_dipole_z=float(mu[2]))
    if ref != "rohf":  # ROHF orbital energies depend on the canonicalisation
        eps, na = (mf.mo_energy if ref == "rhf" else mf.mo_energy[0]), mol.nelec[0]
        out.update(pyscf_eps_homo=float(eps[na - 1]), pyscf_eps_lumo=float(eps[na]))
    if ref == "uhf":
        out["pyscf_s_squared"] = float(mf.spin_square()[0])
    return out


def orca_input(c, atoms, threads):
    hf, ref, m = c["method"] == "hf", c["reference"], c["method"]
    words = [{"rhf": "RHF" if hf else "RKS", "uhf": "UHF" if hf else "UKS", "rohf": "ROHF"}[ref]]
    extra = ""
    if not hf:
        words += [ORCA_XC[m], "DefGrid3"]
        meth = ["AngularGrid 7", "IntAcc 8.0"]
        if m in ("pbe", "pbe0"):  # libxc's constants
            meth += ["XMuePBE 0.2195149727645171", "CBetaPBE 0.06672455060314922"]
        extra = "%method " + " ".join(meth) + " end\n"
    words += [ORCA_BASIS[c["basis"]], "VeryTightSCF", "Bohrs"]
    if not c["ri"]:
        words += ["NoRI", "NoCOSX"]
    elif m in HYBRID:
        words += ["RIJK", "def2/JK"]
    else:  # RI-J in the same fitting basis as DUSK
        words += ["RI"]
        extra += '%basis AuxJ "def2/JK" end\n'
    s = "! " + " ".join(words) + f"\n%pal nprocs {threads} end\n%maxcore 1500\n" + extra
    s += f"* xyz {c['charge']} {c['multiplicity']}\n"
    s += "".join(f"{a} {p[0]:.15f} {p[1]:.15f} {p[2]:.15f}\n" for a, p in atoms)
    return s + "*\n"


def run_orca(c, atoms, threads, orca, work):
    d = work / c["id"]
    d.mkdir(parents=True, exist_ok=True)
    inp = orca_input(c, atoms, threads)
    (d / "case.inp").write_text(inp)
    with open(d / "case.out", "w") as f:
        subprocess.run([orca, "case.inp"], cwd=d, stdout=f, stderr=subprocess.STDOUT, timeout=3600)
    text = (d / "case.out").read_text(errors="replace")
    out = {"orca_input": inp}
    e = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    if "ORCA TERMINATED NORMALLY" not in text or not e or "SCF NOT CONVERGED" in text.upper():
        tail = [s for s in text.splitlines() if s.strip()][-3:]
        return {**out, "orca_error": " | ".join(tail)[:300]}
    out["orca_energy"] = float(e[-1])
    mu = re.findall(r"Total Dipole Moment\s*:\s*(\S+)\s+(\S+)\s+(\S+)", text)
    if mu and c["charge"] == 0:  # atomic units; origin-independent for a neutral molecule only
        out.update(orca_dipole_x=float(mu[-1][0]), orca_dipole_y=float(mu[-1][1]), orca_dipole_z=float(mu[-1][2]))
    v = re.search(r"Program Version (\S+)", text)
    out["orca_version"] = v.group(1) if v else ""
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--no-orca", action="store_true")
    ap.add_argument("--threads", type=int, default=int(os.environ.get("SLURM_NTASKS", "8")))
    ap.add_argument("--out", default="pyscf_orca.json")
    ap.add_argument("--merge", default="", help="an earlier result: its pyscf values are kept for cases whose pyscf grid is unchanged")
    a = ap.parse_args()
    import pyscf
    orca = None if a.no_orca else (os.environ.get("ORCA") or shutil.which("orca"))
    work = Path(os.environ.get("TMP_JOBDIR", ".")) / "orca_work"
    done = []
    old = {r["id"]: r for r in json.loads(Path(a.merge).read_text())["cases"]} if a.merge else {}
    for c in CASES:
        if a.only not in c["id"]:
            continue
        atoms = atoms_bohr(c["xyz"])
        r = {k: v for k, v in c.items() if k not in ("field", "charges", "orca", "ri", "grid")}
        r["pyscf_grid"] = f"{c['grid'][0]}x{c['grid'][1]}"
        prev = old.get(c["id"], {})
        kept = "pyscf_energy" in prev and prev.get("pyscf_grid", "150x974") == r["pyscf_grid"]
        r["jk"] = "ri" if c["ri"] else "exact"
        r["ecp"] = any(s in ("I", "Ag") for s, _ in atoms)
        fx, fy, fz = c["field"] or (0.0, 0.0, 0.0)
        r.update(field_x=fx, field_y=fy, field_z=fz, n_charges=len(c["charges"] or []))
        for k, (qp, x, y, z) in enumerate(c["charges"] or []):
            r.update({f"q{k}": qp, f"qx{k}": x, f"qy{k}": y, f"qz{k}": z})
        for name, fn in (("pyscf", lambda: run_pyscf(c, atoms, a.threads)), ("orca", lambda: run_orca(c, atoms, a.threads, orca, work))):
            if name == "orca" and not (orca and c["orca"]):
                continue
            if name == "pyscf" and kept:
                r.update({k: v for k, v in prev.items() if k.startswith("pyscf_") and k != "pyscf_note"})
                continue
            try:
                r.update(fn())
            except Exception as e:  # a failure is a result: recorded, never patched
                r[f"{name}_error"] = f"{type(e).__name__}: {e}"[:300]
        done.append(r)
        print(c["id"], r.get("pyscf_energy", r.get("pyscf_error")), r.get("orca_energy", r.get("orca_error", "-")), flush=True)
        head = {"pyscf": pyscf.__version__, "pyscf_grid_default": f"{PYSCF_GRID[0]} radial x {PYSCF_GRID[1]} angular, unpruned",
                "orca_grid": "DefGrid3 with AngularGrid 7 (Lebedev-770) and IntAcc 8", "aux_basis": "def2-universal-jkfit", "bohr_per_angstrom": BOHR_PER_ANGSTROM}
        Path(a.out).write_text(json.dumps({**head, "cases": done}, indent=1) + "\n")


if __name__ == "__main__":
    main()
