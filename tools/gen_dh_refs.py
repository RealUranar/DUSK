"""pyscf and ORCA references for the double hybrids (tests/test_dh.cpp) -> tests/ref/dh_refs.inc.
Linux only. On the AKL head node (nice, at most 4 threads):
    module load orca/6.1.1-avx2
    ~/source/dusk-pyscf/env/bin/python -I tools/gen_dh_refs.py [--only <part of an id>] [--no-orca] [--threads 4]
    ~/source/dusk-pyscf/env/bin/python -I tools/gen_dh_refs.py --p86vwn     # -> tests/ref/dh_p86vwn.inc (pyscf only)

What makes the programs comparable:
* geometry tests/ref/geom/<xyz>.xyz in bohr with bite's constant; basis: pyscf reads DUSK's data/basis/*.gbs (orbital and
  RI basis), ORCA uses its built-in def2-SVP and def2-SVP/C;
* the functional: pyscf gets the components and weights of src/dft/xc.cpp (dh_table) as an xc string, PWPB95 through
  pyscf's register_custom_functional_ with the same libxc external parameters; ORCA gets its keyword, with libxc's PBE
  constants (XMuePBE, CBetaPBE) where PBE enters and, for PBE-QIDH, the exact lambda = 1/3 parameters (ORCA's own are
  rounded to 0.69 / 0.67 / 0.33);
* grids: pyscf (400, 1454) unpruned, grids.cutoff = 1e-300, small_rho_cutoff = 0: a converged grid, to be matched by
  DUSK's level 5 with 400 radial points; ORCA DefGrid3 with AngularGrid 7 and IntAcc 8 (not the same grid: looser
  tolerances in the test);
* MP2 part: frozen chemical core (pyscf frozen=1 per C/O; ORCA's default frozen core), exact integrals or the RI basis
  def2-svp-rifit (pyscf DF-MP2 with DUSK's file; ORCA RI-MP2 with def2-SVP/C); SCF part always with exact J/K
  (ORCA NoRI NoCOSX).
The e_pt2 of ORCA is its printed (already scaled) "MP2 CORRELATION ENERGY"; e_scf = FINAL ENERGY - e_pt2 - dispersion.
A failure is a result: written as NaN with the message in a comment, never filled in by hand."""
import argparse
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
from gen_pyscf_orca_refs import atoms_bohr, gbs  # noqa: E402

X2S = 0.1282782438530421943
QIDH = 3 ** (-1 / 3)
# key: (ax, [(libxc, weight, ext)], c_os, c_ss, d4 (s6, s8, a1, a2, s9) or None) = src/dft/xc.cpp dh_table
DH = {
    "b2plyp": (0.53, [("GGA_X_B88", 0.47, None), ("GGA_C_LYP", 0.73, None)], 0.27, 0.27, None),
    "b2gpplyp": (0.65, [("GGA_X_B88", 0.35, None), ("GGA_C_LYP", 0.64, None)], 0.36, 0.36, None),
    "mpw2plyp": (0.55, [("GGA_X_MPW91", 0.45, None), ("GGA_C_LYP", 0.75, None)], 0.25, 0.25, None),
    "dsdpbep86": (0.72, [("GGA_X_PBE", 0.28, None), ("GGA_C_P86", 0.44, None)], 0.51, 0.36, None),
    "revdsdpbep86d4": (0.69, [("GGA_X_PBE", 0.31, None), ("GGA_C_P86", 0.4224, None)], 0.5935, 0.0566, (0.5917, 0.0, 0.371, 4.201, 1.0)),
    "pwpb95": (0.50, [("GGA_X_MPW91", 0.50, [0.00444, 0.32620 / X2S ** 2, 3.7868]), ("MGGA_C_BC95", 0.731, [0.03241, 0.00250])], 0.269, 0.0, None),
    "pbe0dh": (0.5, [("GGA_X_PBE", 0.5, None), ("GGA_C_PBE", 0.875, None)], 0.125, 0.125, None),
    "pbeqidh": (QIDH, [("GGA_X_PBE", 1 - QIDH, None), ("GGA_C_PBE", 2 / 3, None)], 1 / 3, 1 / 3, None),
}
ORCA_KW = {"b2plyp": "B2PLYP", "b2gpplyp": "B2GP-PLYP", "mpw2plyp": "mPW2PLYP", "dsdpbep86": "DSD-PBEP86",
           "revdsdpbep86d4": "revDSD-PBEP86-D4/2021", "pwpb95": "PWPB95", "pbe0dh": "PBE0-DH", "pbeqidh": "PBE-QIDH"}
LIBXC_PBE = ["XMuePBE 0.2195149727645171", "CBetaPBE 0.06672455060314922"]


def case(id, xyz, mult, f, ri=False, pyscf=True, orca=True):
    return dict(id=id, xyz=xyz, mult=mult, f=f, ri=ri, pyscf=pyscf, orca=orca)


CASES = [
    *[case(f"water_{f}", "water", 1, f) for f in DH],
    case("water_b2plyp_ri", "water", 1, "b2plyp", ri=True),
    case("water_dsdpbep86_ri", "water", 1, "dsdpbep86", ri=True),
    case("ch3_b2plyp", "ch3", 2, "b2plyp"),
    case("ch3_dsdpbep86", "ch3", 2, "dsdpbep86"),
    case("ch3_pwpb95", "ch3", 2, "pwpb95"),
    case("ch3_b2plyp_ri", "ch3", 2, "b2plyp", ri=True),
]
NCORE = {"H": 0, "C": 1, "N": 1, "O": 1}


def run_pyscf(c, atoms, threads, p86vwn=False):
    from pyscf import dft, gto, lib, mp
    from pyscf.dft import libxc
    lib.num_threads(threads)
    syms = sorted({s for s, _ in atoms})
    mol = gto.M(atom=atoms, unit="Bohr", basis={s: gbs("def2-svp", s) for s in syms}, spin=c["mult"] - 1, cart=False, verbose=0)
    ax, comps, cos, css, _ = DH[c["f"]]
    if p86vwn:  # ORCA's P86: P86 on VWN5 local correlation (libxc gga_c_p86vwn), same weights
        comps = [("GGA_C_P86VWN" if n == "GGA_C_P86" else n, w, e) for n, w, e in comps]
    xs = [(n, w, e) for n, w, e in comps if "_X_" in n]
    cs = [(n, w, e) for n, w, e in comps if "_C_" in n]
    code = f"{ax!r}*HF + " + " + ".join(f"{w!r}*{n}" for n, w, _ in xs) + ", " + " + ".join(f"{w!r}*{n}" for n, w, _ in cs)
    ext = {libxc.XC_CODES[n]: e for n, w, e in comps if e}
    if ext:
        name = "DUSK_" + c["f"].upper()
        libxc.register_custom_functional_(name, code, ext_params=ext)
        code = name
    uks = c["mult"] > 1
    mf = (dft.UKS if uks else dft.RKS)(mol)
    mf.xc = code
    if ext:  # pyscf 2.15.1's do_nlc looks the custom name up in the built-in table and fails; these have no VV10
        mf.nlc = 0
    mf.grids.atom_grid, mf.grids.prune, mf.grids.cutoff, mf.small_rho_cutoff = (400, 1454), None, 1e-300, 0
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-8, 1e-14, 200
    e_scf = mf.kernel()
    if not mf.converged:
        return {"pyscf_error": "SCF not converged"}
    fc = sum(NCORE[s] for s, _ in atoms)
    if c["ri"]:
        from pyscf.mp import dfmp2, dfump2
        pt = (dfump2.DFUMP2 if uks else dfmp2.DFMP2)(mf, frozen=fc)
        pt.with_df.auxbasis = {s: gbs("def2-svp-rifit", s) for s in syms}
    else:
        pt = (mp.UMP2 if uks else mp.MP2)(mf, frozen=fc)
    pt.kernel()
    return {"pyscf_e_scf": float(e_scf), "pyscf_mp2_os": float(pt.e_corr_os), "pyscf_mp2_ss": float(pt.e_corr_ss),
            "pyscf_hyb": float(mf._numint.hybrid_coeff(mf.xc))}


def orca_input(c, atoms, threads):
    words = ["UKS" if c["mult"] > 1 else "RKS", ("RI-" if c["ri"] else "") + ORCA_KW[c["f"]], "def2-SVP", "DefGrid3",
             "VeryTightSCF", "NoRI", "NoCOSX", "Bohrs"]
    if c["ri"]:
        words.append("def2-SVP/C")
    meth = ["AngularGrid 7", "IntAcc 8.0"]
    if "PBE" in ORCA_KW[c["f"]]:
        meth += LIBXC_PBE
    if c["f"] == "pbeqidh":  # the paper's lambda = 1/3 instead of ORCA's rounded values
        meth += [f"ScalHFX {QIDH!r}", f"ScalDFX {1 - QIDH!r}", f"ScalDFC {2 / 3!r}", f"ScalLDAC {2 / 3!r}", f"ScalMP2C {1 / 3!r}"]
    s = "! " + " ".join(words) + f"\n%pal nprocs {threads} end\n%maxcore 1500\n%method " + " ".join(meth) + " end\n"
    s += f"* xyz 0 {c['mult']}\n" + "".join(f"{a} {p[0]:.15f} {p[1]:.15f} {p[2]:.15f}\n" for a, p in atoms)
    return s + "*\n"


def run_orca(c, atoms, threads, orca, work):
    d = work / c["id"]
    d.mkdir(parents=True, exist_ok=True)
    (d / "case.inp").write_text(orca_input(c, atoms, threads))
    with open(d / "case.out", "w") as f:
        subprocess.run(["nice", orca, "case.inp"], cwd=d, stdout=f, stderr=subprocess.STDOUT, timeout=3600)
    text = (d / "case.out").read_text(errors="replace")
    e = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", text)
    pt2 = re.findall(r"MP2 CORRELATION ENERGY\s*:\s*(-?\d+\.\d+)", text)
    disp = re.findall(r"Dispersion correction\s+(-?\d+\.\d+)", text)
    if "ORCA TERMINATED NORMALLY" not in text or not e or not pt2:
        return {"orca_error": " | ".join([s for s in text.splitlines() if s.strip()][-3:])[:300]}
    hfx = re.findall(r"ScalHFX\s+\.\.\.\.\s+(\S+)", text)
    e_disp = float(disp[-1]) if disp else 0.0
    return {"orca_total": float(e[-1]), "orca_pt2": float(pt2[-1]), "orca_disp": e_disp,
            "orca_e_scf": float(e[-1]) - float(pt2[-1]) - e_disp, "orca_hfx": float(hfx[-1]) if hfx else math.nan}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--no-orca", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--out", default="")
    ap.add_argument("--p86vwn", action="store_true",
                    help="only the DSD cases, pyscf with ORCA's P86 (on VWN5) -> dh_p86vwn.inc: ties dh_table's DSD "
                         "parameters to ORCA's, which were entered independently")
    a = ap.parse_args()
    import pyscf
    if a.p86vwn:
        lines = [f"// generated by tools/gen_dh_refs.py --p86vwn with pyscf {pyscf.__version__}: do not edit",
                 "// {id, pyscf with gga_c_p86vwn in place of gga_c_p86: e_scf, e_mp2_os, e_mp2_ss (unscaled)}"]
        for c in CASES:
            if "dsd" not in c["f"] or a.only not in c["id"]:
                continue
            r = run_pyscf(c, atoms_bohr(c["xyz"]), a.threads, p86vwn=True)
            v = [r.get(k, float("nan")) for k in ("pyscf_e_scf", "pyscf_mp2_os", "pyscf_mp2_ss")]
            lines.append(f'{{"{c["id"]}", ' + ", ".join("NAN" if math.isnan(x) else f"{x:.12f}" for x in v) + "},"
                         + (f"  // {r['pyscf_error']}" if "pyscf_error" in r else ""))
            print(lines[-1], flush=True)
        Path(a.out or "dh_p86vwn.inc").write_text("\n".join(lines) + "\n")
        return
    orca = None if a.no_orca else (os.environ.get("ORCA") or shutil.which("orca"))
    work = Path("orca_work")
    nan = float("nan")
    lines = [f"// generated by tools/gen_dh_refs.py with pyscf {pyscf.__version__} and ORCA 6.1.1: do not edit",
             "// {id, xyz, multiplicity, method, ri, pyscf: e_scf, e_mp2_os, e_mp2_ss (unscaled), ORCA: e_scf, e_pt2 (scaled),",
             "//  dispersion, total}; NaN: not run or failed (comment)"]
    for c in CASES:
        if a.only not in c["id"]:
            continue
        atoms = atoms_bohr(c["xyz"])
        r = {}
        for name, ok, fn in (("pyscf", c["pyscf"], lambda: run_pyscf(c, atoms, a.threads)),
                             ("orca", c["orca"] and orca, lambda: run_orca(c, atoms, a.threads, orca, work))):
            if not ok:
                continue
            try:
                r.update(fn())
            except Exception as e:  # a failure is a result: recorded, never patched
                r[f"{name}_error"] = f"{type(e).__name__}: {e}"[:300]
        g = lambda k: r.get(k, nan)  # noqa: E731
        vals = [g("pyscf_e_scf"), g("pyscf_mp2_os"), g("pyscf_mp2_ss"), g("orca_e_scf"), g("orca_pt2"), g("orca_disp"), g("orca_total")]
        num = lambda x: "NAN" if math.isnan(x) else f"{x:.12f}"  # noqa: E731
        errs = "; ".join(f"{k}: {v}" for k, v in r.items() if k.endswith("_error"))
        lines.append(f'{{"{c["id"]}", "{c["xyz"]}", {c["mult"]}, "{c["f"]}", {str(c["ri"]).lower()}, '
                     + ", ".join(num(x) for x in vals) + "}," + (f"  // {errs}" if errs else ""))
        print(lines[-1], f"hyb pyscf {r.get('pyscf_hyb')} orca {r.get('orca_hfx')}", flush=True)
    Path(a.out or "dh_refs.inc").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
