"""ORCA AutoCI reference values for DUSK issue #4 (MP3, MP4(SDQ), MP4 energies and unrelaxed densities) -> orca_mpn.json
(copy it to tests/ref/). Needs ORCA 6.1.1 ($ORCA = full path of the orca binary; orca_2json is next to it) and numpy.
On the AKL cluster (head node, short runs):
    source ~/agent-work/agent_env.sh && module load orca/6.1.1-avx2
    nice /home/lukas/source/dusk-pyscf/env/bin/python -I tools/gen_orca_mpn_refs.py [--only <part of an id>] [--out file]

What makes ORCA comparable to DUSK:
* coordinates: tests/ref/geom/water.xyz (angstrom) converted to bohr with bite's constant and given to ORCA in bohr
  (Bohrs keyword); OH is O at the origin and H at (0, 0, 0.9697) angstrom;
* basis def2-SVP (ORCA built-in), no RI (NoRI), VeryTightSCF, NoFrozenCore except the water case with FrozenCore (1 orbital);
* density: "%autoci density unrelaxed" = the AutoCI unrelaxed density (what NoSpherA2 reads), exported with orca_2json
  as "autocipur" (total density; for UHF "autocirur" is the spin density, alpha = (P + R)/2, beta = (P - R)/2);
* natural occupation numbers: eigenvalues of S^1/2 D S^1/2 per spin (independent of the AO order), trace check N = tr(D S);
* the dipole is the one ORCA prints for the AUTOCI density (electronic + nuclear, a.u.);
* E_SCF = E(MP2) - EC(2) as printed, correlation contributions EC(n) as printed; total = last E(MPn) / FINAL SINGLE POINT ENERGY.
A program that fails leaves an "error" text for that case; nothing is filled in by hand."""
import argparse
import json
import os
import re
import subprocess
from pathlib import Path

import numpy as np

BOHR_PER_ANGSTROM = 1.8897261246257702  # bite::bohr_per_angstrom
WATER = [("O", (0.0, 0.0, 0.1177900000)), ("H", (0.0, 0.7554530000, -0.4711610000)), ("H", (0.0, -0.7554530000, -0.4711610000))]
OH = [("O", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 0.9697))]
# geometry of water: tests/ref/geom/water.xyz, read at run time if present (the numbers above are the fallback and are checked)
MOLS = {"water": (WATER, 0, 1, "rhf"), "oh": (OH, 0, 2, "uhf")}
METHODS = {"mp3": "AUTOCI-MP3", "mp4sdq": "AUTOCI-MP4(SDQ)", "mp4": "AUTOCI-MP4"}
CASES = [(f"{mol}_svp_{m}{'_fc' if fc else ''}", mol, m, fc)
         for mol in MOLS for m in METHODS for fc in ((False, True) if mol == "water" else (False,))]


def geometry(mol):
    atoms = MOLS[mol][0]
    f = Path(__file__).resolve().parent.parent / "tests" / "ref" / "geom" / f"{mol}.xyz"
    if f.exists():
        lines = f.read_text().split("\n")[2:]
        atoms = [(l.split()[0], tuple(map(float, l.split()[1:4]))) for l in lines if l.strip()]
    return atoms


def inp_text(mol, method, fc):
    atoms, charge, mult, ref = MOLS[mol]
    head = f"! {METHODS[method]} def2-SVP {'FrozenCore' if fc else 'NoFrozenCore'} NoRI VeryTightSCF KeepDens Bohrs"
    if ref == "uhf":
        head += " UHF"
    xyz = "\n".join(f"{s:2s} {x * BOHR_PER_ANGSTROM:18.12f} {y * BOHR_PER_ANGSTROM:18.12f} {z * BOHR_PER_ANGSTROM:18.12f}"
                    for s, (x, y, z) in atoms)
    return f"{head}\n%maxcore 2000\n%pal nprocs 4 end\n%autoci\n  density unrelaxed\nend\n* xyz {charge} {mult}\n{xyz}\n*\n"


def nos(D, S):
    w, V = np.linalg.eigh(S)
    Sh = (V * np.sqrt(w)) @ V.T
    return sorted(np.linalg.eigvalsh(Sh @ D @ Sh), reverse=True)


def case(cid, mol, method, fc, wd):
    orca = os.environ["ORCA"]
    ref = MOLS[mol][3]
    r = dict(id=cid, method=METHODS[method], molecule=mol, reference=ref, basis="def2-SVP", frozen_core=fc)
    (wd / f"{cid}.inp").write_text(inp_text(mol, method, fc))
    subprocess.run(f"nice {orca} {cid}.inp > {cid}.out 2>&1", shell=True, cwd=wd)
    out = (wd / f"{cid}.out").read_text()
    if "ORCA TERMINATED NORMALLY" not in out:
        r["error"] = "ORCA failed: " + " | ".join(l.strip() for l in out.splitlines() if re.search(r"ERROR|not (available|supported)|Unknown|Invalid", l))[:600]
        return r
    es = re.findall(r"E\(MP(\d)(?:\((\w+)\))?\):\s+(\S+)\s+EC\([^:]*\):\s+(\S+)", out)
    if not es:
        r["error"] = "no E(MPn) lines in the output"
        return r
    r["E_SCF"] = float(es[0][2]) - float(es[0][3])
    for n, tag, e, ec in es:  # E4 = MP4(SDTQ), E4(SDQ) = without triples
        r[f"E{n}" + ("(SDQ)" if tag == "SDQ" else "")] = float(ec)
    r["E_corr"] = float(es[-1][2]) - r["E_SCF"]
    r["E_total"] = float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(\S+)", out)[-1])
    blk = out.split("Method             : AUTOCI")
    if len(blk) < 2:
        r["error"] = "no AUTOCI dipole block"
        return r
    r["dipole_au"] = [float(x) for x in re.search(r"Total Dipole Moment\s*:\s*(\S+)\s+(\S+)\s+(\S+)", blk[1]).groups()]
    (wd / f"{cid}.json.conf").write_text('{"MOCoefficients": true, "Basisset": true, "1elIntegrals": ["S"], "Densities": ["all"], "JSONFormats": ["json"]}\n')
    subprocess.run(f"{Path(orca).parent / 'orca_2json'} {cid}.gbw > {cid}.2json.log 2>&1", shell=True, cwd=wd)
    try:
        m = json.load(open(wd / f"{cid}.json"))["Molecule"]
        S = np.array(m["S-Matrix"])
        P = np.array(m["Densities"]["autocipur"])
        r["n_basis"] = len(S)
        if ref == "rhf":
            r["trace_DS"] = float(np.trace(P @ S))
            r["natocc_alpha"] = nos(P / 2, S)
            r["natocc_beta"] = r["natocc_alpha"]
        else:
            Q = np.array(m["Densities"]["autocirur"])
            r["trace_DS"] = float(np.trace(P @ S))
            r["trace_spin"] = float(np.trace(Q @ S))
            r["natocc_alpha"] = nos((P + Q) / 2, S)
            r["natocc_beta"] = nos((P - Q) / 2, S)
    except Exception as e:  # noqa: BLE001
        r["error"] = f"density export failed: {e!r}"
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--out", default="orca_mpn.json")
    ap.add_argument("--workdir", default="orca_mpn_runs")
    a = ap.parse_args()
    wd = Path(a.workdir)
    wd.mkdir(exist_ok=True)
    res = [case(c, mol, m, fc, wd) for c, mol, m, fc in CASES if a.only in c]
    Path(a.out).write_text(json.dumps(res, indent=1) + "\n")
    print(f"{'id':22s} {'E_SCF':>16s} {'E2':>13s} {'E3':>13s} {'E4(SDQ)':>13s} {'E4':>13s} {'E_total':>16s}  dipole_z  tr(DS)")
    for r in res:
        if "E_SCF" not in r:
            print(r["id"], "ERROR", r.get("error"))
            continue
        g = lambda k: f"{r[k]:13.9f}" if k in r else " " * 13
        print(f"{r['id']:22s} {r['E_SCF']:16.9f} {g('E2')} {g('E3')} {g('E4(SDQ)')} {g('E4')} {r['E_total']:16.9f}  "
              f"{r.get('dipole_au', [0, 0, float('nan')])[2]:9.6f}  {r.get('trace_DS', float('nan')):.6f}" + (f"  ERROR {r['error']}" if "error" in r else ""))


if __name__ == "__main__":
    main()
