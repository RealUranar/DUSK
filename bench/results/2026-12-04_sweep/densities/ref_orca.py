"""ORCA 6.1.1 references of the densities sweep: MP2 relaxed (%mp2 density relaxed) and AutoCI unrelaxed (MP3, MP4(SDQ),
MP4, CCSD, CCSD(T)) dipoles as printed, and Mulliken charges of every density orca_2json exports.
Usage (head node): module load orca/6.1.1-avx2; python -I ref_orca.py <orca full path> <out.json> [case ids]"""
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cases import MOLS, atoms_bohr  # noqa: E402

ORCA = sys.argv[1]
# id: (mol, ORCA method keyword, frozen core, block)
MP2REL = "%method\n  Z_Tol 1e-10\nend\n%mp2\n  density relaxed\nend\n"  # ORCA's default Z-vector tolerance 3e-5 moves the dipole by 1.3e-5
AUTOCI = "%autoci\n  density unrelaxed\nend\n"
CASES = {
    "h2o_mp2rel_fc0": ("h2o", "MP2", False, MP2REL),
    "h2o_mp2rel_fc1": ("h2o", "MP2", True, MP2REL),
    "h2o_mp3_fc0": ("h2o", "AUTOCI-MP3", False, AUTOCI),
    "h2o_mp4sdq_fc0": ("h2o", "AUTOCI-MP4(SDQ)", False, AUTOCI),
    "h2o_mp4_fc0": ("h2o", "AUTOCI-MP4", False, AUTOCI),
    "h2o_mp3_fc1": ("h2o", "AUTOCI-MP3", True, AUTOCI),
    "h2o_ccsd_fc0": ("h2o", "AUTOCI-CCSD", False, AUTOCI),
    "h2o_ccsdt_fc0": ("h2o", "AUTOCI-CCSD(T)", False, AUTOCI),
    "nh2_mp2rel_fc1": ("nh2", "MP2", True, MP2REL),
    "nh2_mp3_fc0": ("nh2", "AUTOCI-MP3", False, AUTOCI),
    "nh2_mp4sdq_fc0": ("nh2", "AUTOCI-MP4(SDQ)", False, AUTOCI),
    "nh2_mp4_fc0": ("nh2", "AUTOCI-MP4", False, AUTOCI),
    "nh2_ccsdt_fc1": ("nh2", "AUTOCI-CCSD(T)", True, AUTOCI),
}
LDIM = {"s": 1, "p": 3, "d": 5, "f": 7, "g": 9}


def inp(mol, meth, fc, block):
    _, charge, mult = MOLS[mol]
    head = f"! {meth} def2-SVP {'FrozenCore' if fc else 'NoFrozenCore'} NoRI VeryTightSCF KeepDens Bohrs" + (" UHF" if mult > 1 else "")
    xyz = "".join(f"{s:2s} {x:20.14f} {y:20.14f} {z:20.14f}\n" for s, (x, y, z) in atoms_bohr(mol))
    return f"{head}\n%maxcore 2000\n%pal nprocs 4 end\n%scf\n  ConvForced true\n  ConvCheckMode 0\n  TolE 1e-12\n  TolRMSP 1e-10\n  TolMaxP 1e-9\n  TolErr 1e-9\n  TolG 1e-8\nend\n{block}* xyz {charge} {mult}\n{xyz}*\n"


def run(cid, wd):
    mol, meth, fc, block = CASES[cid]
    (wd / f"{cid}.inp").write_text(inp(mol, meth, fc, block))
    subprocess.run(f"nice {ORCA} {cid}.inp > {cid}.out 2>&1", shell=True, cwd=wd)
    out = (wd / f"{cid}.out").read_text(errors="replace")
    r = {"method": meth, "frozen_core": fc, "mol": mol}
    if "ORCA TERMINATED NORMALLY" not in out:
        r["error"] = " | ".join(l.strip() for l in out.splitlines() if re.search(r"ERROR|rror|not (available|supported)|Unknown|Invalid", l))[:600]
        return r
    r["final_energy"] = float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(\S+)", out)[-1])
    r["e_scf"] = float(re.findall(r"Total Energy\s*:\s*(-?\d+\.\d+) Eh", out)[0])
    # every dipole block with the method and density lines that precede it
    dips, prev = [], 0
    for m in re.finditer(r"Total Dipole Moment\s*:\s*(\S+)\s+(\S+)\s+(\S+)", out):
        ctx, prev = out[prev:m.start()], m.end()
        lev = re.findall(r"Level\s*:\s*(.+)", ctx)
        meth_l = re.findall(r"Method\s*:\s*(.+)", ctx)
        dens_l = re.findall(r"Type of density\s*:\s*(.+)", ctx)
        dips.append({"method": meth_l[-1].strip() if meth_l else "", "density": dens_l[-1].strip() if dens_l else "", "level": lev[-1].strip() if lev else "",
                     "dipole": [float(x) for x in m.groups()]})
    r["dipoles"] = dips
    (wd / f"{cid}.json.conf").write_text('{"MOCoefficients": true, "Basisset": true, "1elIntegrals": ["S"], "Densities": ["all"], "JSONFormats": ["json"]}\n')
    subprocess.run(f"{Path(ORCA).parent / 'orca_2json'} {cid}.gbw > {cid}.2json.log 2>&1", shell=True, cwd=wd)
    try:
        m = json.load(open(wd / f"{cid}.json"))["Molecule"]
        S = np.array(m["S-Matrix"])
        counts = [sum(LDIM[sh["Shell"].lower()] for sh in a["Basis"]) for a in m["Atoms"]]
        Z = np.array([float(a["NuclearCharge"]) for a in m["Atoms"]])
        assert sum(counts) == len(S), (counts, len(S))
        r["density_keys"] = list(m["Densities"].keys())
        r["mulliken"] = {}
        for k, P in m["Densities"].items():
            pop = np.einsum("ij,ji->i", np.array(P), S)
            off = np.cumsum([0] + counts)
            r["mulliken"][k] = {"charges": [float(Z[i] - pop[off[i]:off[i + 1]].sum()) for i in range(len(counts))],
                                "trace": float(pop.sum())}
    except Exception as e:  # noqa: BLE001
        r["density_error"] = repr(e)
    return r


def main():
    out_path = Path(sys.argv[2])
    wd = out_path.parent / "orca_runs"
    wd.mkdir(exist_ok=True)
    res = json.loads(out_path.read_text()) if out_path.exists() else {}
    for cid in (sys.argv[3:] or CASES):
        res[cid] = run(cid, wd)
        out_path.write_text(json.dumps(res, indent=1))
        print(cid, res[cid].get("error", "ok"), res[cid].get("density_error", ""), flush=True)


if __name__ == "__main__":
    main()
