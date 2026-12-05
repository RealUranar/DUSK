"""pyscf and ORCA references for DUSK's MP2 on an ROHF reference (tests/test_mp2.cpp, "mp2: ROHF ...").

Both programs compute the same definition: semicanonical ROHF-MP2 (RMP2 of Knowles, Andrews, Amos, Handy, Pople,
Chem. Phys. Lett. 186, 130 (1991); its second-order energy equals ROHF-MBPT(2) of Lauderdale et al.):
  * the spin Fock matrices F_alpha, F_beta of the ROHF density, F_s diagonalised within the occupied and within the
    virtual orbitals of spin s (alpha occupied = doubly + singly occupied, beta virtual = singly occupied + virtual);
  * doubles: UMP2 with these semicanonical orbitals and the diagonal of F_s as orbital energies;
  * singles: sum_s sum_ia |F^s_ia|^2 / (e_i - e_a) (non-zero for ROHF), over the active occupied orbitals;
  * frozen core: the lowest semicanonical orbitals of each spin.
pyscf 2.15.1: mp.MP2 on an ROHF object dispatches to pyscf.mp.romp2.ROMP2 (DF: pyscf.mp.dfromp2.DFROMP2).
ORCA 6.1.1: "! ROHF MP2" prints "RO-MP2: semicanonical orbital energies" and "ROMP2-ALPHA / -BETA SINGLES".

Molecules (def2-SVP, coordinates in bohr with bite's constant for both programs): CH3 (tests/ref/geom/ch3.xyz), NH2,
OH, O2 triplet (1.208 A). ORCA with ExtremeSCF: under VeryTightSCF its ROHF orbitals are loose enough to move
ROHF-MP2 by 5e-9 to 1.6e-8 Eh (CH3, NH2, O2); with ExtremeSCF it agrees with pyscf within 1e-10. Frozen core 0 and the chemical core (1, O2: 2). Density fitting: pyscf with DUSK's own
data/basis/def2-svp-rifit.gbs; ORCA RI-MP2 with its def2-SVP/C (reported; equal to the file if the numbers agree).
Writes tests/ref/rohf_mp2.txt. Usage (head node, ORCA loaded: module load orca/6.1.1-avx2):
    nice ~/source/dusk-pyscf/env/bin/python -I tools/gen_rohf_mp2_refs.py <repo root> <work dir>
"""
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pyscf
from pyscf import df, gto, mp, scf
from pyscf.gto.basis import parse_gaussian

BOHR_PER_ANGSTROM = 1.8897261246257702  # bite::bohr_per_angstrom
ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent
WORK = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("rohf_mp2_runs")
AUX = ROOT / "data" / "basis" / "def2-svp-rifit.gbs"


def ch3():
    lines = (ROOT / "tests" / "ref" / "geom" / "ch3.xyz").read_text().split("\n")[2:]
    return [(l.split()[0], tuple(map(float, l.split()[1:4]))) for l in lines if l.strip()]


# label, atoms (angstrom), multiplicity, chemical frozen core
CASES = [
    ("CH3", ch3(), 2, 1),
    ("NH2", [("N", (0, 0, 0)), ("H", (0, 0.803615, 0.634655)), ("H", (0, -0.803615, 0.634655))], 2, 1),
    ("OH", [("O", (0, 0, 0)), ("H", (0, 0, 0.9697))], 2, 1),
    ("O2", [("O", (0, 0, 0)), ("O", (0, 0, 1.208))], 3, 2),
]


# ORCA's default guess lands OH on a higher ROHF solution (-75.3205918, 6.05e-4 Eh above pyscf's, with singles of
# -0.0248 Eh); started from its UHF orbitals (MORead) it finds pyscf's solution
UHF_START = {"OH"}


def bohr(atoms):
    return [(s, tuple(x * BOHR_PER_ANGSTROM for x in r)) for s, r in atoms]


def pyscf_case(atoms, mult, nfc):
    mol = gto.M(atom=bohr(atoms), basis="def2-svp", unit="Bohr", spin=mult - 1, verbose=0)
    mf = scf.ROHF(mol)
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-13, 1e-9, 300
    mf.kernel()
    assert mf.converged
    m = mp.MP2(mf, frozen=nfc)
    assert type(m).__name__ == "ROMP2"
    m.kernel()
    aux = {s: parse_gaussian.load(str(AUX), s) for s in set(mol.elements)}
    d = mp.dfromp2.DFROMP2(mf, frozen=nfc)
    d.with_df = df.DF(mol, auxbasis=aux)
    d.kernel()
    return dict(e_hf=mf.e_tot, e_mp2=m.e_tot, singles=m.e_corr_singles, ss=m.e_corr_ss, os=m.e_corr_os,
                e_dfmp2=d.e_tot, df_singles=d.e_corr_singles, naux=df.DF(mol, auxbasis=aux).get_naoaux())


def orca_case(label, atoms, mult, nfc, ri):
    name = f"{label}_{'ri' if ri else 'conv'}_fc{nfc}"
    wd = WORK / name
    wd.mkdir(parents=True, exist_ok=True)
    xyz = "\n".join(f"{s:2s} {x:20.15f} {y:20.15f} {z:20.15f}" for s, (x, y, z) in bohr(atoms))
    orca = shutil.which("orca")
    start = ""
    if label in UHF_START:
        (wd / "uhf.inp").write_text(f"! UHF def2-SVP NoRI ExtremeSCF Bohrs\n%maxcore 1000\n%pal nprocs 4 end\n* xyz 0 {mult}\n{xyz}\n*\n")
        subprocess.run(f"nice {orca} uhf.inp > uhf.out 2>&1", shell=True, cwd=wd)
        start = ' MORead\n%moinp "uhf.gbw"'
    kw = f"! ROHF {'RI-MP2 def2-SVP/C' if ri else 'MP2'} def2-SVP {'FrozenCore' if nfc else 'NoFrozenCore'} NoRI ExtremeSCF Bohrs"
    (wd / f"{name}.inp").write_text(f"{kw}{start}\n%maxcore 1000\n%pal nprocs 4 end\n* xyz 0 {mult}\n{xyz}\n*\n")
    subprocess.run(f"nice {orca} {name}.inp > {name}.out 2>&1", shell=True, cwd=wd)
    out = (wd / f"{name}.out").read_text()
    if "ORCA TERMINATED NORMALLY" not in out:
        return dict(error="ORCA failed")
    r = dict(e_hf=float(re.findall(r"Total Energy\s+:\s+(\S+) Eh", out)[-1]),
             e_tot=float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(\S+)", out)[-1]),
             semicanonical="RO-MP2: semicanonical" in out)
    s = re.findall(r"ROMP2-(ALPHA|BETA) SINGLES\s+:\s+(\S+)", out)
    r["singles"] = sum(float(v) for _, v in s) if s else float("nan")  # printed with 9 decimals
    return r


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    out = [f"# pyscf {pyscf.__version__} (mp.MP2 on ROHF = romp2.ROMP2; DF: dfromp2.DFROMP2 with data/basis/def2-svp-rifit.gbs)"
           " and ORCA 6.1.1 (ROHF MP2 / RI-MP2 def2-SVP/C; OH from UHF orbitals), def2-SVP, ROHF conv_tol 1e-13 / ExtremeSCF",
           "# case nfc naux pyscf_e_hf pyscf_e_mp2 pyscf_singles pyscf_ss pyscf_os pyscf_e_dfmp2 orca_e_hf orca_e_mp2 orca_singles orca_e_rimp2"]
    for label, atoms, mult, core in CASES:
        for nfc in (0, core):
            p = pyscf_case(atoms, mult, nfc)
            oc = orca_case(label, atoms, mult, nfc, False)
            ori = orca_case(label, atoms, mult, nfc, True)
            # a program that changed its ROHF-MP2 definition must stop the regeneration, not slip into the references
            assert abs(p["df_singles"] - p["singles"]) < 1e-10, (label, nfc, p["df_singles"], p["singles"])
            for o in (oc, ori):
                assert "error" in o or o["semicanonical"], (label, nfc, o)
            row = [label, nfc, p["naux"], p["e_hf"], p["e_mp2"], p["singles"], p["ss"], p["os"], p["e_dfmp2"],
                   oc.get("e_hf", float("nan")), oc.get("e_tot", float("nan")), oc.get("singles", float("nan")),
                   ori.get("e_tot", float("nan"))]
            out.append("|".join(f"{v:.12f}" if isinstance(v, float) else str(v) for v in row))
            print(out[-1], "orca conv:", oc, "orca ri:", ori, flush=True)
    (ROOT / "tests" / "ref" / "rohf_mp2.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
