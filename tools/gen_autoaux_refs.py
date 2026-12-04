"""pyscf AutoAux references for tests/ref/autoaux_pyscf.txt (test "jk: AutoAux against pyscf, shell by shell").

Usage:  python gen_autoaux_refs.py <dir with DUSK's data/basis/*.gbs> > autoaux_pyscf.txt
        python gen_autoaux_refs.py <basis dir> --orca <work dir>    ($ORCA = orca binary): ORCA's AutoAux of a few
                                                                    elements against pyscf, printed as a table

pyscf.df.autoaux._auto_aux_element is called directly on DUSK's own basis files: pyscf's autoaux() takes
basis_set_exchange's implementation instead when that package is installed. Output lines: basis Z l exponent (bohr^-2).

ECP elements of the def2 sets (Z > 36): the paper (Stoychev, Auer, Neese, JCTC 13, 554 (2017), p. 556) takes l_val from
the electrons outside the ECP; pyscf ignores the ECP (a TODO there; for Rb, Sr, Cs, Ba it raises an IndexError, since
l_val = 2 exceeds the basis' l_max = 1). For these elements pyscf is called with a stand-in Z that has the same l_val
(valence configuration below) and the same l_inc (2, Z > 18); pyscf uses Z for nothing else.
"""
import importlib
import os
import subprocess
import sys
from pathlib import Path

import pyscf
from pyscf import gto
from pyscf.gto.basis import parse_gaussian

autoaux = importlib.import_module("pyscf.df.autoaux")  # the module; pyscf.df.autoaux as an attribute is the function

ELEMENTS = "H B C N O F Na Si Cl K Ca Ti Fe Cu Zn Br Rb Sr Ag I Cs Ba Au".split()
BASES = ["def2-svp", "def2-tzvp", "cc-pvdz"]
# l_val of the def2 valence: ECP28 leaves 4s4p(4d)5s(5p), ECP46 5s5p6s, ECP60 5s5p5d6s
ECP_LVAL = {"Rb": 1, "Sr": 1, "Ag": 2, "I": 2, "Cs": 1, "Ba": 1, "Au": 2}
STANDIN_Z = {1: 19, 2: 21, 3: 57}  # K, Sc, La: l_val 1, 2, 3 in pyscf's table, all with Z > 18
ORCA_CASES = [("def2-svp", s) for s in "H O Cl K Ca Fe Br Rb Sr Ag I Cs Ba Au".split()] + \
             [("cc-pvdz", s) for s in "O Ca Cu".split()]


def has(bdir, basis, sym):
    return any(l.split() == [sym, "0"] for l in (bdir / f"{basis}.gbs").read_text().splitlines())


def pyscf_aux(bdir, basis, sym):
    z = gto.charge(sym)
    if basis.startswith("def2") and z > 36:
        z = STANDIN_Z[ECP_LVAL[sym]]
    # only the element's own block: parse_gaussian.load(file, "Rb") reads a garbled Rb from the ECP section of the file
    lines = (bdir / f"{basis}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split() == [sym, "0"])
    block = "\n".join(lines[i:next(k for k in range(i, len(lines)) if lines[k].startswith("****")) + 1])
    etb = autoaux._auto_aux_element(z, parse_gaussian.parse(block, sym))
    return sorted((l, a) for l, n, emin, beta in etb for a in (emin * beta ** i for i in range(n)))


def orca_aux(bdir, wd, basis, sym):
    """ORCA's AuxC set for one atom: the def2 keyword brings the def2 ECP for Z > 36, NewGTO the orbital basis of the file"""
    lines = (bdir / f"{basis}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split() == [sym, "0"])
    gto_lines = [f"  NewGTO {sym}"]
    i += 1
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        gto_lines.append(f"   {t.upper()} {int(n)}")
        for k in range(int(n)):
            e, c = lines[i + 1 + k].replace("D", "E").split()[:2]
            gto_lines.append(f"    {k + 1} {e} {c}")
        i += int(n) + 1
    gto_lines.append("  end")
    z = gto.charge(sym)
    kw = "def2-SVP" if basis.startswith("def2") else "cc-pVDZ"
    inp = "\n".join([f"! UHF RI-MP2 {kw} AutoAux PrintBasis", "%scf MaxIter 1 end", "%basis", *gto_lines, "end",
                     f"* xyz 0 {1 + z % 2}", f"{sym} 0 0 0", "*", ""])
    d = wd / f"{basis}_{sym}"
    d.mkdir(parents=True, exist_ok=True)
    (d / "a.inp").write_text(inp)
    if not (d / "a.out").exists():  # rerun: delete the work dir
        subprocess.run(f"nice {os.environ['ORCA']} a.inp > a.out 2>&1", shell=True, cwd=d)
    out = (d / "a.out").read_text(errors="replace")
    block = out.split("AUXILIARY/C BASIS SET IN INPUT FORMAT")[1].split("end;")[0]
    res, l = [], None
    for ln in block.splitlines():
        t = ln.split()
        if len(t) == 2 and t[0] in "SPDFGHIK" and t[1] == "1":
            l = "SPDFGHIK".index(t[0])
        elif len(t) == 3 and l is not None and t[0] == "1":
            res.append((l, float(t[1])))
    return sorted(res)


def by_l(shells):
    out = {}
    for l, a in shells:
        out.setdefault(l, []).append(a)
    return out


def main():
    bdir = Path(sys.argv[1])
    if "--orca" in sys.argv:
        wd = Path(sys.argv[sys.argv.index("--orca") + 1])
        print("| basis | element | pyscf n per l | ORCA n per l | max rel. diff of common shells |")
        print("|---|---|---|---|---|")
        for basis, sym in ORCA_CASES:
            p, o = by_l(pyscf_aux(bdir, basis, sym)), by_l(orca_aux(bdir, wd, basis, sym))
            diff = max((abs(x - y) / y for l in p if l in o and len(p[l]) == len(o[l]) for x, y in zip(o[l], p[l])), default=0)
            fmt = lambda d: " ".join(f"{len(d.get(l, []))}" for l in range(max(d) + 1))
            print(f"| {basis} | {sym} | {fmt(p)} | {fmt(o)} | {diff:.1e} |")
        return
    print(f"# AutoAux of pyscf {pyscf.__version__} (pyscf.df.autoaux._auto_aux_element) on DUSK's data/basis files")
    print("# generated by tools/gen_autoaux_refs.py; lines: basis Z l exponent (bohr^-2), sorted by l and exponent")
    for basis in BASES:
        for sym in ELEMENTS:
            if has(bdir, basis, sym):
                for l, a in pyscf_aux(bdir, basis, sym):
                    print(f"{basis} {gto.charge(sym)} {l} {a:.17g}")


if __name__ == "__main__":
    main()
