"""Extend the bundled def2 Gaussian94 files in data/basis to Rb-Rn (Z = 37..86) from occ's local BSE JSON files.

    python -I tools\\convert_occ_basis.py [--occ-basis DIR]

For def2-svp, def2-tzvp (orbital shells + the def2 ECP of every element that has one) and def2-universal-jkfit
(auxiliary shells) the existing text for Z <= 36 is kept verbatim; everything from the first element with Z > 36 on is
regenerated, so the script can be run again. Numbers are copied as the strings of the JSON (no float round trip).
A general contraction (several coefficient columns on one exponent list) becomes one shell per column, zero
coefficients dropped. ECP sections follow the Basis Set Exchange gaussian94 layout ("SYM-ECP lmax ncore", block
"l-ul potential" for the local part first, then l = 0 .. lmax-1), appended after all basis blocks.
No internet access: the JSON files are read-only inputs.
"""
import argparse
import json
import re
from pathlib import Path

SYMBOLS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
           "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
           "Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn").split()
LETTER = "SPDFGHIKLMN"
FILES = {"def2-svp": True, "def2-tzvp": True, "def2-universal-jkfit": False}  # name -> has ECP sections
HERE = Path(__file__).resolve().parent
DEFAULT_JSON = Path(r"C:\Users\Lukas\source\repos\NoSpherA2_TEST\occ\share\basis")
ELEMENT_LINE = re.compile(r"^([A-Z][a-z]?)\s+0\s*$")


def shells(el):
    out = []
    for sh in el["electron_shells"]:
        ls = sh["angular_momentum"]
        for k, coef in enumerate(sh["coefficients"]):
            l = ls[k] if len(ls) > 1 else ls[0]
            pairs = [(e, c) for e, c in zip(sh["exponents"], coef) if float(c) != 0.0]
            out.append((l, pairs))
    return out


def basis_block(sym, el):
    lines = [f"{sym:<6} 0"]
    for l, pairs in shells(el):
        lines.append(f"{LETTER[l]}  {len(pairs):3d}   1.00")
        lines += [f"  {e:>22}  {c:>22}" for e, c in pairs]
    lines.append("****")
    return lines


def ecp_block(sym, el):
    pots = el["ecp_potentials"]
    lmax = max(p["angular_momentum"][0] for p in pots)
    ncore = el["ecp_electrons"]
    local = [p for p in pots if p["angular_momentum"][0] == lmax]
    semi = sorted((p for p in pots if p["angular_momentum"][0] != lmax), key=lambda p: p["angular_momentum"][0])
    assert len(local) == 1 and [p["angular_momentum"][0] for p in semi] == list(range(lmax)), sym
    lines = [f"{sym:<6} 0", f"{sym}-ECP {lmax:3d} {ncore:4d}"]
    for p in local + semi:
        (c,) = p["coefficients"]
        lines += [f"{LETTER[p['angular_momentum'][0]].lower()}-ul potential", f"{len(c):3d}"]
        lines += [f"{n}   {e:>16}   {co:>16}" for n, e, co in zip(p["r_exponents"], p["gaussian_exponents"], c)]
    return lines


def convert(name, has_ecp, jdir, outdir):
    path = outdir / f"{name}.gbs"
    text = path.read_text().split("\n")
    cut = len(text)
    for i, ln in enumerate(text):
        m = ELEMENT_LINE.match(ln)
        if m and SYMBOLS.index(m.group(1)) + 1 > 36:
            cut = i
            break
    keep = text[:cut]
    while keep and (keep[-1] == "" or keep[-1].startswith("! Z = 37")):  # our own marker of an earlier run
        keep.pop()
    els = json.loads((jdir / f"{name}.json").read_text())["elements"]
    out = keep + ["", f"! Z = 37..86 added from occ share/basis/{name}.json by tools/convert_occ_basis.py"]
    for z in range(37, 87):
        out += basis_block(SYMBOLS[z - 1], els[str(z)])
    if has_ecp:
        out += ["", "! def2 effective core potentials (scalar, Stuttgart-Cologne form), power n in r^(n-2)"]
        for z in range(37, 87):
            out += ecp_block(SYMBOLS[z - 1], els[str(z)])
    with open(path, "w", newline="\n") as f:  # LF, as the existing files (write_text would give CRLF on Windows)
        f.write("\n".join(out) + "\n")
    print(f"{path}: kept {len(keep)} lines, now {len(out)}")


def convert_new(name, zmax, jdir, outdir):
    """A whole new orbital basis file (Z = 1..zmax, with the ECPs the JSON has) from occ's JSON, e.g. def2-svpd (def2-SVP plus diffuse
    functions; occ's local share has no aug-cc-pVDZ) up to 36 and def2-qzvpp up to 86."""
    els = json.loads((jdir / f"{name}.json").read_text())["elements"]
    out = [f"! Basis set: {name}, Z = 1..{zmax}, from occ share/basis/{name}.json by tools/convert_occ_basis.py --new", ""]
    for z in range(1, zmax + 1):
        out += basis_block(SYMBOLS[z - 1], els[str(z)])
    ecps = [z for z in range(1, zmax + 1) if els[str(z)].get("ecp_potentials")]
    if ecps:
        out += ["", "! def2 effective core potentials (scalar, Stuttgart-Cologne form), power n in r^(n-2)"]
    for z in ecps:
        out += ecp_block(SYMBOLS[z - 1], els[str(z)])
    with open(outdir / f"{name}.gbs", "w", newline="\n") as f:
        f.write("\n".join(out) + "\n")
    print(f"{outdir / (name + '.gbs')}: {len(out)} lines")


GOLDEN_ELEMENTS = (37, 47, 53, 54, 55, 57, 58, 70, 71, 74, 79, 80, 82, 86)  # Rb Ag I Xe Cs La Ce Yb Lu W Au Hg Pb Rn


def golden(jdir, outdir):
    """tests/ref/ecp_roundtrip.txt: numbers straight from the JSON strings, for the C++ round-trip test.
    BASIS name Z ncore lmax nshells nblocks / SHELL l nprim + exponent coefficient lines / BLOCK nterms + power exponent
    coefficient lines (local part first, then l = 0 .. lmax-1)."""
    out = []
    for name in ("def2-svp", "def2-tzvp"):
        els = json.loads((jdir / f"{name}.json").read_text())["elements"]
        for z in GOLDEN_ELEMENTS:
            el = els[str(z)]
            pots = el["ecp_potentials"]
            lmax = max(p["angular_momentum"][0] for p in pots)
            order = sorted(pots, key=lambda p: (p["angular_momentum"][0] != lmax, p["angular_momentum"][0]))
            sh = shells(el)
            out.append(f"BASIS {name} {z} {el['ecp_electrons']} {lmax} {len(sh)} {len(order)}")
            for l, pairs in sh:
                out.append(f"SHELL {l} {len(pairs)}")
                out += [f"{float(e)!r} {float(c)!r}" for e, c in pairs]
            for p in order:
                (c,) = p["coefficients"]
                out.append(f"BLOCK {len(c)}")
                out += [f"{n} {float(e)!r} {float(co)!r}" for n, e, co in zip(p["r_exponents"], p["gaussian_exponents"], c)]
    with open(outdir / "ecp_roundtrip.txt", "w", newline="\n") as f:
        f.write("\n".join(out) + "\n")
    print(f"{outdir / 'ecp_roundtrip.txt'}: {len(GOLDEN_ELEMENTS)} elements x 2 basis sets")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--occ-basis", type=Path, default=DEFAULT_JSON)
    ap.add_argument("--golden", action="store_true", help="also write tests/ref/ecp_roundtrip.txt for the C++ round-trip test")
    ap.add_argument("--new", help="comma-separated basis names to convert in full (Z <= --zmax) instead of extending the def2 files")
    ap.add_argument("--zmax", type=int, default=36, help="last element of --new (def2-qzvpp: 86)")
    a = ap.parse_args()
    if a.new:
        for n in a.new.split(","):
            convert_new(n, a.zmax, a.occ_basis, HERE.parent / "data" / "basis")
        raise SystemExit(0)
    for n, e in FILES.items():
        convert(n, e, a.occ_basis, HERE.parent / "data" / "basis")
    if a.golden:
        golden(a.occ_basis, HERE.parent / "tests" / "ref")
