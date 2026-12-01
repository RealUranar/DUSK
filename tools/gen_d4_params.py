"""One-off converter: D4 parameter tables from the Apache-2.0 Python sources -> src/d4/d4_params.cpp.

Reads (at the pinned commits below, downloaded from raw.githubusercontent.com, or from a local directory laid out like
the repositories, --local DIR/<repo>/<path>):
  github.com/dftd4/tad-dftd4  @ TAD_DFTD4_COMMIT   (Apache-2.0)
      src/tad_dftd4/reference/d4/params.py        refcovcn refalpha refascale refscount refsys refc secscale secalpha
      src/tad_dftd4/reference/d4/charge_eeq.py    clsq (reference charges, EEQ variant) clsh (reference hydrogen charges)
      src/tad_dftd4/data/r4r2.py                  r4 over r2 expectation values (list _r4_over_r2)
      src/tad_dftd4/damping/parameters/d4.toml    s8 a1 a2 (+ s6, s9) of bj-eeq-atm per functional
  github.com/tad-mctc/tad-mctc @ TAD_MCTC_COMMIT   (Apache-2.0)
      src/tad_mctc/data/hardness.py (_GAM), zeff.py (_ZEFF), en.py (_PAULING)
Only the numbers are read (ast.literal_eval of the list literals); no code is taken.  The gfn2 reference charges and the
D4S / D3 tables are not converted.

Usage (needs Python >= 3.11 for tomllib):   ~/dusk-work/ref-env/bin/python -I tools/gen_d4_params.py
The output is deterministic; floats are written with repr (shortest round-trip), so the C++ doubles are bit-identical
to the upstream float64 values.
"""
import ast
import sys
import tomllib
import urllib.request
from pathlib import Path

TAD_DFTD4_COMMIT = "35e136e2c0266e10e465638d74bbaddd3f0c0ed0"
TAD_MCTC_COMMIT = "6e55da416022e824c5d97d2e0c2fcc63bcc79d80"
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "src" / "d4" / "d4_params.cpp"
MAXZ = 103
NREF = 7
NW = 23


def fetch(repo, commit, path, local):
    if local:
        return (Path(local) / repo / path).read_text(encoding="utf-8")
    url = "https://raw.githubusercontent.com/%s/%s/%s" % (repo, commit, path)
    with urllib.request.urlopen(url) as r:
        return r.read().decode("utf-8")


def literal(src, name):
    """The list literal assigned to `name` (directly or as the first argument of a call such as torch.tensor)."""
    for n in ast.walk(ast.parse(src)):
        if isinstance(n, ast.Assign) and len(n.targets) == 1 and getattr(n.targets[0], "id", None) == name:
            v = n.value
            if isinstance(v, ast.Call):
                v = v.args[0]
            return ast.literal_eval(v)
    raise KeyError(name)


def flat(x):
    return [y for r in x for y in (flat(r) if isinstance(r, list) else [r])]


def fmt(v):
    return repr(float(v))


def arr(rows, f=fmt):
    return "{" + ", ".join(f(v) for v in rows) + "}"


def main():
    local = None
    if len(sys.argv) > 2 and sys.argv[1] == "--local":
        local = sys.argv[2]
    d4 = lambda p: fetch("dftd4/tad-dftd4", TAD_DFTD4_COMMIT, p, local)
    mc = lambda p: fetch("tad-mctc/tad-mctc", TAD_MCTC_COMMIT, p, local)

    params = d4("src/tad_dftd4/reference/d4/params.py")
    eeq = d4("src/tad_dftd4/reference/d4/charge_eeq.py")
    refcn = literal(params, "refcovcn")
    refalpha = literal(params, "refalpha")
    refascale = literal(params, "refascale")
    refscount = literal(params, "refscount")
    refsys = literal(params, "refsys")
    refc = literal(params, "refc")
    secscale = flat(literal(params, "secscale"))
    secalpha = literal(params, "secalpha")
    clsq = literal(eeq, "clsq")
    clsh = literal(eeq, "clsh")
    r4r2 = literal(d4("src/tad_dftd4/data/r4r2.py"), "_r4_over_r2")
    gam = literal(mc("src/tad_mctc/data/hardness.py"), "_GAM")
    zeff = literal(mc("src/tad_mctc/data/zeff.py"), "_ZEFF")
    en = literal(mc("src/tad_mctc/data/en.py"), "_PAULING")
    toml = tomllib.loads(d4("src/tad_dftd4/damping/parameters/d4.toml"))

    for name, t in (("refcn", refcn), ("refalpha", refalpha), ("refascale", refascale), ("refscount", refscount),
                    ("refsys", refsys), ("refc", refc), ("clsq", clsq), ("clsh", clsh)):
        assert len(t) == MAXZ + 1, (name, len(t))
    assert len(secscale) == 18 and len(secalpha) == 18 and all(len(r) == NW for r in secalpha)
    assert all(len(r) == NREF for r in refcn) and all(len(a) == NREF for a in refalpha)
    assert all(len(w) == NW for a in refalpha for w in a)
    for name, t in (("gam", gam), ("zeff", zeff), ("en", en), ("r4r2", r4r2)):
        assert len(t) >= MAXZ + 1, (name, len(t))

    default = toml["default"]["parameter"]["d4"]["bj-eeq-atm"]
    funcs = {}
    for name, sec in toml["parameter"].items():
        p = sec.get("d4", {}).get("bj-eeq-atm")
        if p is None or not all(k in p for k in ("s8", "a1", "a2")):
            continue
        funcs[name.lower()] = (p.get("s6", default["s6"]), p["s8"], p["a1"], p["a2"], p.get("s9", default["s9"]))
    # the toml entry "wb97x" is the original 2008 functional (doi 10.1063/1.2834918, = libxc hyb_gga_xc_wb97x); dftd4 4.3.1
    # calls that set "wb97x-2008" and uses "wb97x" for the 2013 set, which this permissive source does not carry.
    funcs["wb97x-2008"] = funcs["wb97x"]

    L = []
    L.append("""// D4 reference data (Z = 1..103). DATA ONLY, generated by tools/gen_d4_params.py - do not edit by hand.
// No code is taken from the sources below; the numbers are copied unchanged (float64, shortest round-trip repr).
//
// Model: E. Caldeweyher, S. Ehlert, A. Hansen, H. Neugebauer, S. Spicher, C. Bannwarth, S. Grimme,
// J. Chem. Phys. 150, 154122 (2019), doi:10.1063/1.5090222; E. Caldeweyher, C. Bannwarth, S. Grimme,
// J. Chem. Phys. 147, 034112 (2017), doi:10.1063/1.4993215.
//
// Sources (all Apache-2.0, file headers "SPDX-Identifier: Apache-2.0", Copyright (C) 2024 Grimme Group; the LICENSE of
// both repositories at the commits is byte-identical to data/d4/LICENSE; details in data/d4/README.md):
//   repository  https://github.com/dftd4/tad-dftd4
//   commit      %s
//   files       src/tad_dftd4/reference/d4/params.py      refcovcn, refalpha, refascale, refscount, refsys, refc, secscale, secalpha
//               src/tad_dftd4/reference/d4/charge_eeq.py  clsq, clsh
//               src/tad_dftd4/data/r4r2.py                _r4_over_r2
//               src/tad_dftd4/damping/parameters/d4.toml  d4.bj-eeq-atm per functional (repository LICENSE, no file header)
//   repository  https://github.com/tad-mctc/tad-mctc
//   commit      %s
//   files       src/tad_mctc/data/hardness.py (_GAM), zeff.py (_ZEFF), en.py (_PAULING)
#include "d4/d4_params.hpp"

namespace dusk::d4 {

namespace {
""" % (TAD_DFTD4_COMMIT, TAD_MCTC_COMMIT))

    L.append("// per element Z = 0 (dummy) .. 103: number of references is the count of refc > 0\nconstexpr RefData kRef[kMaxZ + 1] = {")
    for z in range(MAXZ + 1):
        L.append("    {%s,\n     %s,\n     %s,\n     %s,\n     %s,\n     %s,\n     %s,\n     {%s}},  // Z=%d" % (
            arr(refc[z], lambda v: str(int(v))), arr(refcn[z]), arr(clsq[z]), arr(clsh[z]),
            arr(refsys[z], lambda v: str(int(v))), arr(refascale[z]), arr(refscount[z]),
            ",\n      ".join(arr(w) for w in refalpha[z]), z))
    L.append("};\n")
    L.append("// per system index 0..17 (refsys): secscale and secalpha(i omega)\nconstexpr double kSecScale[18] = %s;" % arr(secscale))
    L.append("constexpr double kSecAlpha[18][kNFreq] = {\n    %s};\n" % ",\n    ".join(arr(r) for r in secalpha))
    n = MAXZ + 1
    L.append("// atomic data indexed by Z (0 = dummy)")
    L.append("constexpr double kZeff[%d] = %s;" % (n, arr(zeff[:n], lambda v: str(int(v)))))
    L.append("constexpr double kGam[%d] = %s;" % (n, arr(gam[:n])))
    L.append("constexpr double kEn[%d] = %s;" % (n, arr(en[:n])))
    L.append("constexpr double kR4OverR2[%d] = %s;\n" % (n, arr(r4r2[:n])))
    L.append("struct Func {\n  const char* name;\n  D4Parameters p;\n};\n"
             "// bj-eeq-atm parameters (s6, s8, a1, a2, s9) per functional, lower case\n"
             "constexpr Func kFunctionals[] = {")
    for name in sorted(funcs):
        s6, s8, a1, a2, s9 = funcs[name]
        L.append('    {"%s", {%s, %s, %s, %s, %s}},' % (name, fmt(s6), fmt(s8), fmt(a1), fmt(a2), fmt(s9)))
    L.append("};\n}  // namespace\n")
    L.append("""const RefData& ref(int Z) { return kRef[Z]; }
double sec_scale(int sys) { return kSecScale[sys]; }
const double* sec_alpha(int sys) { return kSecAlpha[sys]; }
double zeff(int Z) { return kZeff[Z]; }
double gam(int Z) { return kGam[Z]; }
double pauling_en(int Z) { return kEn[Z]; }
double r4_over_r2(int Z) { return kR4OverR2[Z]; }

const D4Parameters* find_functional(const std::string& lowercase_name) {
  for (const Func& f : kFunctionals)
    if (lowercase_name == f.name) return &f.p;
  return nullptr;
}

}  // namespace dusk::d4""")
    OUT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("wrote", OUT, "%d functionals" % len(funcs), "%d bytes" % OUT.stat().st_size)


main()
