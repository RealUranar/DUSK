"""One-off converter: DFT-D3 tables from the Apache-2.0 sources -> src/d3/d3_params.cpp.

Reads (at the pinned commits below, from raw.githubusercontent.com):
  github.com/dftd3/tad-dftd3  @ TAD_DFTD3_COMMIT   (Apache-2.0)
      src/tad_dftd3/reference-c6.pt        reference C6, float64 tensor 104 x 104 x 7 x 7 (Z = 0 is a dummy)
      src/tad_dftd3/reference.py           reference coordination numbers (_load_cn, -1 = no reference)
      src/tad_dftd3/data/r4r2.py           <r4>/<r2> list (checked identical to the D4 table, which is reused)
      src/tad_dftd3/param/parameters.toml  d3.bj and d3.zero damping parameters per functional
      src/tad_dftd3/param/aliases.toml     functional-name aliases
  github.com/tad-mctc/tad-mctc @ TAD_MCTC_COMMIT   (Apache-2.0)
      src/tad_mctc/data/vdw-pairwise.pt    pairwise cut-off radii R0_AB of zero damping and ATM, bohr, 104 x 104
      src/tad_mctc/data/radii.py           COV_D3 (checked identical to the radii of src/eeq/eeq_params.cpp, reused)
Only the numbers are read: the raw float64 storage inside the .pt zip archives (the pickle in them is not loaded) and
ast.literal_eval / tomllib for the Python and TOML files; no code is taken.

Usage:   python -I tools/gen_d3_params.py
The output is deterministic; floats are written with repr (shortest round-trip), so the C++ doubles are bit-identical
to the upstream float64 values.
"""
import ast
import io
import re
import struct
import sys
import tomllib
import urllib.request
import zipfile
from pathlib import Path

TAD_DFTD3_COMMIT = "d74ed3541fa07173cf1d607a11c33f8c1771e056"
TAD_MCTC_COMMIT = "6e55da416022e824c5d97d2e0c2fcc63bcc79d80"
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "src" / "d3" / "d3_params.cpp"
NZ = 104  # Z = 0 (dummy) .. 103
NREF = 7


def fetch(repo, commit, path):
    url = "https://raw.githubusercontent.com/%s/%s/%s" % (repo, commit, path)
    with urllib.request.urlopen(url) as r:
        return r.read()


def tensor_storage(blob, count):
    """float64 values of the single storage of a torch zip archive (shape checked by the caller via count)."""
    z = zipfile.ZipFile(io.BytesIO(blob))
    pkl = [n for n in z.namelist() if n.endswith("data.pkl")]
    data = [n for n in z.namelist() if n.endswith("/data/0")]
    assert len(pkl) == 1 and len(data) == 1, z.namelist()
    assert b"DoubleStorage" in z.read(pkl[0])
    order = [n for n in z.namelist() if n.endswith("/byteorder")]
    if order:
        assert z.read(order[0]).strip() == b"little"
    raw = z.read(data[0])
    assert len(raw) == 8 * count, (len(raw), count)
    return struct.unpack("<%dd" % count, raw)


def list_in_function(src, func, var=None):
    """Literal list inside `func`: the assignment to `var`, or else the first argument of the first call."""
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, ast.FunctionDef) and node.name == func:
            for sub in ast.walk(node):
                if var and isinstance(sub, ast.Assign) and getattr(sub.targets[0], "id", None) == var:
                    return ast.literal_eval(sub.value)
                if not var and isinstance(sub, ast.Call) and sub.args and isinstance(sub.args[0], ast.List):
                    return ast.literal_eval(sub.args[0])
    raise KeyError(func)


def main():
    d3 = lambda p: fetch("dftd3/tad-dftd3", TAD_DFTD3_COMMIT, p)
    mctc = lambda p: fetch("tad-mctc/tad-mctc", TAD_MCTC_COMMIT, p)

    c6 = tensor_storage(d3("src/tad_dftd3/reference-c6.pt"), NZ * NZ * NREF * NREF)
    refcn = list_in_function(d3("src/tad_dftd3/reference.py").decode(), "_load_cn")
    r4r2 = list_in_function(d3("src/tad_dftd3/data/r4r2.py").decode(), "R4R2", "_r4_over_r2")
    params = tomllib.loads(d3("src/tad_dftd3/param/parameters.toml").decode())
    aliases = tomllib.loads(d3("src/tad_dftd3/param/aliases.toml").decode())["alias"]
    rvdw = tensor_storage(mctc("src/tad_mctc/data/vdw-pairwise.pt"), NZ * NZ)
    cov = list_in_function(mctc("src/tad_mctc/data/radii.py").decode(), "COV_D3", "_COV_2009")

    # reused tables must agree with the copies DUSK already has
    d4src = (ROOT / "src" / "d4" / "d4_params.cpp").read_text()
    d4r4 = [float(x) for x in re.search(r"kR4OverR2\[\d+\] = \{([^}]*)\}", d4src).group(1).split(",")]
    assert d4r4 == [float(x) for x in r4r2[:NZ]], "D3 r4r2 differs from the D4 table"
    eeqsrc = (ROOT / "src" / "eeq" / "eeq_params.cpp").read_text()
    eeqcov = [float(m) for m in re.findall(r"\{[^{}]*, ([0-9.]+)\},\s*// \d+", eeqsrc)]
    assert len(eeqcov) == NZ - 1 and eeqcov == [float(x) for x in cov[1:NZ]], "COV_D3 differs from the EEQ radii"

    # references: refcn >= 0 marks a present reference; they must form a prefix
    assert len(refcn) == NZ
    nref = []
    for z in range(NZ):
        present = [x >= 0 for x in refcn[z]]
        n = sum(present)
        assert present == [True] * n + [False] * (NREF - n), (z, refcn[z])
        assert z == 0 or n > 0
        nref.append(n if z > 0 else 0)
    offset, tot = [], 0
    for z in range(NZ):
        offset.append(tot)
        tot += nref[z]

    def c6at(zi, zj, a, b):
        return c6[((zi * NZ + zj) * NREF + a) * NREF + b]

    glob = [(z, a) for z in range(1, NZ) for a in range(nref[z])]
    assert len(glob) == tot
    tri = []
    for g1, (z1, a1) in enumerate(glob):
        for g2 in range(g1 + 1):
            z2, a2 = glob[g2]
            v = c6at(z1, z2, a1, a2)
            assert v == c6at(z2, z1, a2, a1) and v > 0, (z1, z2, a1, a2, v)
            tri.append(v)
    rv = []
    for zi in range(1, NZ):
        for zj in range(1, zi + 1):
            v = rvdw[zi * NZ + zj]
            assert v == rvdw[zj * NZ + zi] and v > 0
            rv.append(v)

    dflt = params["default"]["parameter"]["d3"]
    assert dflt["bj"]["s6"] == 1.0 and dflt["zero"]["s6"] == 1.0 and dflt["zero"]["rs8"] == 1.0
    assert dflt["bj"]["alp"] == 14.0 and dflt["zero"]["alp"] == 14.0 and dflt["bj"]["s9"] == 1.0
    # Corrections of the vendored parameters.toml (published values: Goerigk and Grimme, PCCP 13, 6670 (2011),
    # doi:10.1039/c0cp02984j, which are also the values of Grimme's dftd3 and of simple-dftd3's compiled table).
    # Each was checked on the cluster: simple-dftd3 1.7.0 ZeroDampingParam(method=name) gives the same energy as
    # these explicit numbers to 0.0 Eh. opbe: the toml has s8 = 2.033 (BPBE's value), the paper 2.055.
    # bop, hcth120, revpbe0: the toml has no d3.zero set at all.
    zero_fix = {"opbe": {"rs6": 0.837, "s8": 2.055}, "bop": {"rs6": 0.929, "s8": 1.975},
                "hcth120": {"rs6": 1.221, "s8": 1.206}, "revpbe0": {"rs6": 0.949, "s8": 0.792}}
    for name, z in zero_fix.items():
        e = params["parameter"][name].setdefault("d3", {})
        assert name == "opbe" or "zero" not in e, name
        e["zero"] = dict(z)
    funcs = []
    for name, entry in sorted(params["parameter"].items()):
        e = entry.get("d3", {})
        bj, zero = e.get("bj"), e.get("zero")
        if zero and "s8" not in zero:  # cf22d: d3.zero has rs6 only, no published s8 in the file -> left out
            print("skipped d3.zero of", name, zero)
            zero = None
        if not bj and not zero:
            continue
        assert not bj or set(bj) <= {"s6", "s8", "a1", "a2", "doi"}, (name, bj)
        assert not zero or set(zero) <= {"s6", "s8", "rs6", "rs8", "doi"}, (name, zero)
        assert name.isascii() and '"' not in name
        b = (bj.get("s6", 1.0), bj["a1"], bj["s8"], bj["a2"]) if bj else (0.0, 0.0, 0.0, 0.0)
        z = (zero.get("s6", 1.0), zero["rs6"], zero["s8"], zero.get("rs8", 1.0)) if zero else (0.0, 0.0, 0.0, 0.0)
        funcs.append((name, bool(bj), b, bool(zero), z))
    names = {f[0] for f in funcs}
    alias = sorted((k, v) for k, v in aliases.items() if k.isascii() and v in names and k not in names)

    r = repr
    L = []
    L.append("// DFT-D3 reference data (Z = 1..103). DATA ONLY, generated by tools/gen_d3_params.py - do not edit by hand.")
    L.append("// No code is taken from the sources below; the numbers are copied unchanged (float64, shortest round-trip repr).")
    L.append("//")
    L.append("// Model: S. Grimme, J. Antony, S. Ehrlich, H. Krieg, J. Chem. Phys. 132, 154104 (2010), doi:10.1063/1.3382344;")
    L.append("// Becke-Johnson damping: S. Grimme, S. Ehrlich, L. Goerigk, J. Comput. Chem. 32, 1456 (2011), doi:10.1002/jcc.21759.")
    L.append("//")
    L.append("// Sources (all Apache-2.0: file headers \"SPDX-Identifier: Apache-2.0\" where the file has a header; the LICENSE of")
    L.append("// both repositories at these commits is byte-identical to data/d3/LICENSE; details in data/d3/README.md):")
    L.append("//   repository  https://github.com/dftd3/tad-dftd3")
    L.append("//   commit      " + TAD_DFTD3_COMMIT)
    L.append("//   files       src/tad_dftd3/reference-c6.pt        reference C6 (raw float64 storage, 104 x 104 x 7 x 7)")
    L.append("//               src/tad_dftd3/reference.py           reference coordination numbers (_load_cn)")
    L.append("//               src/tad_dftd3/param/parameters.toml  d3.bj, d3.zero per functional (header: Apache-2.0)")
    L.append("//               (four d3.zero corrections to the published values: opbe s8, and bop, hcth120, revpbe0 added; see zero_fix in the generator)")
    L.append("//               src/tad_dftd3/param/aliases.toml     aliases (ASCII names only)")
    L.append("//   repository  https://github.com/tad-mctc/tad-mctc")
    L.append("//   commit      " + TAD_MCTC_COMMIT)
    L.append("//   files       src/tad_mctc/data/vdw-pairwise.pt    pairwise cut-off radii R0_AB (bohr)")
    L.append("// <r4>/<r2> (tad-dftd3 data/r4r2.py) and the covalent radii (tad-mctc COV_D3) equal the D4 and EEQ tables")
    L.append("// already in DUSK (checked by the generator) and are taken from there.")
    L.append('#include "d3/d3_params.hpp"')
    L.append("")
    L.append("namespace dusk::d3 {")
    L.append("")
    L.append("namespace {")
    L.append("")
    L.append("// number of references and index of the first one in the global reference list, per Z = 0..103")
    L.append("constexpr int kNRef[%d] = {%s};" % (NZ, ", ".join(str(n) for n in nref)))
    L.append("constexpr int kOffset[%d] = {%s};" % (NZ, ", ".join(str(o) for o in offset)))
    L.append("constexpr int kNGlobal = %d;" % tot)
    L.append("")
    L.append("// reference coordination numbers, [Z][ref], -1 = no reference")
    L.append("constexpr double kRefCN[%d][kMaxRef] = {" % NZ)
    for z in range(NZ):
        L.append("    {%s}," % ", ".join(r(float(x)) for x in refcn[z]))
    L.append("};")
    L.append("")
    L.append("// reference C6 (Eh bohr^6), lower triangle over the global reference index: [g1 (g1 + 1) / 2 + g2], g1 >= g2")
    L.append("constexpr double kC6[%d] = {" % len(tri))
    for i in range(0, len(tri), 8):
        L.append("    " + ", ".join(r(x) for x in tri[i:i + 8]) + ",")
    L.append("};")
    L.append("")
    L.append("// pairwise cut-off radii R0_AB (bohr), lower triangle over Z = 1..103: [(Zi - 1) Zi / 2 + Zj - 1], Zi >= Zj")
    L.append("constexpr double kRvdw[%d] = {" % len(rv))
    for i in range(0, len(rv), 8):
        L.append("    " + ", ".join(r(x) for x in rv[i:i + 8]) + ",")
    L.append("};")
    L.append("")
    L.append("struct Entry {")
    L.append("  const char* name;")
    L.append("  bool has_bj;")
    L.append("  double bj_s6, bj_a1, bj_s8, bj_a2;")
    L.append("  bool has_zero;")
    L.append("  double zero_s6, zero_rs6, zero_s8, zero_rs8;")
    L.append("};")
    L.append("// parameters.toml: d3.bj = {s6, a1, s8, a2}, d3.zero = {s6, rs6, s8, rs8}; defaults s6 = 1, rs8 = 1 filled in")
    L.append("constexpr Entry kFunctionals[] = {")
    for name, hb, b, hz, z in funcs:
        L.append('    {"%s", %s, %s, %s, %s},' % (name, "true" if hb else "false", ", ".join(r(x) for x in b),
                                                 "true" if hz else "false", ", ".join(r(x) for x in z)))
    L.append("};")
    L.append("")
    L.append("struct Alias {")
    L.append("  const char* alias;")
    L.append("  const char* name;")
    L.append("};")
    L.append("constexpr Alias kAliases[] = {")
    for a, n in alias:
        L.append('    {"%s", "%s"},' % (a, n))
    L.append("};")
    L.append("")
    L.append("}  // namespace")
    L.append("")
    L.append("int nref(int Z) { return kNRef[Z]; }")
    L.append("double refcn(int Z, int a) { return kRefCN[Z][a]; }")
    L.append("double c6ref(int Zi, int a, int Zj, int b) {")
    L.append("  int g1 = kOffset[Zi] + a, g2 = kOffset[Zj] + b;")
    L.append("  if (g1 < g2) std::swap(g1, g2);")
    L.append("  return kC6[static_cast<long>(g1) * (g1 + 1) / 2 + g2];")
    L.append("}")
    L.append("double rvdw(int Zi, int Zj) {")
    L.append("  if (Zi < Zj) std::swap(Zi, Zj);")
    L.append("  return kRvdw[(Zi - 1) * Zi / 2 + Zj - 1];")
    L.append("}")
    L.append("")
    L.append("bool find_functional(const std::string& lowercase_name, D3Damping damping, D3Parameters& out) {")
    L.append("  std::string key = lowercase_name;")
    L.append("  for (const Alias& a : kAliases)")
    L.append("    if (key == a.alias) key = a.name;")
    L.append("  for (const Entry& e : kFunctionals) {")
    L.append("    if (key != e.name) continue;")
    L.append("    out = D3Parameters{};")
    L.append("    out.damping = damping;")
    L.append("    if (damping == D3Damping::bj) {")
    L.append("      if (!e.has_bj) return false;")
    L.append("      out.s6 = e.bj_s6, out.a1 = e.bj_a1, out.s8 = e.bj_s8, out.a2 = e.bj_a2;")
    L.append("    } else {")
    L.append("      if (!e.has_zero) return false;")
    L.append("      out.s6 = e.zero_s6, out.rs6 = e.zero_rs6, out.s8 = e.zero_s8, out.rs8 = e.zero_rs8;")
    L.append("    }")
    L.append("    return true;")
    L.append("  }")
    L.append("  return false;")
    L.append("}")
    L.append("")
    L.append("std::vector<std::string> functional_names() {")
    L.append("  std::vector<std::string> v;")
    L.append("  for (const Entry& e : kFunctionals) v.emplace_back(e.name);")
    L.append("  return v;")
    L.append("}")
    L.append("")
    L.append("static_assert(kNGlobal == kOffset[kMaxZ] + kNRef[kMaxZ]);")
    L.append("")
    L.append("}  // namespace dusk::d3")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_bytes(("\n".join(L) + "\n").encode("ascii"))
    print("wrote", OUT, "references", tot, "C6", len(tri), "functionals", len(funcs), "aliases", len(alias))


if __name__ == "__main__":
    sys.exit(main())
