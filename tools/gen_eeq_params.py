"""One-off converter: EEQ parameter table from the Apache-2.0 Fortran sources -> src/eeq/eeq_params.cpp.

Reads (at the pinned commits below, downloaded from raw.githubusercontent.com, or from a local directory laid out like
the repositories, --local DIR/<repo>/<path>; both repositories are Apache-2.0, see data/eeq/README.md):
  github.com/grimme-lab/multicharge @ MULTICHARGE_COMMIT  src/multicharge/param/eeq2019.f90
      arrays eeq_chi, eeq_eta, eeq_kcnchi, eeq_rad (Z = 1..103, atomic units)
  github.com/grimme-lab/mctc-lib @ MCTC_COMMIT              src/mctc/data/covrad.f90
      array covalent_rad_2009 (Angstrom, Pyykko and Atsumi 2009, metals decreased by 10 %)
Only the numbers are read (regular expression over the array initialisers, kept as the decimal text of the source); no
Fortran code is used.

Usage:   python3 tools/gen_eeq_params.py          (writes src/eeq/eeq_params.cpp; check with git diff)
"""
import re
import sys
import urllib.request
from pathlib import Path

MULTICHARGE_COMMIT = "aa2daadb0d34c98b971be8638cc264ec825d49a5"
MCTC_COMMIT = "71a21af5de3bf3e08d1e70bc91848fd539f90173"
ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "src" / "eeq" / "eeq_params.cpp"
MAXZ = 103
SYMBOLS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo "
           "Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg "
           "Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr").split()

HEADER = """// EEQ parameter tables (Z = 1..103). DATA ONLY, no code is taken from the source below.
//
// Electronegativity-equilibration model of D4: E. Caldeweyher, S. Ehlert, A. Hansen, H. Neugebauer, S. Spicher,
// C. Bannwarth, S. Grimme, J. Chem. Phys. 150, 154122 (2019), doi:10.1063/1.5090222.
//
// Source of chi, eta, kcn, rad (atomic units):
//   repository  https://github.com/grimme-lab/multicharge
//   commit      %s
//   file        src/multicharge/param/eeq2019.f90  (arrays eeq_chi, eeq_eta, eeq_kcnchi, eeq_rad)
//   licence     Apache-2.0 (file header "SPDX-Identifier: Apache-2.0" and LICENSE at that commit)
// Source of the covalent radii (Angstrom, Pyykko and Atsumi, Chem. Eur. J. 15, 188 (2009), metals decreased by 10 %%):
//   repository  https://github.com/grimme-lab/mctc-lib
//   commit      %s
//   file        src/mctc/data/covrad.f90  (array covalent_rad_2009; the CN uses 4/3 of it, see eeq.cpp)
//   licence     Apache-2.0 (LICENSE at that commit)
// Licence text and notice: data/eeq/LICENSE, data/eeq/README.md. Generated from those files by a one-off script;
// the numbers are not edited by hand.
#include "eeq/eeq_params.hpp"

namespace dusk::eeq {

namespace {
// chi [Eh/e], eta [Eh/e^2], kcn [Eh/e per sqrt(CN)], rad [bohr], rcov_pyykko [Angstrom]
constexpr EEQParam kTable[kMaxZ] = {
""" % (MULTICHARGE_COMMIT, MCTC_COMMIT)


def fetch(repo, commit, path, local):
    if local:
        return (Path(local) / repo / path).read_text(encoding="utf-8")
    with urllib.request.urlopen("https://raw.githubusercontent.com/%s/%s/%s" % (repo, commit, path)) as r:
        return r.read().decode("utf-8")


def array(src, name):
    """Decimal texts of the initialiser of `name(...) = [ ... ]` (comments stripped)."""
    m = re.search(r"\b%s\(max_elem\)\s*=[^\[]*\[(.*?)\]" % name, src, re.S)
    text = "\n".join(line.split("!")[0] for line in m.group(1).splitlines())
    vals = re.findall(r"([-+]?\d+\.\d+)_wp", text)
    assert len(vals) >= MAXZ, (name, len(vals))
    return vals[:MAXZ]  # covrad.f90 has 118 elements, only Z <= 103 are used


def main():
    local = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == "--local" else None
    eq = fetch("grimme-lab/multicharge", MULTICHARGE_COMMIT, "src/multicharge/param/eeq2019.f90", local)
    cr = fetch("grimme-lab/mctc-lib", MCTC_COMMIT, "src/mctc/data/covrad.f90", local)
    cols = [array(eq, n) for n in ("eeq_chi", "eeq_eta", "eeq_kcnchi", "eeq_rad")] + [array(cr, "covalent_rad_2009")]
    assert len(SYMBOLS) == MAXZ
    lines = []
    for z in range(MAXZ):
        lines.append("    {%s},  // %d %s" % (", ".join(c[z] for c in cols), z + 1, SYMBOLS[z]))
    tail = "};\n}  // namespace\n\nconst EEQParam& param(int Z) { return kTable[Z - 1]; }\n\n}  // namespace dusk::eeq\n"
    OUT.write_text(HEADER + "\n".join(lines) + "\n" + tail, encoding="utf-8", newline="\n")
    print("wrote", OUT)


main()
