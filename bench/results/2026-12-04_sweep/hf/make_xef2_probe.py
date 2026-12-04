"""Probe cases for the XeF2 ECP difference: custom basis files (from DUSK's def2-tzvp.gbs) and stretched geometries.
Writes dusk_basis/xp_*.gbs, geom/xef2_r*.xyz and cases_probe.json. Run: python make_xef2_probe.py"""
import json, os, re

here = os.path.dirname(os.path.abspath(__file__))
src = open(r"D:\Claude_SCF\.claude\worktrees\wf_e1fcca6e-9da-1\data\basis\def2-tzvp.gbs").read().splitlines()

def block(el):
    i = next(k for k, r in enumerate(src) if r.split()[:2] == [el, "0"])
    j = next(k for k in range(i, len(src)) if src[k].strip() == "****")
    return src[i:j + 1]

def shells(blk):
    out, k = [], 1
    while blk[k].strip() != "****":
        n = int(blk[k].split()[1])
        out.append(blk[k:k + n + 1])
        k += n + 1
    return out

def ecp(el):
    i = next(k for k, r in enumerate(src) if r.split()[:1] == [f"{el}-ECP"])
    k, lmax = i + 1, int(src[i].split()[1])
    for _ in range(lmax + 1):
        n = int(src[k + 1].split()[0]); k += 2 + n
    return [f"{el}     0"] + src[i:k]

def write(name, drop):  # drop: {element: set of shell letters to remove}
    lines = [f"! probe basis {name}: DUSK def2-tzvp with shells {drop} removed"]
    for el in ("Xe", "F"):
        lines.append(f"{el}     0")
        for sh in shells(block(el)):
            if sh[0].split()[0] not in drop.get(el, ()):
                lines += sh
        lines.append("****")
    lines += [""] + ecp("Xe")
    os.makedirs(os.path.join(here, "dusk_basis"), exist_ok=True)
    open(os.path.join(here, "dusk_basis", name + ".gbs"), "w").write("\n".join(lines) + "\n")

write("xp_full", {})
write("xp_nof_F", {"F": {"F"}})
write("xp_nof_Xe", {"Xe": {"F"}})
write("xp_nod_F", {"F": {"F", "D"}})
cases = []
for name in ("xp_full", "xp_nof_F", "xp_nof_Xe", "xp_nod_F"):
    cases.append(dict(id=f"x_{name}", geom="xef2", basis=name, ref="rhf", charge=0, mult=1, jk="auto", orca=False))
for r in (2.3, 3.0):
    g = f"xef2_r{r}"
    open(os.path.join(here, "geom", g + ".xyz"), "w").write(f"3\n{g}\nXe 0 0 0\nF 0 0 {r}\nF 0 0 {-r}\n")
    cases.append(dict(id=f"x_r{r}", geom=g, basis="xp_full", ref="rhf", charge=0, mult=1, jk="auto", orca=False))
# one F only (doublet would need UHF): use XeF+ cation, closed shell
open(os.path.join(here, "geom", "xef.xyz"), "w").write("2\nXeF+\nXe 0 0 0\nF 0 0 1.977\n")
cases.append(dict(id="x_xefp", geom="xef", basis="xp_full", ref="rhf", charge=1, mult=1, jk="auto", orca=False))
json.dump(cases, open(os.path.join(here, "cases_probe.json"), "w"), indent=1)
print(len(cases), "probe cases")
