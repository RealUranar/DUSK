"""ORCA reference for one ORCA case of cases.py: python -I run_orca.py <case id> <nprocs> <orca binary> -> orca_<id>.json"""
import json, os, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cases as C

cid, nproc, orca = sys.argv[1], int(sys.argv[2]), sys.argv[3]
_, molname, xc, d4 = {c[0]: c for c in C.orca_cases()}[cid]
xyz, charge, mult, ref = C.MOL[molname]
atoms = [(s, tuple(x * C.BOHR_PER_ANGSTROM for x in p)) for s, p in C.read_xyz(os.path.join(os.path.dirname(os.path.abspath(__file__)), xyz))]
words = ["RKS" if ref == "rhf" else "UKS", C.XC[xc][2], "def2-SVP", "DefGrid3", "VeryTightSCF", "Bohrs", "NoRI", "NoCOSX"]
if xc in C.VV10:
    words.append("SCNL")
if xc in ("pbe", "pbe0", "revpbe"):  # libxc's PBE constants (ORCA rounds them), as tools/gen_pyscf_orca_refs.py
    pbe_consts = " XMuePBE 0.2195149727645171 CBetaPBE 0.06672455060314922"
else:
    pbe_consts = ""
if d4:
    words.append("D4")
inp = "! " + " ".join(words) + f"\n%pal nprocs {nproc} end\n%maxcore 1500\n%method AngularGrid 7 IntAcc 8.0{pbe_consts} end\n"
inp += f"* xyz {charge} {mult}\n" + "".join(f"{a} {p[0]:.15f} {p[1]:.15f} {p[2]:.15f}\n" for a, p in atoms) + "*\n"
d = os.path.abspath(f"orca_{cid}")
os.makedirs(d, exist_ok=True)
open(os.path.join(d, "case.inp"), "w").write(inp)
with open(os.path.join(d, "case.out"), "w") as f:
    subprocess.run([orca, "case.inp"], cwd=d, stdout=f, stderr=subprocess.STDOUT, timeout=7200)
txt = open(os.path.join(d, "case.out")).read()
out = {"id": cid, "input": inp}
e = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", txt)
disp = re.findall(r"Dispersion correction\s+(-?\d+\.\d+)", txt)
if e:
    out["energy"] = float(e[-1])
if disp:
    out["d4"] = float(disp[-1])
out["normal_termination"] = "ORCA TERMINATED NORMALLY" in txt
json.dump(out, open(f"orca_{cid}.json", "w"), indent=1)
print(cid, out.get("energy"), out.get("d4"), out["normal_termination"])
