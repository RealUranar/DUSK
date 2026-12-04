"""ORCA reference for the cases with orca=true. Usage: python ref_orca.py <cases.json> <orca binary> [id filter]
Runs sequentially (4 MPI processes each) in orca/<id>/ and writes orca/<id>.json."""
import sys, os, json, re, subprocess, time

cases_file, orca = sys.argv[1:3]
flt = sys.argv[3] if len(sys.argv) > 3 else ""
root = os.path.dirname(os.path.abspath(cases_file))
ONAME = {"sto-3g": "STO-3G", "6-31gs": "6-31G*", "def2-svp": "def2-SVP", "def2-tzvp": "def2-TZVP", "def2-qzvp": "def2-QZVP",
         "cc-pvdz": "cc-pVDZ", "cc-pvtz": "cc-pVTZ", "aug-cc-pvdz": "aug-cc-pVDZ"}

def parse(out):
    txt = open(out).read()
    r = {"normal": "ORCA TERMINATED NORMALLY" in txt, "converged": "SCF CONVERGED AFTER" in txt}
    m = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", txt)
    r["e_tot"] = float(m[-1]) if m else None
    m = re.findall(r"Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)", txt)
    r["s2"] = float(m[-1]) if m else None
    m = re.findall(r"Total Dipole Moment\s*:\s*(\S+)\s+(\S+)\s+(\S+)", txt)
    r["dipole"] = [float(x) for x in m[-1]] if m else None
    i = txt.rfind("MULLIKEN ATOMIC CHARGES")
    q = []
    for line in txt[i:].splitlines()[2:]:
        if "Sum of atomic charges" in line:
            break
        q.append(float(line.split(":")[1].split()[0]))
    r["mulliken"] = q
    # orbital energies of the last ORBITAL ENERGIES block; UHF: SPIN UP / SPIN DOWN
    i = txt.rfind("ORBITAL ENERGIES")
    blk = txt[i:txt.find("MULLIKEN", i)]
    spins, cur = [], None
    for line in blk.splitlines():
        t = line.split()
        if len(t) == 4 and t[0].isdigit():
            if cur is None or (int(t[0]) == 0 and cur):
                cur = []
                spins.append(cur)
            cur.append((float(t[1]), float(t[2])))
    r["orbitals"] = spins  # list per spin of (occ, E/Eh)
    return r

for c in json.load(open(cases_file)):
    if not c["orca"] or flt not in c["id"]:
        continue
    d = os.path.join(root, "orca", c["id"])
    os.makedirs(d, exist_ok=True)
    rows = open(os.path.join(root, "geom", c["geom"] + ".xyz")).read().splitlines()[2:]
    kw = {"rhf": "RHF", "uhf": "UHF", "rohf": "ROHF"}[c["ref"]]
    jk = "RIJK def2/JK" if c["jk"] == "ri" else "NoRI"
    inp = (f"! HF {kw} {ONAME[c['basis']]} {jk} VeryTightSCF NoFrozenCore\n%pal nprocs 4 end\n%maxcore 3000\n"
           f"%scf maxiter 300 end\n* xyz {c['charge']} {c['mult']}\n" + "\n".join(r for r in rows if r.strip()) + "\n*\n")
    open(os.path.join(d, c["id"] + ".inp"), "w").write(inp)
    t = time.time()
    with open(os.path.join(d, c["id"] + ".out"), "w") as f:
        subprocess.run(["nice", "-n", "10", orca, c["id"] + ".inp"], cwd=d, stdout=f, stderr=subprocess.STDOUT)
    res = dict(id=c["id"], seconds=time.time() - t, input=inp, **parse(os.path.join(d, c["id"] + ".out")))
    json.dump(res, open(os.path.join(root, "orca", c["id"] + ".json"), "w"), indent=1)
    print(c["id"], res["e_tot"], res["converged"], f"{res['seconds']:.0f}s", flush=True)
open(os.path.join(root, "orca", "DONE"), "w").write("done\n")
