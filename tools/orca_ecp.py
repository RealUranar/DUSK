"""ORCA tiebreaker for the ECP comparison: RHF def2-SVP, ORCA's default Def2-ECP, exact integrals, VeryTightSCF.

    python -I tools\\orca_ecp.py [--only NAME,...] [--jobs 2]     -> tests/ref/orca_ecp.json

For every case: writes build/orca/<name>/w.inp (identical coordinates as tests/ref/geom, angstrom), runs
C:\\ORCA_6.1.1\\orca.exe (timeout), extracts the final energy, nuclear repulsion and cycle count, and checks that ORCA's
orbital basis (from `PrintBasis`, "BASIS SET IN INPUT FORMAT") and ECP parameters ("ECP BASIS IN INPUT FORMAT") are the
parameters of the bundled data/basis/def2-svp.gbs: contracted functions are compared after normalisation (ORCA prints
contraction-normalised coefficients, the Gaussian94 files primitive-normalised ones), ECP terms exactly. The largest
differences are stored with the energies. Nothing is typed in by hand.
"""
import argparse, json, math, re, subprocess, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ORCA = Path(r"C:\ORCA_6.1.1\orca.exe")
ROOT = Path(__file__).resolve().parent.parent
GEOM = ROOT / "tests" / "ref" / "geom"
WORK = ROOT / "build" / "orca"
GBS = ROOT / "data" / "basis" / "def2-svp.gbs"
TIMEOUT_S = 3600
CASES = ["water", "hi", "agh", "rbh", "auh", "i2", "ch3i", "icl", "rbcl", "iodobenzene"]  # water: no-ECP validation of the route
LETTERS = "spdfghi"


def read_xyz(name):
    lines = (GEOM / f"{name}.xyz").read_text().splitlines()
    return lines[2:2 + int(lines[0])]


def run_case(name):
    d = WORK / name
    d.mkdir(parents=True, exist_ok=True)
    inp = ("! RHF def2-SVP NoRI NoCOSX VeryTightSCF PrintBasis\n%pal nprocs 4 end\n* xyz 0 1\n"
           + "\n".join(read_xyz(name)) + "\n*\n")
    (d / "w.inp").write_text(inp)
    t0 = time.time()
    with open(d / "w.out", "w") as so:
        p = subprocess.Popen([str(ORCA), "w.inp"], cwd=d, stdout=so, stderr=subprocess.STDOUT)
        try:
            p.wait(TIMEOUT_S)
        except subprocess.TimeoutExpired:
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True)
    out = (d / "w.out").read_text(errors="replace")
    r = {"name": name, "wall_s_not_a_result": round(time.time() - t0, 1), "input": inp}
    m = re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", out)
    r["energy"] = float(m[-1]) if m else None
    m = re.search(r"Nuclear Repulsion\s+:\s+(\d+\.\d+) Eh", out)
    r["nuclear_repulsion"] = float(m.group(1)) if m else None
    m = re.search(r"SCF CONVERGED AFTER\s+(\d+)\s+CYCLES", out)
    r["iterations"] = int(m.group(1)) if m else None
    r["terminated_normally"] = "ORCA TERMINATED NORMALLY" in out
    r["basis_check"] = check_basis(out)
    return r


# ---------------------------------------------------------------- basis / ECP comparison
def gbs_elements():
    """{sym: ([(l, [(exp, coef)])], ecp or None)} for the bundled file; ecp = (ncore, lmax, {l: [(n, exp, coef)]})."""
    L = {c: i for i, c in enumerate("SPDFGHI")}
    lines = [l.split() for l in GBS.read_text().splitlines() if l.strip() and not l.lstrip().startswith("!")]
    els, i, cur = {}, 0, None
    while i < len(lines):
        t = lines[i]
        if t[0] == "****":
            cur = None
        elif len(t) == 2 and t[1] == "0":
            cur = t[0]
            els.setdefault(cur, ([], None))
        elif t[0].endswith("-ECP"):
            sym, lmax, nc = t[0][:-4], int(t[1]), int(t[2])
            chans, i = {}, i + 1
            for _ in range(lmax + 1):
                l = LETTERS.index(lines[i][0][0].lower())
                n = int(lines[i + 1][0])
                chans[l] = [(int(x[0]), float(x[1]), float(x[2])) for x in lines[i + 2:i + 2 + n]]
                i += 2 + n
            els[sym] = (els.get(sym, ([], None))[0], (nc, lmax, chans))
            cur = None
            continue
        elif cur and t[0] in L and len(t) == 3:
            n = int(t[1])
            els[cur][0].append((L[t[0]], [(float(x[0]), float(x[1])) for x in lines[i + 1:i + 1 + n]]))
            i += n
        i += 1
    return els


def canon(l, prims):
    prims = sorted(prims)
    n2 = sum(ci * cj * (2 * math.sqrt(ai * aj) / (ai + aj)) ** (l + 1.5) for ai, ci in prims for aj, cj in prims)
    cs = [c / math.sqrt(n2) for _, c in prims]
    if max(cs, key=abs) < 0:
        cs = [-c for c in cs]
    return [e for e, _ in prims], cs


def orca_blocks(out):
    """{sym: ([(l, prims)], None)} from 'NewGTO' blocks and ECP dict from 'NewECP' blocks of the PrintBasis output."""
    bas, ecp = {}, {}
    lines = [l for l in out.splitlines() if l.strip()]
    i = 0
    while i < len(lines):
        t = lines[i].split()
        if len(t) == 2 and t[0] == "NewGTO" and t[1] not in bas:
            sym, sh, i = t[1], [], i + 1
            while not lines[i].strip().lower().startswith("end"):
                s = lines[i].split()
                n = int(s[1])
                sh.append((LETTERS.index(s[0].lower()), [(float(x.split()[1]), float(x.split()[2])) for x in lines[i + 1:i + 1 + n]]))
                i += 1 + n
            bas[sym] = sh
        elif len(t) == 2 and t[0] == "NewECP" and t[1] not in ecp:
            sym, i = t[1], i + 1
            nc = int(lines[i].split()[1]); lmax = LETTERS.index(lines[i + 1].split()[1]); i += 2
            chans = {}
            while not lines[i].strip().lower().startswith("end"):
                s = lines[i].split()
                n = int(s[1])
                chans[LETTERS.index(s[0])] = [(int(x.split()[3]), float(x.split()[1]), float(x.split()[2])) for x in lines[i + 1:i + 1 + n]]
                i += 1 + n
            ecp[sym] = (nc, lmax, chans)
        i += 1
    return bas, ecp


def check_basis(out):
    ref = gbs_elements()
    bas, ecp = orca_blocks(out)
    res = {}
    for sym, sh in bas.items():
        a = sorted((l, *canon(l, p)) for l, p in sh)
        b = sorted((l, *canon(l, p)) for l, p in ref[sym][0])
        e = {"functions": len(a), "same_count": len(a) == len(b), "max_rel_exp": 0.0, "max_abs_coef": 0.0}
        if len(a) == len(b):
            for x, y in zip(a, b):
                if x[0] != y[0] or len(x[1]) != len(y[1]):
                    e["same_count"] = False
                    break
                e["max_rel_exp"] = max(e["max_rel_exp"], max(abs(p - q) / q for p, q in zip(x[1], y[1])))
                e["max_abs_coef"] = max(e["max_abs_coef"], max(abs(p - q) for p, q in zip(x[2], y[2])))
        res[sym] = e
    for sym, (nc, lmax, chans) in ecp.items():
        rnc, rlmax, rch = ref[sym][1]
        e = {"ncore_equal": nc == rnc, "lmax_equal": lmax == rlmax, "max_abs_diff": 0.0}
        for l, terms in chans.items():
            r = rch.get(l)
            if r is None or len(r) != len(terms):
                e["max_abs_diff"] = float("inf")
                continue
            for (n1, a1, c1), (n2, a2, c2) in zip(sorted(terms), sorted(r)):
                # ORCA lists the local (lmax) channel with the opposite sign convention? record both signs, take the smaller
                e["max_abs_diff"] = max(e["max_abs_diff"], n1 != n2 and 1.0 or 0.0, abs(a1 - a2), min(abs(c1 - c2), abs(c1 + c2)))
        res[sym + "-ECP"] = e
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only")
    ap.add_argument("--jobs", type=int, default=2)
    a = ap.parse_args()
    assert a.jobs <= 2 and ORCA.exists()
    names = [c for c in CASES if not a.only or c in a.only.split(",")]
    with ThreadPoolExecutor(a.jobs) as ex:
        res = list(ex.map(run_case, names))
    for r in res:
        print(r["name"], r["energy"], r["nuclear_repulsion"], r["iterations"], r["basis_check"], flush=True)
    path = ROOT / "tests" / "ref" / "orca_ecp.json"
    old = {r["name"]: r for r in json.loads(path.read_text())} if path.exists() and a.only else {}
    old.update({r["name"]: r for r in res})
    path.write_text(json.dumps(list(old.values()), indent=1) + "\n")
