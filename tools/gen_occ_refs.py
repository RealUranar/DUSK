"""Generate occ reference SCF energies for D:\\Claude_SCF regression tests.

occ is compiled into NoSpherA2; this script writes one TOML per case, runs
`NoSpherA2.exe -occ <toml>` in a scratch directory (build/refs/cases/<id>) and copies the
final energy, the energy components, the iteration count and the thresholds out of
occ's log. Nothing is typed in by hand.  Run:  python -I tools\\gen_occ_refs.py
Options: --only SUBSTR (run matching cases, results go to build/refs/only_<tag>.json),
         --tag TAG, --force (ignore cached case results), --basis-compare, --jobs N.

Facts about occ that shape this script (see tests/ref/README.md):
 * The TOML has no key for the SCF thresholds (fixed: |dE|/E_elec < 1e-6, max|FDS-SDF| < 1e-5)
   and none for conventional integrals: the default policy "auto" density-fits J (and K) with
   def2-universal-jkfit.  Exact-integral HF is only reachable through the MP2 code path of
   NoSpherA2, which forces ri_policy=none for its SCF reference.  We start such a run
   (method = "mp2", ccsd_backend = "none" makes the MP2 step fail right after the SCF) and kill the
   process once occ logged the end of the SCF, because NoSpherA2's error handler waits for a key.
"""
import argparse, json, math, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# ---------------------------------------------------------------- configuration
EXE = Path(r"C:\Users\Lukas\source\repos\NoSpherA2_TEST\build\release-windows\bin\NoSpherA2.exe")
OCC_REPO = Path(r"C:\Users\Lukas\source\repos\NoSpherA2_TEST\occ")
OCC_DATA = OCC_REPO / "share"
ROOT = Path(__file__).resolve().parent.parent
REF = ROOT / "tests" / "ref"
GEOM = REF / "geom"
SCRATCH = ROOT / "build" / "refs"
THREADS = 8
TIMEOUT_S = 600
SOSCF = False
INTEGRAL_PRECISION = 1e-14

# name -> (xyz file, charge, multiplicity)
MOLECULES = {
    "water": ("water.xyz", 0, 1),
    "ch3": ("ch3.xyz", 0, 2),
    "ch3f": ("ch3f.xyz", 0, 1),
    "ethane": ("ethane.xyz", 0, 1),
    "nh3_cation": ("nh3_cation.xyz", 1, 2),
    "alanine": ("alanine.xyz", 0, 1),
    "hi": ("hi.xyz", 0, 1),      # ECP cases (--ecp): iodine, silver and rubidium carry the def2 ECPs in def2-svp
    "agh": ("agh.xyz", 0, 1),
    "rbh": ("rbh.xyz", 0, 1),
    "auh": ("auh.xyz", 0, 1),     # ncore 60 (4f in the core)
    "i2": ("i2.xyz", 0, 1),       # two ECP centres
    "ch3i": ("ch3i.xyz", 0, 1),   # ECP centre next to ordinary atoms, off-axis
    "icl": ("icl.xyz", 0, 1),     # off-centre d functions of Cl next to the I ECP (and I d next to nothing)
    "rbcl": ("rbcl.xyz", 0, 1),
    "i_atom": ("i_atom.xyz", 0, 2),   # narrowing cases of the I2 disagreement (--ecp-narrow)
    "hi_hi": ("hi_hi.xyz", 0, 1),
    "agi": ("agi.xyz", 0, 1),
    "hi_h2": ("hi_h2.xyz", 0, 1),
    "i2_2.3": ("i2_2.3.xyz", 0, 1),
    "i2_2.9": ("i2_2.9.xyz", 0, 1),
    "i2_3.2": ("i2_3.2.xyz", 0, 1),
    "i2_3.6": ("i2_3.6.xyz", 0, 1),
    "i2_4.5": ("i2_4.5.xyz", 0, 1),
}
ECP_HF = ["hi", "agh", "rbh", "auh", "i2", "ch3i", "icl", "rbcl"]      # RHF def2-svp: DF with def2-universal-jkfit and exact (MP2-path trick)
ECP_DFT = [("hi", f) for f in ("pbe", "b3lyp")]
HF_BASES = ["sto-3g", "def2-svp", "def2-tzvp", "cc-pvtz"]
HF_DF = [("water", "def2-svp"), ("ethane", "def2-svp"), ("alanine", "def2-svp")]
DF_BASIS = "def2-universal-jkfit"
FUNCTIONALS = ["lda", "pbe", "blyp", "b3lyp", "pbe0", "tpss", "r2scan", "wb97x"]
DFT_CASES = [("water", "def2-svp"), ("ch3", "def2-svp"), ("ch3f", "def2-svp"),
             ("ethane", "def2-svp"), ("water", "def2-tzvp")]
GRIDS = {  # TOML keys of occ; pruning (NWChem), partitioning (Becke) and radial scheme (LMG) are not settable
    "default": {},  # occ defaults: angular 110..302, radial precision 1e-12, reduced H/He grid
    "fine": {"dft_grid_min_angular": 590, "dft_grid_max_angular": 974,
             "dft_grid_radial_precision": 1e-14, "dft_grid_reduce_light_elements": False},
}
GRID_DEFAULTS = {"dft_grid_min_angular": 110, "dft_grid_max_angular": 302,
                 "dft_grid_radial_precision": 1e-12, "dft_grid_reduce_light_elements": True}
GRID_FIXED = {"radial_scheme": "LMG (Lindh-Malmqvist-Gagliardi, exponent based; point count not printed)",
              "pruning": "NWChem", "partitioning": "Becke (Treutler-Alrichs radii adjustment)"}
SCF_THRESHOLDS = {"energy_rel_dE_over_E_elec": 1e-6, "max_commutator_FDS_SDF": 1e-5, "max_iterations": 100,
                  "settable_from_toml": False, "diis": "ADIIS->CDIIS, soscf off"}


def cases():
    """Ordered (cheap first) list of case dicts."""
    out = []
    for mol, (xyz, q, m) in MOLECULES.items():
        for b in HF_BASES:
            out.append(dict(file="hf", name=mol, xyz=xyz, basis=b, method="hf", charge=q, mult=m,
                            reference="uhf" if m > 1 else "rhf", df=None, grid=None))
    for mol, b in HF_DF:
        xyz, q, m = MOLECULES[mol]
        out.append(dict(file="hf", name=mol, xyz=xyz, basis=b, method="hf", charge=q, mult=m,
                        reference="rhf", df=DF_BASIS, grid=None))
    for f in FUNCTIONALS:
        for mol, b in DFT_CASES:
            xyz, q, m = MOLECULES[mol]
            for g in GRIDS:
                out.append(dict(file="dft", name=mol, xyz=xyz, basis=b, method=f, charge=q, mult=m,
                                reference="uks" if m > 1 else "rks", df=None, grid=g))
    for c in out:
        c["id"] = "_".join(x for x in [c["file"], c["name"], c["basis"], c["method"],
                                        "df" if c["df"] else "", c["grid"] or ""] if x).replace("(", "").replace(")", "")
    out.sort(key=lambda c: (c["name"] == "alanine", c["basis"] in ("cc-pvtz", "def2-tzvp") and c["name"] in ("ethane", "alanine")))
    return out


def ecp_cases():
    """The ECP cases (python -I tools\\gen_occ_refs.py --ecp -> tests/ref/occ_ecp.json); not part of cases()."""
    out = []
    for mol in ECP_HF:
        xyz, q, m = MOLECULES[mol]
        for df in (DF_BASIS, None):
            out.append(dict(file="hf", name=mol, xyz=xyz, basis="def2-svp", method="hf", charge=q, mult=m,
                            reference="rhf", df=df, grid=None))
    for mol, f in ECP_DFT:
        xyz, q, m = MOLECULES[mol]
        out.append(dict(file="dft", name=mol, xyz=xyz, basis="def2-svp", method=f, charge=q, mult=m,
                        reference="rks", df=None, grid="fine"))
    for c in out:
        c["id"] = "ecp_" + "_".join(x for x in [c["name"], c["basis"], c["method"], "df" if c["df"] else "",
                                                 c["grid"] or ""] if x)
    return out


def ecp_narrow_cases():
    """Diagnostics for a disagreement found with ecp_cases(): density-fitted RHF/UHF def2-svp (python -I tools\\gen_occ_refs.py
    --ecp-narrow -> tests/ref/occ_ecp_narrow.json)."""
    out = []
    for mol in ("i_atom", "hi_hi", "agi", "hi_h2", "i2_2.3", "i2_2.9", "i2_3.2", "i2_3.6", "i2_4.5"):
        xyz, q, m = MOLECULES[mol]
        out.append(dict(file="hf", name=mol, xyz=xyz, basis="def2-svp", method="hf", charge=q, mult=m,
                        reference="uhf" if m > 1 else "rhf", df=DF_BASIS, grid=None))
    for c in out:
        c["id"] = "ecpn_" + "_".join(x for x in [c["name"], c["basis"], c["method"], "df"] if x)
    # a functional on the same molecule: is the I2 difference specific to the HF solution found (excited RHF state) or not
    xyz, q, m = MOLECULES["i2"]
    out.append(dict(file="dft", name="i2", xyz=xyz, basis="def2-svp", method="pbe", charge=q, mult=m, reference="rks",
                    df=None, grid="fine", id="ecpn_i2_def2-svp_pbe_fine"))
    return out


# ---------------------------------------------------------------- running
def toml_for(c):
    exact_hf = c["file"] == "hf" and not c["df"]
    L = [f"threads = {THREADS}", "[scf]", f'input = "{c["xyz"]}"',
         # exact HF: the MP2 path (see module docstring); its SCF step is rhf/uhf with exact integrals
         f'method = "{"mp2" if exact_hf else ("rhf" if c["file"] == "hf" else c["method"])}"',
         f'basis = "{c["basis"]}"', "spherical = true", f"charge = {c['charge']}",
         f"multiplicity = {c['mult']}", f"unrestricted = {'true' if c['mult'] > 1 else 'false'}",
         f"integral_precision = {INTEGRAL_PRECISION:g}"]
    if exact_hf:
        L.append('ccsd_backend = "none"')
    if SOSCF:  # cross-check only (--soscf): a different SCF path to the same minimum
        L.append("soscf = true")
    if c["df"]:
        L.append(f'df-basis = "{c["df"]}"')
    for k, v in GRIDS.get(c["grid"] or "", {}).items():
        L.append(f"{k} = {str(v).lower() if isinstance(v, bool) else v:}")
    return "\n".join(L) + "\n"


def kill_tree(p):
    subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True)


def run_case(c, tag, force):
    d = SCRATCH / "cases" / (c["id"] + tag)
    res = d / "result.json"
    if res.exists() and not force:
        return json.loads(res.read_text())
    if d.exists():
        shutil.rmtree(d, ignore_errors=True)
    d.mkdir(parents=True, exist_ok=True)
    shutil.copy(GEOM / c["xyz"], d / c["xyz"])
    (d / "case.toml").write_text(toml_for(c))
    env = dict(os.environ, OCC_DATA_PATH=str(OCC_DATA))
    log = d / "NoSpherA2_OCC.log"
    t0 = time.time()
    with open(d / "stdout.txt", "w") as so:
        p = subprocess.Popen([str(EXE), "-occ", "case.toml"], cwd=d, env=env, stdin=subprocess.DEVNULL,
                             stdout=so, stderr=subprocess.STDOUT)
        err = None
        while p.poll() is None:
            time.sleep(0.5)
            txt = log.read_text(errors="replace") if log.exists() else ""
            if "Driver: energy" in txt:  # occ finished its SCF; only NoSpherA2's error wait is left
                time.sleep(1.0)
                kill_tree(p)
                break
            if time.time() - t0 > TIMEOUT_S:
                kill_tree(p)
                err = f"timeout after {TIMEOUT_S} s"
                break
        for _ in range(10):  # NoSpherA2 can hang inside exit() (TBB) and refuse to die; do not wait for it
            if p.poll() is not None:
                break
            time.sleep(0.5)
    r = parse_log(log, c)
    if err:
        r["error"], r["energy"] = err, None
    r["wall_s_not_a_result"] = round(time.time() - t0, 1)
    res.write_text(json.dumps(r, indent=1))
    return r


RE_ITER = re.compile(r"^\s*(\d+)\s+(-?\d+\.\d+)\s+(\S+)\s+(\S+)\s+\S+\s*$")
RE_COMP = re.compile(r"^([A-Za-z0-9_.]+)\s+(-?\d+\.\d+)\s*$")


def parse_log(log, c):
    r = {"energy": None, "components": {}, "iterations": None, "settings": {}, "error": None}
    if not log.exists():
        r["error"] = "no occ log written"
        return r
    lines = log.read_text(errors="replace").splitlines()
    conv = [i for i, l in enumerate(lines) if "SCF energy converged" in l]
    its = [(i, RE_ITER.match(l)) for i, l in enumerate(lines)]
    its = [(i, m) for i, m in its if m]
    st = r["settings"]
    for l in lines:
        if l.startswith("Coulomb  (J):") or l.startswith("Exchange (K):") or l.startswith("Two-electron integrals"):
            st.setdefault("two_electron", []).append(l.strip())
        elif l.startswith("Loaded basis set:"):
            st["basis_shell_kind"] = l.split(":", 1)[1].strip()
        elif l.startswith("Number of  basis functions:"):
            st["nbf"] = int(l.split(":")[1])
        elif "atom grids (" in l:
            st["grid_points_total"] = int(re.search(r"\((\d+) points", l).group(1))
        elif l.startswith("Spinorbital kind:"):
            st["spinorbital_kind"] = l.split(":")[1].strip()
        elif "Initial guess:" in l:
            st["guess"] = l.split(":")[1].strip()
        elif re.match(r"^\s+(hyb_|gga_|lda_|mgga_)\w+\s*$", l):
            st.setdefault("libxc_components", []).append(l.strip())
    if not conv:
        r["error"] = "SCF did not report convergence"
        r["log_tail"] = lines[-15:]
        return r
    k = conv[-1]
    last = [m for i, m in its if i < k][-1]
    r["iterations"] = int(last.group(1))
    st["last_iteration"] = {"rel_dE_over_E_elec": float(last.group(3)), "max_commutator": float(last.group(4))}
    # components table follows the convergence line; 'total' ends it
    j = next((i for i in range(k, len(lines)) if lines[i].startswith("Component")), None)
    if j is None:
        r["error"] = "no component table"
        return r
    for l in lines[j + 1:]:
        m = RE_COMP.match(l)
        if m:
            if m.group(1) == "total":
                r["energy"] = float(m.group(2))
                break
            r["components"][m.group(1)] = float(m.group(2))
    if r["energy"] is None:
        r["error"] = "no total energy in log"
    exact = "Two-electron integrals: exact (4-center)" in lines
    # DF basis occ actually used (explicit or chosen by its default policy)
    m = next((re.search(r"\[(.+)\]", l) for l in lines if l.startswith("Coulomb  (J): density fitting")), None)
    r["df_basis_used"] = None if exact or not m else m.group(1)
    return r


# ---------------------------------------------------------------- output
def occ_version():
    try:
        return subprocess.run(["git", "-C", str(OCC_REPO), "describe", "--tags", "--always"],
                              capture_output=True, text=True, timeout=30).stdout.strip() or None
    except Exception:
        return None


def entry(c, r, ver):
    s = dict(r["settings"])
    s.update(scf_thresholds=SCF_THRESHOLDS, integral_precision=INTEGRAL_PRECISION, spherical=True,
             threads=THREADS, exact_hf_via_mp2_path=(c["file"] == "hf" and not c["df"]))
    if c["grid"]:
        g = dict(GRID_DEFAULTS)
        g.update(GRIDS[c["grid"]])
        s["grid_settings"] = dict(g, **GRID_FIXED)
    e = dict(name=c["name"], xyz=c["xyz"], basis=c["basis"], method=c["method"], reference=c["reference"],
             charge=c["charge"], multiplicity=c["mult"],
             df_basis=r.get("df_basis_used") if c["file"] == "dft" else c["df"],
             energy=r["energy"], components=r["components"], iterations=r["iterations"],
             occ_version=ver, settings=s)
    if c["grid"]:
        e["grid"] = c["grid"]
    if r.get("error"):
        e["error"] = r["error"]
    return e


# ---------------------------------------------------------------- basis comparison
def parse_g94(path, zs):
    """{Z: [(l, [(exp, coef)...])...]} one entry per contracted function, SP split."""
    L = {"S": 0, "P": 1, "D": 2, "F": 3, "G": 4, "H": 5, "I": 6}
    sym = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9}
    out, cur = {}, None
    lines = [l.strip() for l in open(path) if l.strip() and not l.strip().startswith("!")]
    i = 0
    while i < len(lines):
        t = lines[i].split()
        if t[0] == "****":
            cur = None
        elif len(t) == 2 and t[1] == "0" and t[0] in sym:
            cur = sym[t[0]] if sym[t[0]] in zs else None
            if cur:
                out[cur] = []
        elif cur and t[0].upper() in ("S", "P", "D", "F", "G", "H", "I", "SP") and len(t) == 3:
            n = int(t[1])
            rows = [[float(x.replace("D", "E").replace("d", "e")) for x in lines[i + 1 + k].split()] for k in range(n)]
            if t[0].upper() == "SP":
                out[cur].append((0, [(r[0], r[1]) for r in rows]))
                out[cur].append((1, [(r[0], r[2]) for r in rows]))
            else:
                out[cur].append((L[t[0].upper()], [(r[0], r[1]) for r in rows]))
            i += n
        i += 1
    return out


def parse_occ_json(path, zs):
    d = json.load(open(path))["elements"]
    out = {}
    for z in zs:
        if str(z) not in d:
            continue
        out[z] = []
        for sh in d[str(z)]["electron_shells"]:
            ex = [float(x) for x in sh["exponents"]]
            am = sh["angular_momentum"]
            for k, co in enumerate(sh["coefficients"]):
                l = am[k] if len(am) > 1 else am[0]
                out[z].append((l, [(e, float(c)) for e, c in zip(ex, co)]))
    return out


def canon(l, prims):
    prims = sorted((e, c) for e, c in prims if c != 0.0)
    n2 = sum(ci * cj * (2 * math.sqrt(ai * aj) / (ai + aj)) ** (l + 1.5)
             for ai, ci in prims for aj, cj in prims)
    nrm = math.sqrt(n2)
    cs = [c / nrm for _, c in prims]
    if max(cs, key=abs) < 0:
        cs = [-c for c in cs]
    return l, [e for e, _ in prims], cs


def compare_bases(g94, occ):
    """Per basis: largest relative differences of exponents and of unit-norm coefficients."""
    res = {"max_rel_exp": 0.0, "max_rel_coef": 0.0, "max_abs_coef": 0.0, "functions": 0, "problems": []}
    for z in sorted(set(g94) | set(occ)):
        if z not in g94 or z not in occ:
            res["problems"].append(f"Z={z} missing in {'g94' if z not in g94 else 'occ'}")
            continue
        A = [canon(*f) for f in g94[z]]
        B = [canon(*f) for f in occ[z]]
        for l in sorted({f[0] for f in A} | {f[0] for f in B}):
            a = [f for f in A if f[0] == l]
            b = [f for f in B if f[0] == l]
            if len(a) != len(b):
                res["problems"].append(f"Z={z} l={l}: {len(a)} functions in g94, {len(b)} in occ")
                continue
            used = set()
            for fa in a:
                best = None
                for j, fb in enumerate(b):
                    if j in used or len(fb[1]) != len(fa[1]):
                        continue
                    de = max(abs(x - y) / abs(y) for x, y in zip(fa[1], fb[1]))
                    dc = max(abs(x - y) for x, y in zip(fa[2], fb[2]))
                    if best is None or de + dc < best[0]:
                        best = (de + dc, j, fb)
                if best is None:
                    res["problems"].append(f"Z={z} l={l}: no occ function with {len(fa[1])} primitives")
                    continue
                used.add(best[1])
                fb = best[2]
                res["functions"] += 1
                res["max_rel_exp"] = max(res["max_rel_exp"], max(abs(x - y) / abs(y) for x, y in zip(fa[1], fb[1])))
                res["max_abs_coef"] = max(res["max_abs_coef"], max(abs(x - y) for x, y in zip(fa[2], fb[2])))
                res["max_rel_coef"] = max(res["max_rel_coef"], max(abs(x - y) / abs(y) for x, y in zip(fa[2], fb[2]) if y))
    return res


def basis_compare():
    zs = (1, 6, 7, 8, 9)
    for b in ["sto-3g", "def2-svp", "def2-tzvp", "cc-pvtz", "def2-universal-jkfit"]:
        r = compare_bases(parse_g94(ROOT / "data" / "basis" / f"{b}.gbs", zs),
                          parse_occ_json(OCC_DATA / "basis" / f"{b}.json", zs))
        print(f"{b:22s} functions {r['functions']:3d}  max rel exp {r['max_rel_exp']:.2e}  "
              f"max rel coef {r['max_rel_coef']:.2e}  max abs coef {r['max_abs_coef']:.2e}  problems {r['problems']}")


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only")
    ap.add_argument("--tag", default="")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--soscf", action="store_true", help="cross-check with second-order SCF (use with --only)")
    ap.add_argument("--basis-compare", action="store_true")
    ap.add_argument("--ecp-narrow", action="store_true", help="diagnostic ECP cases, write tests/ref/occ_ecp_narrow.json")
    ap.add_argument("--ecp", action="store_true", help="run only the ECP cases, write tests/ref/occ_ecp.json")
    a = ap.parse_args()
    global SOSCF
    SOSCF = a.soscf
    assert not (SOSCF and not a.only), "--soscf needs --only (never for the reference files)"
    if a.basis_compare:
        return basis_compare()
    assert a.jobs <= 2, "at most 2 cases at once"
    for p in (EXE, OCC_DATA, GEOM):
        assert p.exists(), f"missing {p}"
    SCRATCH.mkdir(parents=True, exist_ok=True)
    cl = [c for c in (ecp_narrow_cases() if a.ecp_narrow else ecp_cases() if a.ecp else cases()) if not a.only or any(s in c["id"] for s in a.only.split(","))]
    ver = occ_version()
    tag = ("_" + a.tag) if a.tag else ""
    results = {}

    def one(c):
        r = run_case(c, tag, a.force)
        e = r["energy"]
        print(f"{c['id']:55s} {'FAILED: ' + str(r['error']) if e is None else format(e, '.12f')}"
              f"  it={r['iterations']}", flush=True)
        if e is None and r.get("log_tail"):
            print("\n".join("    " + l for l in r["log_tail"][-15:]), flush=True)
        return c, r

    with ThreadPoolExecutor(a.jobs) as ex:
        for c, r in ex.map(one, cl):
            results[c["id"]] = entry(c, r, ver)
    if a.only:
        (SCRATCH / f"only{tag}.json").write_text(json.dumps(results, indent=1))
        return
    if a.ecp or a.ecp_narrow:
        rows = [results[c["id"]] for c in cl]
        (REF / ("occ_ecp_narrow.json" if a.ecp_narrow else "occ_ecp.json")).write_text(json.dumps(rows, indent=1) + "\n")
        print(f"{len(rows)} ECP cases, {sum(r['energy'] is None for r in rows)} without energy")
        return
    for f in ("hf", "dft"):
        rows = [results[c["id"]] for c in cl if c["file"] == f]
        (REF / f"occ_{f}.json").write_text(json.dumps(rows, indent=1) + "\n")
    bad = [k for k, v in results.items() if v["energy"] is None]
    print(f"{len(results)} cases, {len(bad)} without energy: {bad}")


if __name__ == "__main__":
    main()
