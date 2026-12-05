"""Correctness sweep of the command-line driver dusk_cli against the reference numbers of tests/ref and against
finite differences of its own energies. Every tolerance below was fixed before the comparison (most are the test
suite's own). Usage:  python -I tools/check_dusk_cli.py <dusk_cli.exe> <scratch dir> [parallel runs] [threads per run]
[sections, e.g. M or A,E: only those]. Prints the failures and a count; the full table goes to
<scratch dir>/check_dusk_cli.txt."""
import json
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REF = os.path.join(ROOT, "tests", "ref")
EXE, WORK = sys.argv[1], sys.argv[2]
NPAR = int(sys.argv[3]) if len(sys.argv) > 3 else 6
NTHR = int(sys.argv[4]) if len(sys.argv) > 4 else 4
ONLY = sys.argv[5].split(",") if len(sys.argv) > 5 else None
os.makedirs(WORK, exist_ok=True)
B2A = 1.8897261246257702  # bohr per angstrom (bite)
SYM = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
       "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe").split()
TIGHT = ["convergence=tight", "integral_threshold=1e-14"]
VTIGHT = TIGHT + ["conv_energy=1e-13", "conv_commutator=1e-10", "conv_gradient=1e-10", "conv_density_rms=1e-11",
                  "conv_density_max=1e-10"]  # tests/test_cc.cpp, test_mp2.cpp conv()


def geom(name):
    return os.path.join(REF, "geom", name + ".xyz")


def write_xyz(name, atoms, unit_note="angstrom"):
    p = os.path.join(WORK, name + ".xyz")
    with open(p, "w") as f:
        f.write(f"{len(atoms)}\n{name} ({unit_note})\n")
        for z, (x, y, w) in atoms:
            f.write(f"{SYM[z]} {x:.12f} {y:.12f} {w:.12f}\n")
    return p


OH = write_xyz("oh", [(8, (0, 0, 0)), (1, (0, 0, 0.9697))])
O2 = write_xyz("o2", [(8, (0, 0, 0)), (8, (0, 0, 1.208))])

jobs = {}  # key -> argument list


def job(key, args):
    if ONLY is None or key.split(":")[0] in ONLY:
        jobs[key] = args + [f"threads={NTHR}"]
    return key


rows = []  # (check, value, reference, tolerance)


def check(name, value, ref, tol):
    rows.append((name, value, ref, tol))


# ---- A. tests/ref/pyscf_orca.json: SCF energies, components, dipoles (test_reference.cpp settings) ----
ref = json.load(open(os.path.join(REF, "pyscf_orca.json")))
cases = ref["cases"]
for c in cases:
    xyz = O2 if c["xyz"] == "o2" else geom(c["xyz"])
    a = [f"xyz={xyz}", f"basis={c['basis']}", f"charge={c['charge']}", f"multiplicity={c['multiplicity']}",
         f"reference={c['reference']}", f"method={c['method']}", "grid=5"] + TIGHT
    if c["jk"] == "ri":
        a += ["jk=ri", "aux_basis=def2-universal-jkfit"]
    a.append("ecp=def2-svp" if str(c["ecp"]).lower().startswith("true") else "ecp=none")
    f = [c["field_x"], c["field_y"], c["field_z"]]
    if any(f):
        a.append("field=" + ",".join(repr(x) for x in f))
    n = int(c["n_charges"])
    if n:
        a.append("point_charges=" + ";".join(
            f"{c[f'q{k}']},{c[f'qx{k}'] / B2A!r},{c[f'qy{k}'] / B2A!r},{c[f'qz{k}'] / B2A!r}" for k in range(n)))
    job("A:" + c["id"], a)

# ---- B. MP2 total energies against pyscf (test_mp2.cpp), tolerance 1e-8 ----
mp2_ref = {"water": (geom("water"), 1, "rhf", (-76.1646134815, -76.1621537164)),
           "ch3": (geom("ch3"), 2, "uhf", (-39.6623023745, -39.6593031437)),
           "oh": (OH, 2, "uhf", (-75.4757137461, -75.4736144598))}
for k, (x, m, r, _) in mp2_ref.items():
    for nfc in (0, 1):
        job(f"B:{k}:{nfc}", [f"xyz={x}", "basis=def2-svp", f"multiplicity={m}", f"reference={r}", "post=mp2",
                             f"frozen_core={nfc}"] + VTIGHT)

# ---- C. CCSD, (T) and the CCSD density dipole against pyscf (test_cc.cpp): 1e-7 Eh, 1e-5 au ----
cc_ref = {("water", 0): (geom("water"), 1, "rhf", -75.9609698336, -0.2129908408, -0.0030095207, -0.79951681),
          ("oh", 0): (OH, 2, "uhf", -75.3251084180, -0.1651718224, -0.0017769626, 0.68818437),
          ("water", 1): (geom("water"), 1, "rhf", -75.9609698336, -0.2107869100, -0.0029858588, -0.79917229),
          ("oh", 1): (OH, 2, "uhf", -75.3251084180, -0.1632829863, -0.0017542154, 0.68792906)}
for (k, nfc), (x, m, r, *_r) in cc_ref.items():
    job(f"C:{k}:{nfc}", [f"xyz={x}", "basis=def2-svp", f"multiplicity={m}", f"reference={r}", "post=ccsd(t),ccsd",
                         "density=unrelaxed", f"frozen_core={nfc}"] + VTIGHT)

# ---- D. MP3, MP4(SDQ), MP4 and their unrelaxed density dipoles against ORCA AUTOCI (tests/ref/orca_mpn.json) ----
mpn_ref = json.load(open(os.path.join(REF, "orca_mpn.json")))
for c in mpn_ref:
    x, m = (geom("water"), 1) if c["molecule"] == "water" else (OH, 2)
    meth = c["method"].split("-")[1].lower().replace("(", "").replace(")", "")
    job("D:" + c["id"], [f"xyz={x}", "basis=def2-svp", f"multiplicity={m}", f"reference={c['reference']}",
                         f"post={meth}", "density=unrelaxed", f"frozen_core={int(c['frozen_core'])}"] + VTIGHT)

# ---- E. density-fitted MP2/CCSD/(T) and exact MP2/CCSD(T) against pyscf (df_corr_pyscf.txt, df_uhf_pyscf.txt) ----
df_cases = []
for fn, mult, r in (("df_corr_pyscf.txt", 1, "rhf"), ("df_uhf_pyscf.txt", 2, "uhf")):
    for line in open(os.path.join(REF, fn)):
        if line.startswith("#") or not line.strip():
            continue
        v = line.strip().split("|")
        x = {"water": geom("water"), "water dimer": geom("water_dimer"), "OH": OH, "CH3": geom("ch3")}[v[0]]
        df_cases.append((v, r))
        job(f"E:{v[0]}", [f"xyz={x}", "basis=def2-svp", f"multiplicity={mult}", f"reference={r}",
                          "post=df-ccsd(t),mp2,ccsd(t)" if r == "uhf" else "post=df-ccsd(t),mp2,ccsd",
                          "corr_aux=def2-svp-rifit", f"frozen_core={v[1]}"] + VTIGHT)

# ---- N. MP2 and DF-MP2 on an ROHF reference against pyscf and ORCA (rohf_mp2.txt, test_mp2.cpp): 1e-9 Eh ----
NH2 = write_xyz("nh2", [(7, (0, 0, 0)), (1, (0, 0.803615, 0.634655)), (1, (0, -0.803615, 0.634655))])
rohf_cases = []
for line in open(os.path.join(REF, "rohf_mp2.txt")):
    if line.startswith("#") or not line.strip():
        continue
    v = line.strip().split("|")
    x, m = {"CH3": (geom("ch3"), 2), "NH2": (NH2, 2), "OH": (OH, 2), "O2": (O2, 3)}[v[0]]
    rohf_cases.append(v)
    job(f"N:{v[0]}:{v[1]}", [f"xyz={x}", "basis=def2-svp", f"multiplicity={m}", "reference=rohf", "post=mp2,df-mp2",
                             "corr_aux=def2-svp-rifit", f"frozen_core={v[1]}"] + VTIGHT)

# ---- F. relaxed densities and the SCF dipole against finite differences of the driver's own E(F) along z ----
# mu = -dE/dF; central differences at h and h/2, Richardson; tolerances of test_mp2 (5e-6) and test_cc_relaxed (1e-5)
H = 1e-3
ff = {"hf_water": ([f"xyz={geom('water')}", "basis=def2-svp"], None, "scf", 1e-6),
      "pbe_water": ([f"xyz={geom('water')}", "basis=def2-svp", "method=pbe", "grid=4"], None, "scf", 1e-5),
      "mp2_water_fc": ([f"xyz={geom('water')}", "basis=def2-svp", "frozen_core=1"], "mp2", "relaxed", 5e-6),
      "mp2_oh": ([f"xyz={OH}", "basis=def2-svp", "multiplicity=2", "reference=uhf"], "mp2", "relaxed", 5e-6),
      "ccsd_water": ([f"xyz={geom('water')}", "basis=def2-svp"], "ccsd", "relaxed", 1e-5),
      "ccsd(t)_water_fc": ([f"xyz={geom('water')}", "basis=def2-svp", "frozen_core=1"], "ccsd(t)", "relaxed", 1e-5),
      "ccsd(t)_oh": ([f"xyz={OH}", "basis=def2-svp", "multiplicity=2", "reference=uhf"], "ccsd(t)", "relaxed", 1e-5)}
for k, (a, post, kind, _) in ff.items():
    p = [f"post={post}"] if post else []
    job(f"F:{k}:0", a + p + VTIGHT + (["density=relaxed"] if post else []))
    for s in (H, -H, H / 2, -H / 2):
        job(f"F:{k}:{s!r}", a + p + VTIGHT + [f"field=0,0,{s!r}"])

# ---- G. analytic nuclear gradients against central finite differences of the driver's energies (bohr input) ----
GH = 1e-3  # bohr; Richardson with GH/2
grad_mols = {
    "water_hf": ([(8, (0.1, -0.05, 0.2226)), (1, (0.02, 1.4276, -0.8904)), (1, (-0.03, -1.40, -0.95))],
                 ["basis=def2-svp"], 2e-6),
    "water_pbe": ([(8, (0.1, -0.05, 0.2226)), (1, (0.02, 1.4276, -0.8904)), (1, (-0.03, -1.40, -0.95))],
                  ["basis=def2-svp", "method=pbe", "grid=3"], 2e-6),
    "water_b3lyp_ri": ([(8, (0.1, -0.05, 0.2226)), (1, (0.02, 1.4276, -0.8904)), (1, (-0.03, -1.40, -0.95))],
                       ["basis=def2-svp", "method=b3lyp", "jk=ri", "aux_basis=def2-universal-jkfit"], 2e-6),
    "ch3_uhf": ([(6, (0.0, 0.0, 0.05)), (1, (2.04, 0.0, 0.0)), (1, (-1.02, 1.77, 0.1)), (1, (-1.0, -1.8, -0.1))],
                ["basis=def2-svp", "reference=uhf", "multiplicity=2"], 2e-6),
    "hi_hf_ecp": ([(53, (0.0, 0.0, 0.0)), (1, (0.1, 0.0, 3.1))], ["basis=def2-svp"], 2e-6)}
for k, (atoms, a, _) in grad_mols.items():
    base = [f"basis_dir={os.path.join(ROOT, 'data', 'basis')}", "units=bohr"] + a + VTIGHT
    job(f"G:{k}:0", [f"xyz={write_xyz('g_' + k, atoms, 'bohr')}", "gradient=true"] + base)
    for i in range(len(atoms)):
        for c in range(3):
            for s in (GH, -GH, GH / 2, -GH / 2):
                at = [(z, tuple(p[d] + (s if (j, d) == (i, c) else 0) for d in range(3))) for j, (z, p) in enumerate(atoms)]
                job(f"G:{k}:{i}:{c}:{s!r}", [f"xyz={write_xyz(f'g_{k}_{i}_{c}_{s!r}', at, 'bohr')}"] + base)

# ---- H. D4 energies and EEQ charges against dftd4-python (d4_ref.json), bohr input ----
d4 = json.load(open(os.path.join(REF, "d4_ref.json")))
for c in d4["cases"]:
    p = write_xyz("d4_" + c["name"], list(zip(c["Z"], c["xyz_bohr"])), "bohr")
    for r in c["runs"]:
        if r["two_body_only"]:
            continue
        mult = 1 + (sum(c["Z"]) - c["charge"]) % 2
        job(f"H:{c['name']}:{r['functional']}", [f"xyz={p}", "units=bohr", "basis=def2-svp",
                                                f"charge={c['charge']}", f"multiplicity={mult}",
                                                "reference=" + ("uhf" if mult == 2 else "rhf"), "convergence=sloppy",
                                                "dispersion=d4", f"d4_functional={r['functional']}", "eeq=true",
                                                "max_iterations=300"])

# ---- I. local correlation with every LNO kept equals the canonical result (local.hpp) ----
job("I:water", [f"xyz={geom('water')}", "basis=def2-svp", "post=lccsd(t),ccsd(t)", "lno_threshold=0",
                "frozen_core=1"] + VTIGHT)
job("I:water_dimer_df", [f"xyz={geom('water_dimer')}", "basis=def2-svp", "post=lmp2,df-mp2", "lno_threshold=0",
                         "frozen_core=2", "corr_aux=def2-svp-rifit"] + VTIGHT)
# J/K methods agree: direct and stored against the reference energy (A)
job("J:direct", [f"xyz={geom('water')}", "basis=def2-svp", "jk=direct"] + TIGHT)
job("J:stored", [f"xyz={geom('water')}", "basis=def2-svp", "jk=stored"] + TIGHT)

# ---- K. excited states against pyscf (tests/ref/tddft_pyscf.json; test_tddft.cpp: 1e-7 Eh, oscillator strengths 1e-6
# summed over degenerate roots) and the relaxed difference dipole against -dw/dF of the driver's own excitation
# energies (Richardson as in F; 1e-5 au) ----
td_ref = json.load(open(os.path.join(REF, "tddft_pyscf.json")))
WATER_TD = write_xyz("water_td", [(8, (0, 0, 0.117790)), (1, (0, 0.755453, -0.471161)), (1, (0, -0.755453, -0.471161))])
METHYL = write_xyz("methyl", [(6, (0, 0, 0)), (1, (1.079, 0, 0)), (1, (-0.5395, 0.934441, 0)), (1, (-0.5395, -0.934441, 0))])
TD_MOL = {"water": [f"xyz={WATER_TD}"], "methyl": [f"xyz={METHYL}", "multiplicity=2", "reference=uhf"]}
for c in td_ref["cases"]:
    for kind in ("tda", "rpa"):
        for spin in (("singlet",) if c["uks"] else ("singlet", "triplet")):
            n = len(c[f"{kind}_unrestricted" if c["uks"] else f"{kind}_singlet"])
            job(f"K:{c['id']}:{kind}:{spin}", TD_MOL[c["molecule"]] + ["basis=def2-svp", f"method={c['method']}", "grid=5",
                f"td={kind}", f"td_roots={n}", f"td_spin={spin}", "td_residual=1e-7"] + TIGHT)
td_ff = {"hf_rpa_singlet": ["method=hf", "td=rpa"], "pbe_tda_triplet": ["method=pbe", "grid=3", "td=tda", "td_spin=triplet"]}
for k, a in td_ff.items():
    a = TD_MOL["water"] + ["basis=def2-svp", "td_roots=1", "td_residual=1e-8"] + a + VTIGHT
    job(f"K:ff:{k}:0", a + ["td_density=both"])
    for s in (H, -H, H / 2, -H / 2):
        job(f"K:ff:{k}:{s!r}", a + [f"field=0,0,{s!r}"])
# ---- L. D3 energy and gradient against simple-dftd3 (tests/ref/d3_ref.inc, water in bohr) ----
d3inc = open(os.path.join(REF, "d3_ref.inc")).read().split('    {"water", ', 1)[1].split("\n    {", 1)[0]
d3runs = [(f, z == "true", a == "true", float(e), [float(x) for x in g.split(", ")]) for f, z, a, e, g in
          re.findall(r'\{"(\w+)", (true|false), (true|false), ([-0-9.e]+), \{([^}]*)\}\}', d3inc)]
W = write_xyz("d3_water", list(zip(d4["cases"][0]["Z"], d4["cases"][0]["xyz_bohr"])), "bohr")
assert d4["cases"][0]["name"] == "water" and len(d3runs) == 4
for f, zero, atm, _, _ in d3runs:
    job(f"L:{f}:{'d3zero' if zero else 'd3bj'}:{'atm' if atm else '2b'}",
        [f"xyz={W}", "units=bohr", f"method={f}", "basis=def2-svp", "convergence=sloppy", "gradient=true",
         "dispersion=" + ("d3zero" if zero else "d3bj"), f"d3_atm={str(atm).lower()}"])
job("L:unknown", [f"xyz={W}", "units=bohr", "method=b3lyp", "basis=def2-svp", "dispersion=d3bj",
                  "d3_functional=nosuch", "verbosity=1"])  # must fail before the SCF prints its first iteration
# ---- M. double hybrids against pyscf on matched grids (tests/ref/dh_refs.inc, tolerances of tests/test_dh.cpp) ----
dh_cases = []
for line in open(os.path.join(REF, "dh_refs.inc")):
    if not line.startswith("{"):
        continue
    v = [s.strip().strip('"') for s in line.split("}")[0].lstrip("{").split(",")]
    if v[5] == "NAN":
        continue
    dh_cases.append(v)
    job(f"M:{v[0]}", [f"xyz={geom(v[1])}", "basis=def2-svp", f"multiplicity={v[2]}", "reference=" + ("uhf" if v[2] == "2" else "rhf"),
                      f"method={v[3]}", "grid=5", "radial_points=400"] + (["dh_aux=def2-svp-rifit"] if v[4] == "true" else []) + TIGHT)
# refused before the SCF runs (key -> extra arguments, expected message); K:dh_d4 runs: D4 by the method's spelling
dh_refused = {"M:refuse_post": (["method=b2plyp", "post=mp2"], "takes no post methods"),
              "M:refuse_grad": (["method=b2plyp", "gradient=true"], "takes no post methods"),
              "M:refuse_dens": (["method=b2plyp", "post=mp2", "density=unrelaxed"], "takes no post methods"),
              "M:refuse_revdsd_d4": (["method=revdsd-pbep86-d4", "dispersion=d4"], "includes its D4 already"),
              "M:refuse_dsd_d4": (["method=dsd-pbep86", "dispersion=d4"], "give d4_functional=")}
for k, (a, _) in dh_refused.items():
    job(k, [f"xyz={geom('water')}", "basis=def2-svp"] + a)
job("M:dh_d4", [f"xyz={geom('water')}", "basis=def2-svp", "method=b2gp-plyp", "dispersion=d4"])


def run(key):
    out = os.path.join(WORK, key.replace(":", "_").replace("(", "").replace(")", "") + ".json")
    p = subprocess.run([EXE] + jobs[key] + [f"out={out}"], capture_output=True, text=True)
    try:
        d = json.load(open(out))
    except Exception as e:
        d = {"error": f"no JSON ({e}); stderr: {p.stderr[-300:]}"}
    d["_exit"], d["_stdout"] = p.returncode, p.stdout
    return key, d


if ONLY:
    jobs = {k: v for k, v in jobs.items() if k.split(":")[0] in ONLY}
order = sorted(jobs, key=lambda k: (not ("alanine" in k or k.startswith("C:") or k.startswith("F:c") or k.startswith("I")), k))
with ThreadPoolExecutor(NPAR) as ex:
    R = dict(ex.map(run, order))

for k, d in R.items():  # every run must have finished without an error and converged
    if ("error" in d or d["_exit"] != 0) and k != "L:unknown" and k not in dh_refused:
        check(f"{k}: run", d.get("error", f"exit {d['_exit']}"), "ok", None)

ok = lambda k: k in R and "error" not in R[k]

for c in cases:
    k = "A:" + c["id"]
    if not ok(k):
        continue
    d = R[k]["scf"]
    dft = c["method"] != "hf"
    ecp = str(c["ecp"]).lower().startswith("true")
    if c.get("pyscf_energy") is not None and not c["pyscf_note"]:
        check(f"{k} E vs pyscf", d["energy"], c["pyscf_energy"], 5e-6 if dft else 1e-7)
    if c.get("orca_energy") is not None and not c["orca_note"]:
        check(f"{k} E vs ORCA", d["energy"], c["orca_energy"], 2e-5 if dft else 1e-7)
    if c["pyscf_note"]:
        continue
    if c.get("pyscf_nuclear") is not None:
        check(f"{k} E_nuc vs pyscf", d["components"]["nuclear"], c["pyscf_nuclear"], 1e-9)
        for comp in ("one_electron", "coulomb"):
            check(f"{k} E_{comp} vs pyscf", d["components"][comp], c["pyscf_" + comp], 2e-5 if dft else 2e-6)
    for i, ax in enumerate("xyz"):
        if c.get("pyscf_dipole_" + ax) is not None:
            check(f"{k} mu_{ax} vs pyscf", d["dipole"][i], c["pyscf_dipole_" + ax], 1e-4 if dft else 1e-5)
        if c.get("orca_dipole_" + ax) is not None and not c["orca_note"]:
            check(f"{k} mu_{ax} vs ORCA", d["dipole"][i], c["orca_dipole_" + ax], 1e-4)

for k, (_, _, _, e) in mp2_ref.items():
    for nfc in (0, 1):
        if ok(f"B:{k}:{nfc}"):
            check(f"B:{k} fc{nfc} MP2 E vs pyscf", R[f"B:{k}:{nfc}"]["post"]["mp2"]["e_total"], e[nfc], 1e-8)

for (k, nfc), (_, _, _, ehf, ecc, et, mu) in cc_ref.items():
    key = f"C:{k}:{nfc}"
    if not ok(key):
        continue
    p = R[key]["post"]
    check(f"{key} E_HF vs pyscf", p["ccsd(t)"]["e_hf"], ehf, 1e-7)
    check(f"{key} E_CCSD,corr vs pyscf", p["ccsd(t)"]["e_ccsd_corr"], ecc, 1e-7)
    check(f"{key} E_(T) vs pyscf", p["ccsd(t)"]["e_triples"], et, 1e-7)
    check(f"{key} CCSD density mu_z vs pyscf", p["ccsd"]["densities"]["unrelaxed"]["dipole"][2], mu, 1e-5)
    check(f"{key} CCSD electrons", p["ccsd"]["densities"]["unrelaxed"]["electrons"], R[key]["nelectrons"], 1e-9)

for c in mpn_ref:
    key = "D:" + c["id"]
    if not ok(key):
        continue
    p = list(R[key]["post"].values())[0]
    check(f"{key} E_total vs ORCA", p["e_total"], c["E_total"], 1e-7)
    check(f"{key} E3 vs ORCA", p["e3"], c["E3"], 1e-7)
    check(f"{key} mu_z vs ORCA", p["densities"]["unrelaxed"]["dipole"][2], c["dipole_au"][2], 1e-5)

for v, r in df_cases:
    key = f"E:{v[0]}"
    if not ok(key):
        continue
    p = R[key]["post"]
    check(f"{key} naux", p["df-ccsd(t)"]["naux"], float(v[2]), 0.5)
    check(f"{key} E_HF vs pyscf", p["df-ccsd(t)"]["e_hf"], float(v[3]), 1e-7)
    check(f"{key} DF-MP2 vs pyscf", p["df-ccsd(t)"]["e_mp2"], float(v[4]), 1e-8)
    check(f"{key} DF-CCSD vs pyscf", p["df-ccsd(t)"]["e_ccsd"], float(v[5]), 1e-7)
    check(f"{key} DF-(T) vs pyscf", p["df-ccsd(t)"]["e_triples"], float(v[6]), 1e-7)
    check(f"{key} MP2 vs pyscf", p["mp2"]["e_corr"], float(v[7]), 1e-8)
    cc = p["ccsd(t)"] if r == "uhf" else p["ccsd"]
    check(f"{key} CCSD vs pyscf", cc["e_ccsd_corr"], float(v[8]), 1e-7)
    if r == "uhf":
        check(f"{key} (T) vs pyscf", cc["e_triples"], float(v[9]), 1e-7)

for v in rohf_cases:
    key = f"N:{v[0]}:{v[1]}"
    if not ok(key):
        continue
    p = R[key]["post"]
    for name, e, k in (("MP2", p["mp2"]["e_total"], (4, 10)), ("DF-MP2", p["df-mp2"]["e_total"], (8, 12))):
        check(f"{key} ROHF {name} vs pyscf", e, float(v[k[0]]), 1e-9)
        check(f"{key} ROHF {name} vs ORCA", e, float(v[k[1]]), 1e-9)


def energy(d, post):
    if post is None:
        return d["scf"]["energy"]
    return d["post"][post]["e_total"]


for k, (a, post, kind, tol) in ff.items():
    keys = [f"F:{k}:{s!r}" for s in (H, -H, H / 2, -H / 2)] + [f"F:{k}:0"]
    if not all(ok(x) for x in keys):
        continue
    e = [energy(R[x], post) for x in keys[:4]]
    d1, d2 = -(e[0] - e[1]) / (2 * H), -(e[2] - e[3]) / H
    fd = (4 * d2 - d1) / 3
    d0 = R[keys[4]]
    mu = d0["scf"]["dipole"][2] if post is None else d0["post"][post]["densities"]["relaxed"]["dipole"][2]
    check(f"F:{k} {kind} mu_z vs -dE/dF", mu, fd, tol)

for k, (atoms, a, tol) in grad_mols.items():
    if not ok(f"G:{k}:0"):
        continue
    g = R[f"G:{k}:0"]["gradient"]
    for i in range(len(atoms)):
        for c in range(3):
            ks = [f"G:{k}:{i}:{c}:{s!r}" for s in (GH, -GH, GH / 2, -GH / 2)]
            if not all(ok(x) for x in ks):
                continue
            e = [R[x]["scf"]["energy"] for x in ks]
            fd = (4 * (e[2] - e[3]) / GH - (e[0] - e[1]) / (2 * GH)) / 3
            check(f"G:{k} dE/dR[{i}][{'xyz'[c]}] vs FD", g[i][c], fd, tol)

for c in d4["cases"]:
    first = True
    for r in c["runs"]:
        key = f"H:{c['name']}:{r['functional']}"
        if r["two_body_only"] or not ok(key):
            continue
        check(f"{key} D4 energy vs dftd4", R[key]["dispersion"]["energy"], r["energy"], 1e-9)
        if first:
            for i, q in enumerate(c["q"]):
                check(f"{key} EEQ q[{i}] vs dftd4", R[key]["eeq_charges"][i], q, 1e-6)
            first = False

for f, zero, atm, e, g in d3runs:
    key = f"L:{f}:{'d3zero' if zero else 'd3bj'}:{'atm' if atm else '2b'}"
    if ok(key):
        check(f"{key} D3 energy vs simple-dftd3", R[key]["dispersion"]["energy"], e, 1e-10)
        for i, v in enumerate(g):
            check(f"{key} D3 gradient[{i}] vs simple-dftd3", R[key]["dispersion"]["gradient"][i // 3][i % 3], v, 1e-10)
u = R["L:unknown"]
check("L:unknown d3_functional fails before the SCF (1 = yes)",
      float(u["_exit"] != 0 and "no D3(BJ) parameters" in u.get("error", "") and not u["_stdout"].strip()), 1.0, 0)

if ok("I:water"):
    p = R["I:water"]["post"]
    check("I:water LCCSD(T) (all LNOs) = CCSD(T)", p["lccsd(t)"]["e_total"], p["ccsd(t)"]["e_total"], 1e-8)
if ok("I:water_dimer_df"):
    p = R["I:water_dimer_df"]["post"]
    check("I:water dimer DF-LMP2 (all LNOs) = DF-MP2", p["lmp2"]["e_total"], p["df-mp2"]["e_total"], 1e-8)
for k in ("J:direct", "J:stored"):
    if ok(k):
        check(f"{k} E vs pyscf", R[k]["scf"]["energy"], cases[0]["pyscf_energy"], 1e-7)
for v in dh_cases:
    k = f"M:{v[0]}"
    if not ok(k):
        continue
    x = R[k]["double_hybrid"]
    check(f"{k} SCF part vs pyscf", x["e_scf"], float(v[5]), 1e-6)
    check(f"{k} MP2 os vs pyscf", x["e_mp2_os"], float(v[6]), 1e-8)
    check(f"{k} MP2 ss vs pyscf", x["e_mp2_ss"], float(v[7]), 1e-8)
    check(f"{k} energy = e_total", R[k]["energy"], x["e_total"], 0.0)
for k, (_, msg) in dh_refused.items():
    if k in R:
        check(f"{k} refused with '{msg}'", float(R[k]["_exit"] != 0 and msg in R[k].get("error", "")), 1.0, 0.0)
if ok("M:dh_d4"):
    d = R["M:dh_d4"]
    check("M:dh_d4 D4 set b2gpplyp found", float(d["dispersion"]["energy"] < 0), 1.0, 0.0)
    check("M:dh_d4 energy_with_dispersion", d["energy_with_dispersion"], d["energy"] + d["dispersion"]["energy"], 1e-12)

def grouped(w, f):  # oscillator strengths summed over degenerate roots
    out = []
    for i in range(len(w)):
        if i == 0 or w[i] - w[i - 1] >= 1e-6:
            out.append(0.0)
        out[-1] += f[i]
    return out


for c in td_ref["cases"]:
    for kind in ("tda", "rpa"):
        for spin in (("singlet",) if c["uks"] else ("singlet", "triplet")):
            key = f"K:{c['id']}:{kind}:{spin}"
            if not ok(key):
                continue
            st = R[key]["excited_states"]["states"]
            ref_w = c[f"{kind}_unrestricted" if c["uks"] else f"{kind}_{spin}"]
            for i, w in enumerate(ref_w):
                check(f"{key} w[{i}] vs pyscf", st[i]["energy"], w, 1e-7)
            if spin == "singlet":
                ref_f = c[f"{kind}_unrestricted_f" if c["uks"] else f"{kind}_singlet_f"]
                got = grouped(ref_w, [x["oscillator_strength"] for x in st])
                for i, (f, rf) in enumerate(zip(got, grouped(ref_w, ref_f))):
                    check(f"{key} f[group {i}] vs pyscf", f, rf, 1e-6)
for k in td_ff:
    keys = [f"K:ff:{k}:{s!r}" for s in (H, -H, H / 2, -H / 2)] + [f"K:ff:{k}:0"]
    if not all(ok(x) for x in keys):
        continue
    e = [R[x]["excited_states"]["states"][0]["energy"] for x in keys[:4]]
    d1, d2 = -(e[0] - e[1]) / (2 * H), -(e[2] - e[3]) / H
    fd = (4 * d2 - d1) / 3
    dd = R[keys[4]]["excited_states"]["states"][0]["difference_densities"]
    check(f"K:ff:{k} relaxed difference mu_z vs -dw/dF", dd["relaxed"]["dipole"][2], fd, 1e-5)
    check(f"K:ff:{k} relaxed difference density electrons", dd["relaxed"]["electrons"], 0.0, 1e-10)

nfail = 0
with open(os.path.join(WORK, "check_dusk_cli.txt"), "w") as f:
    for name, v, r, tol in rows:
        bad = tol is None or not isinstance(v, (int, float)) or abs(v - r) > tol
        nfail += bad
        line = (f"{'FAIL' if bad else 'ok  '} {name}: {v} ref {r}" if tol is None or not isinstance(v, (int, float))
                else f"{'FAIL' if bad else 'ok  '} {name}: diff {v - r:+.2e} (tol {tol:.0e})")
        f.write(line + "\n")
        if bad:
            print(line)
print(f"{len(R)} runs, {len(rows)} checks, {nfail} failed; table: {os.path.join(WORK, 'check_dusk_cli.txt')}")
sys.exit(1 if nfail else 0)
