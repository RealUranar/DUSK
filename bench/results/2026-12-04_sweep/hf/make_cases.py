"""Write geometries (angstrom) and cases.json for the HF sweep. Run: python make_cases.py"""
import json, math, os

here = os.path.dirname(os.path.abspath(__file__))
G = {
    "nh3": [("N", 0, 0, 0.1173), ("H", 0, 0.9377, -0.2737), ("H", 0.8121, -0.46885, -0.2737), ("H", -0.8121, -0.46885, -0.2737)],
    "ch4": [("C", 0.01, -0.02, 0.03), ("H", 0.6276, 0.6276, 0.6276), ("H", -0.6276, -0.6276, 0.6276), ("H", -0.6276, 0.6276, -0.6276), ("H", 0.6276, -0.6276, -0.6276)],
    "n2": [("N", 0, 0, 0.549), ("N", 0, 0, -0.549)],
    "n2_stretched": [("N", 0, 0, 1.0), ("N", 0, 0, -1.0)],
    "co": [("C", 0, 0, -0.6446), ("O", 0, 0, 0.4836)],
    "hf": [("F", 0, 0, 0.0929), ("H", 0, 0, -0.8241)],
    "o2": [("O", 0, 0, 0.6037), ("O", 0, 0, -0.6037)],
    "ch3": [("C", 0, 0, 0), ("H", 1.079, 0, 0), ("H", -0.5395, 0.934441, 0), ("H", -0.5395, -0.934441, 0)],
    "no": [("N", 0, 0, -0.6152), ("O", 0, 0, 0.5356)],
    "oh": [("O", 0.1, 0.2, 0.0), ("H", 0.1, 0.2, 0.970)],
    "nh4": [("N", 0.1, 0, 0), ("H", 0.6964, 0.5964, 0.5964), ("H", -0.4964, -0.5964, 0.5964), ("H", -0.4964, 0.5964, -0.5964), ("H", 0.6964, -0.5964, -0.5964)],
    "c2h4": [("C", 0, 0, 0.6695), ("C", 0, 0, -0.6695), ("H", 0, 0.9289, 1.2321), ("H", 0, -0.9289, 1.2321), ("H", 0, 0.9289, -1.2321), ("H", 0, -0.9289, -1.2321)],
    "hi": [("H", 0, 0, 0), ("I", 0, 0, 1.609)],
    "agh": [("Ag", 0, 0, 0), ("H", 0, 0, 1.618)],
    "i2": [("I", 0, 0, 0), ("I", 0, 0, 2.666)],
    "xef2": [("Xe", 0, 0, 0), ("F", 0, 0, 1.977), ("F", 0, 0, -1.977)],
    "rbh": [("Rb", 0, 0, 0), ("H", 0, 0, 2.367)],
}
bz = []
for k in range(6):
    a = math.pi / 3 * k
    bz.append(("C", 1.397 * math.cos(a), 1.397 * math.sin(a), 0.0))
for k in range(6):
    a = math.pi / 3 * k
    bz.append(("H", 2.481 * math.cos(a), 2.481 * math.sin(a), 0.0))
G["benzene"] = bz
os.makedirs(os.path.join(here, "geom"), exist_ok=True)
for n, at in G.items():
    with open(os.path.join(here, "geom", n + ".xyz"), "w") as f:
        f.write(f"{len(at)}\n{n}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, x, y, z in at))

C = []
def c(id, geom, basis, ref="rhf", charge=0, mult=1, jk="auto", orca=False, **kw):
    C.append(dict(id=id, geom=geom, basis=basis, ref=ref, charge=charge, mult=mult, jk=jk, orca=orca, **kw))

# RHF, exact J/K
for i, b in enumerate(["sto-3g", "6-31gs", "def2-svp", "def2-tzvp", "def2-qzvp", "cc-pvdz", "cc-pvtz", "aug-cc-pvdz"]):
    c(f"r_h2o_{b}", "water", b, orca=(b in ("def2-tzvp", "cc-pvtz")))
c("r_nh3_def2-svp", "nh3", "def2-svp"); c("r_nh3_aug-cc-pvdz", "nh3", "aug-cc-pvdz")
c("r_ch4_cc-pvdz", "ch4", "cc-pvdz"); c("r_ch4_sto-3g", "ch4", "sto-3g")
c("r_n2_cc-pvtz", "n2", "cc-pvtz"); c("r_co_def2-tzvp", "co", "def2-tzvp", orca=True)
c("r_hf_aug-cc-pvdz", "hf", "aug-cc-pvdz")
c("r_ohm_aug-cc-pvdz", "oh", "aug-cc-pvdz", charge=-1)
c("r_nh4p_def2-svp", "nh4", "def2-svp", charge=1); c("r_nh4p_cc-pvtz", "nh4", "cc-pvtz", charge=1)
c("r_c2h4_6-31gs", "c2h4", "6-31gs", orca=True)
c("r_benzene_def2-svp", "benzene", "def2-svp", orca=True); c("r_benzene_cc-pvdz", "benzene", "cc-pvdz")
c("r_alanine_cc-pvdz", "alanine", "cc-pvdz", orca=True); c("r_alanine_6-31gs", "alanine", "6-31gs")
c("r_alanine_def2-tzvp", "alanine", "def2-tzvp")
# RHF with ECP elements
for m in ["hi", "agh", "i2", "xef2", "rbh"]:
    for b in ["def2-svp", "def2-tzvp"]:
        c(f"e_{m}_{b}", m, b, orca=True)
# UHF
c("u_o2_def2-svp", "o2", "def2-svp", ref="uhf", mult=3, orca=True)
c("u_o2_cc-pvtz", "o2", "cc-pvtz", ref="uhf", mult=3)
c("u_ch3_def2-tzvp", "ch3", "def2-tzvp", ref="uhf", mult=2, orca=True)
c("u_no_cc-pvdz", "no", "cc-pvdz", ref="uhf", mult=2, orca=True)
c("u_oh_aug-cc-pvdz", "oh", "aug-cc-pvdz", ref="uhf", mult=2, orca=True)
c("u_h2op_def2-svp", "water", "def2-svp", ref="uhf", charge=1, mult=2)
c("u_hip_def2-svp", "hi", "def2-svp", ref="uhf", charge=1, mult=2, orca=True)
c("u_n2str_cc-pvdz", "n2_stretched", "cc-pvdz", ref="uhf", mult=1, broken=True)
c("r_n2str_cc-pvdz", "n2_stretched", "cc-pvdz")
# ROHF (experimental in DUSK)
c("o_o2_def2-svp", "o2", "def2-svp", ref="rohf", mult=3, orca=True)
c("o_ch3_def2-tzvp", "ch3", "def2-tzvp", ref="rohf", mult=2, orca=True)
c("o_no_cc-pvdz", "no", "cc-pvdz", ref="rohf", mult=2, orca=True)
c("o_h2op_def2-svp", "water", "def2-svp", ref="rohf", charge=1, mult=2)
c("o_hip_def2-svp", "hi", "def2-svp", ref="rohf", charge=1, mult=2, orca=True)
c("o_oh_aug-cc-pvdz", "oh", "aug-cc-pvdz", ref="rohf", mult=2)
# explicit J/K modes
c("d_alanine_def2-svp", "alanine", "def2-svp", jk="direct")
c("s_alanine_def2-svp", "alanine", "def2-svp", jk="stored")
c("d_benzene_def2-tzvp", "benzene", "def2-tzvp", jk="direct")
c("d_hi_def2-tzvp", "hi", "def2-tzvp", jk="direct")
c("d_o2_def2-tzvp", "o2", "def2-tzvp", ref="uhf", mult=3, jk="direct")
c("d_ch3_def2-svp", "ch3", "def2-svp", ref="rohf", mult=2, jk="direct")
# RI, def2-universal-jkfit on both sides
c("i_h2o_def2-tzvp", "water", "def2-tzvp", jk="ri", orca=True)
c("i_benzene_def2-svp", "benzene", "def2-svp", jk="ri", orca=True)
c("i_alanine_def2-svp", "alanine", "def2-svp", jk="ri")
c("i_hi_def2-svp", "hi", "def2-svp", jk="ri", orca=True)
c("i_agh_def2-tzvp", "agh", "def2-tzvp", jk="ri", orca=True)
c("i_xef2_def2-svp", "xef2", "def2-svp", jk="ri")
c("i_o2_def2-svp", "o2", "def2-svp", ref="uhf", mult=3, jk="ri", orca=True)
c("i_ch3_def2-svp", "ch3", "def2-svp", ref="rohf", mult=2, jk="ri")
c("i_nh4p_cc-pvdz", "nh4", "cc-pvdz", charge=1, jk="ri")
# linear dependence removal with a raised threshold (same threshold on both sides)
c("l_benzene_aug-cc-pvdz", "benzene", "aug-cc-pvdz")
c("l_benzene_aug-cc-pvdz_ld", "benzene", "aug-cc-pvdz", lindep=1e-3)
c("l_h2o_def2-qzvp_ld", "water", "def2-qzvp", lindep=1e-2)

with open(os.path.join(here, "cases.json"), "w") as f:
    json.dump(C, f, indent=1)
print(len(C), "cases,", sum(x["orca"] for x in C), "with ORCA")
