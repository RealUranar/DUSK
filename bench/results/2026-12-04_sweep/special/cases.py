"""Case list of the 'special' sweep: writes geom/*.xyz (new ones), runs/<id>.inp (DUSK) and cases.json (pyscf side)."""
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
A2B = 1.8897261246257702  # bite::bohr_per_angstrom

NEW_GEOM = {
    "nh2": [("N", 0, 0, 0), ("H", 0, 0.8036, -0.6347), ("H", 0, -0.8036, -0.6347)],
    "cn": [("C", 0, 0, 0), ("N", 0, 0, 1.172)],
    "no": [("N", 0, 0, 0), ("O", 0, 0, 1.151)],
    "o2": [("O", 0, 0, 0), ("O", 0, 0, 1.208)],
    "h2_2.0": [("H", 0, 0, 0), ("H", 0, 0, 2.0)],
}
a = 1.03 / math.sqrt(3)
NEW_GEOM["nh4p"] = [("N", 0, 0, 0), ("H", a, a, a), ("H", -a, -a, a), ("H", -a, a, -a), ("H", a, -a, -a)]

TIGHT = {"convergence": "tight", "integral_threshold": "1e-14"}
FIELD_OBL = "0.004,-0.006,0.008"
PC_W = "-0.8,0.0,0.0,3.0;0.4,2.5,0.5,-1.0"          # q,x,y,z (angstrom)
PC_W3 = PC_W + ";0.3,-2.0,-2.0,1.5"
PC_CH3 = "0.6,0.0,0.0,3.2;-0.6,3.0,0.0,0.5"
PC_HI = "0.5,0.0,2.0,3.5;-0.5,0.0,-2.0,-2.5"


def case(cid, geom, basis="def2-svp", method="hf", ref="rhf", charge=0, mult=1, q=("energy",), dusk=None, pyscf=None):
    return {"id": cid, "geom": geom, "basis": basis, "method": method, "reference": ref, "charge": charge,
            "multiplicity": mult, "q": list(q), "dusk": dict(dusk or {}), "pyscf": dict(pyscf or {})}


C = []
# ---- external fields
C += [case("fld_wd_hf", "water_dimer", q=("energy", "dipole"), dusk={"field": FIELD_OBL}),
      case("fld_wd_pbe", "water_dimer", method="pbe", q=("energy", "dipole"), dusk={"field": FIELD_OBL}),
      case("fld_ch3_uhf", "ch3", ref="uhf", mult=2, q=("energy", "s2", "dipole"), dusk={"field": "0.005,0,0.01"}),
      case("fld_hi_hf", "hi", q=("energy", "dipole"), dusk={"field": "0,0,0.01"}),
      case("fld_wd_b3lyp_so", "water_dimer", method="b3lyp", q=("energy",), dusk={"field": FIELD_OBL, "second_order": "on"}),
      case("fld_grad_err", "water", q=("error",), dusk={"field": "0,0,0.01", "gradient": "true"})]
# ---- point charges
C += [case("pc_w_hf", "water", q=("energy", "dipole"), dusk={"point_charges": PC_W}),
      case("pc_w_pbe", "water", method="pbe", q=("energy", "dipole"), dusk={"point_charges": PC_W3}),
      case("pc_ch3_uhf", "ch3", ref="uhf", mult=2, q=("energy", "s2"), dusk={"point_charges": PC_CH3}),
      case("pc_hi_hf", "hi", q=("energy",), dusk={"point_charges": PC_HI}),
      # same charges as pc_w_pbe, all in bohr: two from a file, one inline (file + inline are added)
      case("pc_w_bohr_file", "water_bohr", q=("energy",), dusk={"units": "bohr", "point_charges_file": "pc_w_bohr.txt",
                                                                "point_charges": "PC3_BOHR"}, pyscf={"pc": PC_W3})]
# ---- stability analysis
C += [case("st_w_hf", "water", q=("energy", "hess"), dusk={"stability_check": "true"}),
      case("st_w_pbe", "water", method="pbe", q=("energy", "hess"), dusk={"stability_check": "true"}),
      case("st_ch3_uhf", "ch3", ref="uhf", mult=2, q=("energy", "s2", "hess"), dusk={"stability_check": "true"}),
      case("st_h2_rhf", "h2_2.0", q=("energy", "hess"), dusk={"stability_check": "true"}),
      case("st_h2_bs", "h2_2.0", ref="uhf", q=("energy", "s2", "hess"), dusk={"stability_check": "true"}, pyscf={"bs": True}),
      case("st_h2_mix", "h2_2.0", ref="uhf", q=("energy", "s2"), dusk={"broken_symmetry": "45"}, pyscf={"bs": True})]
# ---- second-order solver and SOSCF against the same reference
C += [case("so_w_b3lyp_on", "water", method="b3lyp", dusk={"second_order": "on"}),
      case("so_w_b3lyp_off", "water", method="b3lyp", dusk={"second_order": "off"}),
      case("so_w_b3lyp_soscf", "water", method="b3lyp", dusk={"soscf": "true"}),
      case("so_ch3_on", "ch3", ref="uhf", mult=2, q=("energy", "s2"), dusk={"second_order": "on"}),
      case("so_ch3_off", "ch3", ref="uhf", mult=2, q=("energy", "s2"), dusk={"second_order": "off"}),
      case("so_no_on", "no", ref="uhf", mult=2, q=("energy", "s2"), dusk={"second_order": "on"}),
      case("so_no_off", "no", ref="uhf", mult=2, q=("energy", "s2"), dusk={"second_order": "off"})]
# ---- spin contamination
C += [case("sp_nh2_uhf", "nh2", ref="uhf", mult=2, q=("energy", "s2")),
      case("sp_cn_uhf", "cn", ref="uhf", mult=2, q=("energy", "s2")),
      case("sp_o2_uhf", "o2", ref="uhf", mult=3, q=("energy", "s2")),
      case("sp_cn_uks", "cn", method="pbe", ref="uhf", mult=2, q=("energy", "s2")),
      case("sp_o2_uks", "o2", method="pbe", ref="uhf", mult=3, q=("energy", "s2")),
      case("sp_ch3_rohf", "ch3", ref="rohf", mult=2, q=("energy", "s2")),
      case("sp_o2_rohf", "o2", ref="rohf", mult=3, q=("energy", "s2"))]
# ---- effective core potentials
C += [case("ecp_hi_hf", "hi", q=("energy", "dipole", "gradient"), dusk={"gradient": "true"}),
      case("ecp_agh_hf", "agh", q=("energy", "gradient"), dusk={"gradient": "true"}),
      case("ecp_auh_pbe", "auh", method="pbe", q=("energy",)),
      case("ecp_i_uhf", "i_atom", ref="uhf", mult=2, q=("energy", "s2")),
      case("ecp_ch3i_hf", "ch3i", q=("energy", "gradient"), dusk={"gradient": "true"})]
# ---- linear dependence
C += [case("ld_w_svpd", "water", basis="def2-svpd", q=("energy", "nmo", "smin")),
      case("ld_w_svpd_1e2", "water", basis="def2-svpd", q=("energy", "nmo", "smin"), dusk={"linear_dependence": "1e-2"}),
      case("ld_wd_svpd_3e3", "water_dimer", basis="def2-svpd", q=("energy", "nmo", "smin"), dusk={"linear_dependence": "3e-3"})]
# ---- gly15, RI on both sides
C += [case("g15_hf_ri", "gly15", q=("energy",), dusk={"aux_basis": "def2-universal-jkfit", "jk": "ri", "threads": "16"}),
      case("g15_pbe_ri", "gly15", method="pbe", q=("energy",), dusk={"aux_basis": "def2-universal-jkfit", "jk": "ri", "threads": "16"})]

# ---- D4 (reference ORCA; the SCF part is not compared)
D4 = [("d4_w_pbe", "water", "pbe", 0, "def2-svp"), ("d4_ala_b3lyp", "alanine", "b3lyp", 0, "sto-3g"),
      ("d4_suc_pbe0", "sucrose", "pbe0", 0, "sto-3g"), ("d4_nh4p_pbe", "nh4p", "pbe", 1, "def2-svp"),
      ("d4_ch3i_pbe", "ch3i", "pbe", 0, "def2-svp"), ("d4_ala_tpss", "alanine", "tpss", 0, "sto-3g"),
      ("d4_ala_r2scan", "alanine", "r2scan", 0, "sto-3g"), ("d4_wd_hf", "water_dimer", "hf", 0, "def2-svp"),
      ("d4_hi_pbe", "hi", "pbe", 0, "def2-svp"), ("d4_g15_pbe", "gly15", "pbe", 0, "sto-3g")]
for cid, g, m, chg, bas in D4:
    C.append(case(cid, g, basis=bas, method=m, charge=chg, q=("d4",),
                  dusk={"dispersion": "d4", "eeq": "true", "convergence": "sloppy", "grid": "1"}))


def read_xyz(name):
    ls = (HERE / "geom" / f"{name}.xyz").read_text().splitlines()
    return [(t[0], *map(float, t[1:4])) for t in (s.split() for s in ls[2:2 + int(ls[0])])]


def write_xyz(name, rows, comment):
    (HERE / "geom" / f"{name}.xyz").write_text(f"{len(rows)}\n{comment}\n" + "".join(
        f"{s:2s} {x:18.12f} {y:18.12f} {z:18.12f}\n" for s, x, y, z in rows))


def pcs(text):
    return [tuple(map(float, p.split(","))) for p in text.split(";")]


def main():
    for k, rows in NEW_GEOM.items():
        write_xyz(k, rows, f"{k} (angstrom, typed for the special sweep)")
    write_xyz("water_bohr", [(s, x * A2B, y * A2B, z * A2B) for s, x, y, z in read_xyz("water")], "water in bohr")
    pc3 = [(q, x * A2B, y * A2B, z * A2B) for q, x, y, z in pcs(PC_W3)]
    (HERE / "runs" / "pc_w_bohr.txt").write_text("".join(f"{q} {x:.12f} {y:.12f} {z:.12f}\n" for q, x, y, z in pc3[:2]))
    out = []
    for c in C:
        keys = {"xyz": f"../geom/{c['geom']}.xyz", "basis": c["basis"], "method": c["method"], "reference": c["reference"],
                "charge": c["charge"], "multiplicity": c["multiplicity"], "threads": 8, "grid": 5, **TIGHT}
        if c["method"] == "hf":
            keys.pop("grid")
        keys.update(c["dusk"])
        if keys.get("point_charges") == "PC3_BOHR":
            q, x, y, z = pc3[2]
            keys["point_charges"] = f"{q},{x:.12f},{y:.12f},{z:.12f}"
        (HERE / "runs" / f"{c['id']}.inp").write_text("".join(f"{k} = {v}\n" for k, v in keys.items()))
        c["atoms"] = [(s, x, y, z) for s, x, y, z in read_xyz(c["geom"] if c["geom"] != "water_bohr" else "water")]
        c["field"] = [float(v) for v in c["dusk"]["field"].split(",")] if "field" in c["dusk"] else None
        pc = c["pyscf"].get("pc") or c["dusk"].get("point_charges")
        c["pcs"] = pcs(pc) if pc else None  # angstrom
        out.append(c)
    (HERE / "cases.json").write_text(json.dumps(out, indent=1))
    print(len(out), "cases")


if __name__ == "__main__":
    main()
