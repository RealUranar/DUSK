"""Case list of the correlated-energy sweep -> cases.json (read by gen_refs.py on the cluster and run_dusk.py here)."""
import json

HEAVY = {"h2o": 1, "nh3": 1, "hf": 1, "n2": 2, "ch2o": 2, "ch3f": 2, "ch3": 1, "oh": 1, "o2": 2}
MULT = {"ch3": 2, "oh": 2, "o2": 3}
CASES = []


def C(cid, mol, basis, fc, post, kind, ref=None, aux=None, lno=None, loc=None):
    nfc = HEAVY[mol] if fc else 0
    mult = MULT.get(mol, 1)
    CASES.append(dict(id=cid, mol=mol, basis=basis, nfc=nfc, mult=mult, ref=ref or ("uhf" if mult > 1 else "rhf"),
                      post=post, kind=kind, aux=aux, lno=lno, loc=loc))


CONV = ["mp2", "ccsd(t)"]
for cid, mol, basis, fc in [("R1", "h2o", "def2-svp", 0), ("R2", "h2o", "def2-svp", 1), ("R3", "h2o", "def2-tzvp", 1),
                            ("R4", "h2o", "cc-pvdz", 0), ("R5", "h2o", "cc-pvtz", 1), ("R6", "nh3", "def2-svp", 1),
                            ("R7", "hf", "cc-pvdz", 1), ("R8", "n2", "def2-tzvp", 1), ("R9", "ch2o", "def2-svp", 1),
                            ("R10", "ch3f", "def2-svp", 1), ("R11", "n2", "cc-pvtz", 0),
                            ("U1", "ch3", "def2-svp", 0), ("U2", "ch3", "def2-svp", 1), ("U3", "ch3", "def2-tzvp", 1),
                            ("U4", "oh", "cc-pvdz", 1), ("U5", "oh", "def2-tzvp", 0), ("U6", "o2", "def2-svp", 1),
                            ("U7", "o2", "cc-pvdz", 0)]:
    C(cid, mol, basis, fc, CONV, "conv")
for cid, mol, basis, fc in [("M1", "h2o", "def2-svp", 0), ("M2", "h2o", "cc-pvdz", 1), ("M3", "nh3", "def2-svp", 1),
                            ("M4", "hf", "def2-tzvp", 0), ("M5", "n2", "def2-svp", 1), ("M6", "oh", "def2-svp", 0),
                            ("M7", "ch3", "def2-svp", 1), ("M8", "o2", "cc-pvdz", 1)]:
    C(cid, mol, basis, fc, ["mp2", "mp3", "mp4sdq", "mp4"], "mpn")
for cid, mol, basis, fc, aux, post in [
        ("D1", "h2o", "def2-svp", 1, "def2-svp-rifit", ["df-mp2", "df-ccsd(t)"]),
        ("D2", "nh3", "def2-tzvp", 1, "def2-tzvp-rifit", ["df-mp2", "df-ccsd(t)"]),
        ("D3", "ch2o", "def2-svp", 1, "def2-svp-rifit", ["df-mp2", "df-ccsd(t)"]),
        ("D4", "h2o", "cc-pvdz", 1, "autoaux", ["df-mp2", "df-ccsd(t)"]),
        ("D5", "ch3", "def2-svp", 1, "def2-svp-rifit", ["df-mp2", "df-ccsd(t)"]),
        ("D6", "o2", "def2-tzvp", 0, "def2-tzvp-rifit", ["df-mp2"]),
        ("D7", "oh", "cc-pvdz", 1, "def2-svp-rifit", ["df-mp2", "df-ccsd(t)"])]:
    C(cid, mol, basis, fc, post, "df", aux=aux)
LOC = ["lmp2", "lccsd(t)"]
for cid, mol, basis, fc, aux, lno, loc in [
        ("L1", "h2o", "def2-svp", 1, None, 0.0, None),
        ("L2", "ch2o", "def2-svp", 1, "def2-svp-rifit", 0.0, None),
        ("L3", "ch3", "def2-svp", 1, None, 0.0, None),
        ("L4", "ch2o", "def2-svp", 1, None, 1e-6, None),
        ("L5", "nh3", "def2-tzvp", 1, None, 1e-6, "boys"),
        ("L6", "ch3", "def2-tzvp", 1, None, 1e-6, None),
        ("L7", "ch3f", "def2-svp", 1, None, 1e-7, None)]:
    C(cid, mol, basis, fc, LOC, "local", aux=aux, lno=lno, loc=loc)

if __name__ == "__main__":
    json.dump(CASES, open("cases.json", "w"), indent=1)
    print(len(CASES), "cases")
