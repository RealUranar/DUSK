"""Case list of the gradient sweep, shared by the DUSK runner (Windows) and the pyscf generator (cluster).
Geometries in bohr. Writes xyz files with `python cases.py <dir>`."""
import math
import sys
from pathlib import Path

BOHR_PER_ANGSTROM = 1.8897261246257702  # bite::bohr_per_angstrom

ALANINE_A = """C 3.7397119800 5.7537920000 4.1563691300
H 3.8045132700 5.4930881600 3.1025847200
C 2.3162262700 6.2712766400 4.4056752100
O 2.1726673800 7.2931096800 5.1061124200
O 1.3841648200 5.6026955200 3.8746728900
N 4.7292780600 6.8269217600 4.4460402200
C 4.0348213400 4.5312300800 5.0204748000
H 5.0057983100 4.1074823200 4.7884680100
H 3.2938049800 3.7638002400 4.8424516100
H 4.0172167000 4.7934199200 6.0743819000
H 4.6213917300 7.1640654400 5.4015499400
H 4.5693885500 7.6051696800 3.7939428700
H 5.6747746300 6.4667748000 4.3076459000"""

GEOM = {  # bohr, distorted away from equilibrium so that every gradient component is non-trivial
    "water": [("O", (0.0, 0.0, 0.12)), ("H", (0.0, 1.50, -0.95)), ("H", (0.15, -1.38, -1.02))],
    "nh3": [("N", (0.0, 0.0, 0.20)), ("H", (1.80, 0.0, -0.50)), ("H", (-0.90, 1.60, -0.45)), ("H", (-0.95, -1.55, -0.55))],
    "ch2": [("C", (0.0, 0.0, 0.10)), ("H", (0.0, 1.90, -0.60)), ("H", (0.10, -1.85, -0.70))],
    "no": [("N", (0.0, 0.0, 0.0)), ("O", (0.05, 0.0, 2.25))],
    "ch3": [("C", (0.0, 0.0, 0.05)), ("H", (2.05, 0.0, 0.0)), ("H", (-1.0, 1.75, 0.10)), ("H", (-1.05, -1.80, -0.15))],
    "hi": [("H", (0.0, 0.0, 0.0)), ("I", (0.0, 0.0, 3.10))],
    "agh": [("Ag", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 3.10))],
    "ch3i": [("C", (0.0, 0.0, 0.0)), ("I", (0.0, 0.0, 4.10)), ("H", (1.95, 0.0, -0.70)), ("H", (-0.98, 1.70, -0.68)),
             ("H", (-0.97, -1.68, -0.72))],
    "alanine": [(t[0], tuple(float(x) * BOHR_PER_ANGSTROM for x in t[1:4])) for t in (s.split() for s in ALANINE_A.splitlines())],
}
MULT = {"ch2": 3, "no": 2, "ch3": 2}


def rot_matrix():
    """A fixed rotation (axis (1,2,3), 0.7 rad) for the rotation test."""
    a = [1.0, 2.0, 3.0]
    n = math.sqrt(sum(x * x for x in a))
    ux, uy, uz = (x / n for x in a)
    c, s = math.cos(0.7), math.sin(0.7)
    return [[c + ux * ux * (1 - c), ux * uy * (1 - c) - uz * s, ux * uz * (1 - c) + uy * s],
            [uy * ux * (1 - c) + uz * s, c + uy * uy * (1 - c), uy * uz * (1 - c) - ux * s],
            [uz * ux * (1 - c) - uy * s, uz * uy * (1 - c) + ux * s, c + uz * uz * (1 - c)]]


def rotated(name):
    R = rot_matrix()
    return [(s, tuple(sum(R[i][j] * p[j] for j in range(3)) for i in range(3))) for s, p in GEOM[name]]


for _m in ("water", "ch3i", "alanine"):
    GEOM[_m + "_rot"] = rotated(_m)


def C(id, mol, basis, method="hf", ref=None, ri=False, grid=5, gr=True, fd=None, pyscf=True, rot=None, pgrid=None):
    """fd: None (no finite differences), "all" (every coordinate) or a list of (atom, xyz) pairs."""
    m = mol.replace("_rot", "")
    if ref is None:
        ref = "uhf" if MULT.get(m, 1) > 1 else "rhf"
    return dict(id=id, mol=mol, basis=basis, method=method, ref=ref, ri=ri, grid=grid, gr=gr, fd=fd, pyscf=pyscf,
                rot=rot, mult=MULT.get(m, 1), pgrid=pgrid or ((200, 1454) if m == "alanine" else (300, 1454)))


ALA_FD = [(0, 0), (2, 1), (3, 2), (5, 0), (10, 1), (12, 2)]
CASES = [
    # HF, exact integrals
    C("water_hf_svp", "water", "def2-svp", fd="all"),
    C("water_hf_tzvp", "water", "def2-tzvp", fd="all"),
    C("nh3_hf_ccpvdz", "nh3", "cc-pvdz"),
    C("ch2_uhf_svp", "ch2", "def2-svp", fd="all"),
    C("no_uhf_ccpvdz", "no", "cc-pvdz"),
    C("hi_hf_svp_ecp", "hi", "def2-svp", fd="all"),
    C("agh_hf_svp_ecp", "agh", "def2-svp", fd="all"),
    C("alanine_hf_svp", "alanine", "def2-svp", fd=ALA_FD),
    # HF, RI-JK
    C("water_hf_ri", "water", "def2-svp", ri=True, fd="all"),
    C("ch3_uhf_ri", "ch3", "def2-svp", ri=True),
    C("ch3i_hf_ri_ecp", "ch3i", "def2-svp", ri=True, fd="all"),
    C("alanine_hf_ri", "alanine", "def2-svp", ri=True),
    # DFT, exact integrals, grid level 5, grid response
    C("water_lda_svp", "water", "def2-svp", "lda", fd="all"),
    C("water_pbe_svp", "water", "def2-svp", "pbe", fd="all"),
    C("water_b3lyp_svp", "water", "def2-svp", "b3lyp", fd="all"),
    C("water_tpss_svp", "water", "def2-svp", "tpss", fd="all"),
    C("water_r2scan_svp", "water", "def2-svp", "r2scan", fd="all"),
    C("water_wb97x_svp", "water", "def2-svp", "wb97x", fd="all"),
    C("water_camb3lyp_svp", "water", "def2-svp", "hyb_gga_xc_cam_b3lyp", fd="all"),
    C("water_hse06_svp", "water", "def2-svp", "hyb_gga_xc_hse06", fd="all"),
    C("nh3_pbe0_tzvp", "nh3", "def2-tzvp", "pbe0"),
    C("ch3_uks_pbe_svp", "ch3", "def2-svp", "pbe", fd="all"),
    C("ch2_uks_b3lyp_svp", "ch2", "def2-svp", "b3lyp"),
    C("ch3_uks_tpss_svp", "ch3", "def2-svp", "tpss"),
    C("no_uks_wb97x_ccpvdz", "no", "cc-pvdz", "wb97x"),
    C("hi_pbe_svp_ecp", "hi", "def2-svp", "pbe", fd="all"),
    C("agh_b3lyp_svp_ecp", "agh", "def2-svp", "b3lyp"),
    C("alanine_b3lyp_svp", "alanine", "def2-svp", "b3lyp"),
    # DFT, RI
    C("water_pbe_ri", "water", "def2-svp", "pbe", ri=True, fd="all"),
    C("water_b3lyp_ri", "water", "def2-svp", "b3lyp", ri=True),
    C("water_wb97x_ri", "water", "def2-svp", "wb97x", ri=True),
    C("ch3i_b3lyp_ri_ecp", "ch3i", "def2-svp", "b3lyp", ri=True),
    C("alanine_pbe_ri", "alanine", "def2-svp", "pbe", ri=True),
    # DFT without grid response (pyscf's default)
    C("water_pbe_svp_gr0", "water", "def2-svp", "pbe", gr=False),
    C("water_b3lyp_svp_gr0", "water", "def2-svp", "b3lyp", gr=False),
    C("water_tpss_svp_gr0", "water", "def2-svp", "tpss", gr=False),
    # coarse grids: the exact derivative of the grid energy (finite differences only)
    C("water_pbe_g1", "water", "def2-svp", "pbe", grid=1, fd="all", pyscf=False),
    C("water_tpss_g2", "water", "def2-svp", "tpss", grid=2, fd="all", pyscf=False),
    C("ch3_uks_b3lyp_g1", "ch3", "def2-svp", "b3lyp", grid=1, fd="all", pyscf=False),
    # rotated geometries (compared with the unrotated case)
    C("water_hf_svp_rot", "water_rot", "def2-svp", rot="water_hf_svp"),
    C("water_b3lyp_svp_rot", "water_rot", "def2-svp", "b3lyp", rot="water_b3lyp_svp"),
    C("ch3i_hf_ri_ecp_rot", "ch3i_rot", "def2-svp", ri=True, rot="ch3i_hf_ri_ecp"),
    C("alanine_hf_svp_rot", "alanine_rot", "def2-svp", rot="alanine_hf_svp"),
]
XC = {"lda": "lda_x,lda_c_vwn_3", "pbe": "gga_x_pbe,gga_c_pbe", "b3lyp": "hyb_gga_xc_b3lyp", "pbe0": "hyb_gga_xc_pbeh",
      "tpss": "mgga_x_tpss,mgga_c_tpss", "r2scan": "mgga_x_r2scan,mgga_c_r2scan", "wb97x": "hyb_gga_xc_wb97x"}


def write_xyz(d):
    d = Path(d)
    d.mkdir(parents=True, exist_ok=True)
    for name, atoms in GEOM.items():
        rows = [f"{s} {p[0]:.12f} {p[1]:.12f} {p[2]:.12f}" for s, p in atoms]
        (d / f"{name}.xyz").write_text(f"{len(atoms)}\n{name} (bohr)\n" + "\n".join(rows) + "\n")


if __name__ == "__main__":
    write_xyz(sys.argv[1] if len(sys.argv) > 1 else "geom")
    assert len({c["id"] for c in CASES}) == len(CASES)
    print(len(CASES), "cases")
