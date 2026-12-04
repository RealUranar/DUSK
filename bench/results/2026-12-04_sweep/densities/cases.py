"""Case definitions of the densities/properties sweep, shared by run_dusk.py (Windows) and ref_pyscf.py / ref_orca.py (cluster)."""
import numpy as np

BOHR = 1.8897261246257702  # bite::bohr_per_angstrom


def _triatomic(center, r1, r2, angle_deg, euler):
    """X-H1-H2 with X at center (angstrom), bonds r1/r2, angle, rotated by z-y-z Euler angles (deg): no symmetry left."""
    a = np.radians(angle_deg)
    h1 = np.array([r1, 0.0, 0.0])
    h2 = np.array([r2 * np.cos(a), r2 * np.sin(a), 0.0])
    al, be, ga = np.radians(euler)
    Rz = lambda t: np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])
    Ry = lambda t: np.array([[np.cos(t), 0, np.sin(t)], [0, 1, 0], [-np.sin(t), 0, np.cos(t)]])
    R = Rz(al) @ Ry(be) @ Rz(ga)
    c = np.array(center)
    return [c, c + R @ h1, c + R @ h2]


def _water():
    p = _triatomic((0.12, -0.08, 0.21), 0.958, 0.972, 103.8, (31.0, 57.0, 112.0))
    return [("O", p[0]), ("H", p[1]), ("H", p[2])]


def _nh2():
    p = _triatomic((-0.15, 0.11, 0.07), 1.022, 1.031, 102.5, (-47.0, 71.0, 23.0))
    return [("N", p[0]), ("H", p[1]), ("H", p[2])]


def _oh():
    d = np.array([0.36, 0.48, 0.8])
    o = np.array([0.3, -0.2, 0.1])
    return [("O", o), ("H", o + 0.970 * d / np.linalg.norm(d))]


CH3F = [("C", (0.0, 0.0, 0.0)), ("F", (0.0, 0.0, 1.383)), ("H", (1.0296175719, 0.0, -0.3485063208)),
        ("H", (-0.5148087860, 0.8916749735, -0.3485063208)), ("H", (-0.5148087860, -0.8916749735, -0.3485063208))]

# name: (atoms in angstrom, charge, multiplicity)
MOLS = {"h2o": (_water(), 0, 1), "nh2": (_nh2(), 0, 2), "h2op": (_water(), 1, 2), "ohm": (_oh(), -1, 1), "ch3f": (CH3F, 0, 1)}


def xyz_text(mol):
    atoms = MOLS[mol][0]
    return f"{len(atoms)}\n{mol} (angstrom), densities sweep 2026-12-04\n" + "".join(
        f"{s:2s} {x:18.12f} {y:18.12f} {z:18.12f}\n" for s, (x, y, z) in atoms)


def atoms_bohr(mol):
    return [(s, tuple(float(v) * BOHR for v in p)) for s, p in MOLS[mol][0]]


# DUSK runs: id, mol, basis, reference, method, post list, frozen core, density kind, triples_invariant
# densities named in the JSON: scf, and post[<m>].densities.{unrelaxed,relaxed}
RUNS = [
    ("h2o_hf", "h2o", "def2-svp", "rhf", "hf", "", 0, "none", True),
    ("h2o_b3lyp", "h2o", "def2-svp", "rhf", "b3lyp", "", 0, "none", True),
    ("h2o_pbe", "h2o", "def2-svp", "rhf", "pbe", "", 0, "none", True),
    ("h2o_cc_fc0", "h2o", "def2-svp", "rhf", "hf", "mp2,ccsd,ccsd(t)", 0, "both", True),
    ("h2o_cc_fc1", "h2o", "def2-svp", "rhf", "hf", "mp2,ccsd(t)", 1, "both", True),
    ("h2o_cct_canon", "h2o", "def2-svp", "rhf", "hf", "ccsd(t)", 0, "both", False),
    ("h2o_mpn_fc0", "h2o", "def2-svp", "rhf", "hf", "mp3,mp4sdq,mp4", 0, "unrelaxed", True),
    ("h2o_mpn_fc1", "h2o", "def2-svp", "rhf", "hf", "mp3", 1, "unrelaxed", True),
    ("nh2_uhf", "nh2", "def2-svp", "uhf", "hf", "", 0, "none", True),
    ("nh2_rohf", "nh2", "def2-svp", "rohf", "hf", "", 0, "none", True),
    ("nh2_pbe0", "nh2", "def2-svp", "uhf", "pbe0", "", 0, "none", True),
    ("nh2_cc_fc1", "nh2", "def2-svp", "uhf", "hf", "mp2,ccsd,ccsd(t)", 1, "both", True),
    ("nh2_mp2_fc0", "nh2", "def2-svp", "uhf", "hf", "mp2", 0, "both", True),
    ("nh2_mpn_fc0", "nh2", "def2-svp", "uhf", "hf", "mp3,mp4sdq,mp4", 0, "unrelaxed", True),
    ("h2op_uhf", "h2op", "def2-svp", "uhf", "hf", "", 0, "none", True),
    ("h2op_mp2_fc0", "h2op", "def2-svp", "uhf", "hf", "mp2", 0, "both", True),
    ("ohm_hf", "ohm", "def2-svpd", "rhf", "hf", "", 0, "none", True),
    ("ohm_cc_fc0", "ohm", "def2-svpd", "rhf", "hf", "mp2,ccsd(t)", 0, "both", True),
    ("ch3f_hf", "ch3f", "cc-pvdz", "rhf", "hf", "", 0, "none", True),
    ("ch3f_b3lyp", "ch3f", "cc-pvdz", "rhf", "b3lyp", "", 0, "none", True),
    ("ch3f_cc_fc2", "ch3f", "cc-pvdz", "rhf", "hf", "mp2,ccsd(t)", 2, "both", True),
]
RUN = {r[0]: r for r in RUNS}

# DUSK-internal finite-field checks of relaxed dipoles: base run ids (energies only, no density)
FD_RUNS = ["h2o_hf", "h2o_cc_fc0", "nh2_cc_fc1", "ohm_cc_fc0"]
FD_STEPS = (2e-3, 1e-3)
