"""Case list of the DFT energy sweep, shared by run_pyscf.py / run_orca.py (cluster) and run_dusk.py / compare.py (here)."""
BOHR_PER_ANGSTROM = 1.8897261246257702  # bite::bohr_per_angstrom, used for pyscf and ORCA so that both see DUSK's geometry

# key: (DUSK method, pyscf/libxc xc string, ORCA keyword or None)
XC = {
    "svwn":     ("svwn", "lda_x,lda_c_vwn_3", None),
    "svwn5":    ("svwn5", "lda_x,lda_c_vwn", "LDA"),
    "svwn_rpa": ("lda_x,lda_c_vwn_rpa", "lda_x,lda_c_vwn_rpa", "VWN3"),
    "pbe":      ("pbe", "gga_x_pbe,gga_c_pbe", "PBE"),
    "blyp":     ("blyp", "gga_x_b88,gga_c_lyp", "BLYP"),
    "bp86":     ("gga_x_b88,gga_c_p86", "gga_x_b88,gga_c_p86", None),  # libxc P86 has the PZ81 local part
    "bp86vwn":  ("gga_x_b88,gga_c_p86vwn", "gga_x_b88,gga_c_p86vwn", None),  # ORCA's BP86 has a PW92 local part: no libxc id
    "revpbe":   ("gga_x_pbe_r,gga_c_pbe", "gga_x_pbe_r,gga_c_pbe", "revPBE"),
    "tpss":     ("tpss", "mgga_x_tpss,mgga_c_tpss", "TPSS"),
    "scan":     ("scan", "mgga_x_scan,mgga_c_scan", None),
    "r2scan":   ("r2scan", "mgga_x_r2scan,mgga_c_r2scan", "r2SCAN"),
    "m06l":     ("mgga_x_m06_l,mgga_c_m06_l", "mgga_x_m06_l,mgga_c_m06_l", "M06L"),
    "b97mv":    ("b97m-v", "mgga_xc_b97m_v", "B97M-V"),
    "b3lyp":    ("b3lyp", "hyb_gga_xc_b3lyp", "B3LYP/G"),
    "b3lyp5":   ("b3lyp5", "hyb_gga_xc_b3lyp5", "B3LYP"),
    "pbe0":     ("pbe0", "hyb_gga_xc_pbeh", "PBE0"),
    "tpssh":    ("hyb_mgga_xc_tpssh", "hyb_mgga_xc_tpssh", "TPSSh"),
    "m062x":    ("hyb_mgga_x_m06_2x,mgga_c_m06_2x", "hyb_mgga_x_m06_2x,mgga_c_m06_2x", "M062X"),
    "wb97x":    ("wb97x", "hyb_gga_xc_wb97x", "wB97X"),
    "wb97xv":   ("wb97x-v", "hyb_gga_xc_wb97x_v", "wB97X-V"),
    "wb97mv":   ("wb97m-v", "hyb_mgga_xc_wb97m_v", "wB97M-V"),
    "camb3lyp": ("hyb_gga_xc_cam_b3lyp", "hyb_gga_xc_cam_b3lyp", "CAM-B3LYP"),
    "hse06":    ("hyb_gga_xc_hse06", "hyb_gga_xc_hse06", None),
    "lcwpbe":   ("hyb_gga_xc_lc_wpbe", "hyb_gga_xc_lc_wpbe", None),
}
VV10 = {"wb97xv", "wb97mv", "b97mv"}
UKS_SET = ["svwn", "svwn_rpa", "svwn5", "pbe", "blyp", "revpbe", "tpss", "scan", "r2scan", "m06l", "b3lyp", "pbe0", "m062x", "wb97x",
           "wb97xv", "wb97mv", "camb3lyp", "hse06", "lcwpbe"]
ALA_SET = ["pbe", "b3lyp", "pbe0", "tpss", "r2scan", "wb97xv", "camb3lyp", "m062x"]
D4_SET = ["pbe", "b3lyp", "pbe0", "tpss", "r2scan"]
ALA_DEFAULT_GRID = ["pbe", "b3lyp", "wb97xv"]

MOL = {  # name: (xyz file name, charge, multiplicity, reference)
    "water": ("water.xyz", 0, 1, "rhf"),
    "oh": ("oh.xyz", 0, 2, "uhf"),
    "alanine": ("alanine.xyz", 0, 1, "rhf"),
}


def cases():
    """(id, molecule, xc key or 'hf', grid tag 'conv' | 'default')"""
    out = [(f"{m}_hf", m, "hf", "conv") for m in MOL]
    out += [(f"water_{k}", "water", k, "conv") for k in XC]
    out += [(f"oh_{k}", "oh", k, "conv") for k in UKS_SET]
    out += [(f"alanine_{k}", "alanine", k, "conv") for k in ALA_SET]
    return out


def default_grid_cases():
    return [(f"water_{k}_g3", "water", k, "default") for k in XC] + \
           [(f"alanine_{k}_g3", "alanine", k, "default") for k in ALA_DEFAULT_GRID]


def orca_cases():
    """(id, molecule, xc key, d4)"""
    out = [(f"water_{k}", "water", k, False) for k, v in XC.items() if v[2]]
    out += [(f"water_{k}_d4", "water", k, True) for k in D4_SET]
    out += [(f"alanine_{k}_d4", "alanine", k, True) for k in D4_SET]
    return out


def read_xyz(path):
    lines = open(path).read().splitlines()
    n = int(lines[0])
    return [(l.split()[0], tuple(float(x) for x in l.split()[1:4])) for l in lines[2:2 + n]]
