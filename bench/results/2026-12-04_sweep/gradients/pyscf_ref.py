"""pyscf 2.15.1 reference energies and analytic gradients for the cases of cases.py.
Run on the cluster head node: nice python -I pyscf_ref.py <case id or all> ; writes ref/<id>.json."""
import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cases  # noqa: E402


def gbs(name, sym):
    """One element of DUSK's Gaussian94 basis file as pyscf's list format (same parser as tools/gen_pyscf_orca_refs.py)."""
    lines = (HERE / "basis" / f"{name}.gbs").read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if s.split()[1:] == ["0"] and s.split()[0].lower() == sym.lower()) + 1
    out = []
    while not lines[i].startswith("****"):
        t, n = lines[i].split()[:2]
        out.append(["SPDFGHI".index(t.upper())] + [[float(x.replace("D", "E")) for x in lines[i + 1 + k].split()] for k in range(int(n))])
        i += 1 + int(n)
    return out


def run(c):
    from pyscf import dft, gto, lib, scf
    lib.num_threads(4)
    lines = (HERE / "geom" / f"{c['mol']}.xyz").read_text().splitlines()
    atoms = [(t[0], tuple(map(float, t[1:4]))) for t in (s.split() for s in lines[2:2 + int(lines[0])])]
    syms = sorted({s for s, _ in atoms})
    mol = gto.M(atom=atoms, unit="Bohr", basis={s: gbs(c["basis"], s) for s in syms}, spin=c["mult"] - 1,
                ecp={s: "def2-svp" for s in syms if gto.charge(s) > 36}, cart=False, verbose=0)
    if c["method"] == "hf":
        mf = {"rhf": scf.RHF, "uhf": scf.UHF}[c["ref"]](mol)
    else:
        mf = {"rhf": dft.RKS, "uhf": dft.UKS}[c["ref"]](mol)
        mf.xc = cases.XC.get(c["method"], c["method"]).upper()
        mf.grids.atom_grid, mf.grids.prune, mf.small_rho_cutoff = tuple(c["pgrid"]), None, 0
    if c["ri"]:
        mf = mf.density_fit(auxbasis={s: gbs("def2-universal-jkfit", s) for s in syms})
    mf.conv_tol, mf.conv_tol_grad, mf.direct_scf_tol, mf.max_cycle = 1e-12, 1e-9, 1e-14, 300
    t0 = time.time()
    e = mf.kernel()
    notes = []
    if c["ref"] == "uhf":  # follow internal instabilities to the lowest UHF solution (DUSK may find a lower one than minao)
        for _ in range(4):
            mo, _, stable, _ = mf.stability(return_status=True)
            if stable:
                break
            notes.append(f"unstable at {mf.e_tot:.10f}")
            e = mf.kernel(mf.make_rdm1(mo, mf.mo_occ))
    if not mf.converged:  # second-order solver from the last orbitals
        notes.append("newton")
        mf = mf.newton()
        e = mf.kernel(mf.mo_coeff, mf.mo_occ)
    out = {"id": c["id"], "converged": bool(mf.converged), "energy": float(e), "notes": notes}
    if c["ref"] == "uhf":
        out["s_squared"] = float(mf.spin_square()[0])
    # an unconverged run still gets its gradient, with the remaining orbital gradient norm (compare.py flags it)
    out["orbital_gradient_norm"] = float(np.linalg.norm(mf.get_grad(mf.mo_coeff, mf.mo_occ)))
    g = mf.nuc_grad_method()
    if c["method"] != "hf":
        g.grid_response = bool(c["gr"])
    out["gradient"] = g.kernel().tolist()
    out["grid_response"] = c["gr"] if c["method"] != "hf" else None
    out["pyscf_grid"] = list(c["pgrid"]) if c["method"] != "hf" else None
    out["seconds"] = time.time() - t0
    return out


if __name__ == "__main__":
    import pyscf
    which = sys.argv[1]
    (HERE / "ref").mkdir(exist_ok=True)
    for c in cases.CASES:
        if not c["pyscf"] or (which != "all" and c["id"] != which):
            continue
        try:
            r = run(c)
        except Exception as ex:  # a failure is a result: written, not hidden
            r = {"id": c["id"], "error": repr(ex)}
        r["pyscf"] = pyscf.__version__
        (HERE / "ref" / f"{c['id']}.json").write_text(json.dumps(r, indent=1))
        print(c["id"], r.get("energy"), r.get("error", ""), flush=True)
