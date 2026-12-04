"""Run every DUSK case of the densities sweep (inputs/, json/, geom/ next to this file). Usage: python run_dusk.py [--fd-only]"""
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from cases import FD_RUNS, FD_STEPS, MOLS, RUN, RUNS, xyz_text

HERE = Path(__file__).resolve().parent
WT = Path(r"D:\Claude_SCF\.claude\worktrees\wf_e1fcca6e-9da-1")
CLI = WT / "build" / "win-clang-release" / "dusk_cli.exe"
COMMON = dict(basis_dir=str(WT / "data" / "basis"), conv_energy="1e-11", conv_commutator="1e-9", conv_gradient="1e-8",
              conv_density_rms="1e-10", conv_density_max="1e-9", max_iterations="300", grid="5", threads="8")


def keys(rid, field=None, density=True):
    _, mol, basis, ref, method, post, fc, dens, inv = RUN[rid]
    k = dict(xyz=str(HERE / "geom" / f"{mol}.xyz"), charge=MOLS[mol][1], multiplicity=MOLS[mol][2], basis=basis,
             reference=ref, method=method, **COMMON)
    if post:
        k.update(post=post, frozen_core=fc, density=dens if density else "none", cc_conv_energy="1e-12", cc_conv_residual="1e-11")
        if "ccsd(t)" in post:
            k["triples_invariant"] = "true" if inv else "false"
    if field is not None:
        k["field"] = ",".join(repr(x) for x in field)
    return k


def run(name, k):
    out = HERE / "json" / f"{name}.json"
    if out.exists():
        return name, "cached"
    inp = HERE / "inputs" / f"{name}.inp"
    inp.write_text("".join(f"{a} = {b}\n" for a, b in k.items()))
    p = subprocess.run([str(CLI), str(inp), f"out={out}"], capture_output=True, text=True)
    (HERE / "inputs" / f"{name}.log").write_text(p.stdout + p.stderr + f"\nexit {p.returncode}\n")
    return name, p.returncode


def main():
    for d in ("geom", "inputs", "json"):
        (HERE / d).mkdir(exist_ok=True)
    for m in MOLS:
        (HERE / "geom" / f"{m}.xyz").write_text(xyz_text(m))
    jobs = [] if "--fd-only" in sys.argv else [(r[0], keys(r[0])) for r in RUNS]
    for rid in FD_RUNS:
        for h in FD_STEPS:
            for c in range(3):
                for s in (1, -1):
                    f = [0.0, 0.0, 0.0]
                    f[c] = s * h
                    jobs.append((f"fd_{rid}_{'xyz'[c]}{'+' if s > 0 else '-'}{h:g}", keys(rid, f, density=False)))
    with ThreadPoolExecutor(3) as ex:
        for name, rc in ex.map(lambda j: run(*j), jobs):
            print(name, rc, flush=True)


if __name__ == "__main__":
    main()
