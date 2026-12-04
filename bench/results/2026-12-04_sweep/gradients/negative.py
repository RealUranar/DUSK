"""Unsupported gradients must be refused (exit 2, an error, no gradient). Writes neg/<name>.json and prints a table."""
import json
import subprocess
from pathlib import Path

from run_dusk import EXE, HERE, TREE

BASE = [f"xyz={HERE / 'geom/water.xyz'}", "units=bohr", "basis=def2-svp", f"basis_dir={(TREE / 'data/basis').as_posix()}",
        "gradient=true", "threads=4"]
CASES = {
    "field": ["field=0,0,0.01"],
    "point_charges": ["point_charges=0.5,3,3,3"],
    "rohf": ["xyz=" + str(HERE / "geom/ch3.xyz"), "multiplicity=2", "reference=rohf"],
    "vv10": ["method=wb97x-v", "grid=3"],
    "not_converged": ["max_iterations=2"],
    "zero_field": ["field=0,0,0"],  # strength zero: docs only refuse a non-zero strength, so a gradient is allowed
}
(HERE / "neg").mkdir(exist_ok=True)
for name, extra in CASES.items():
    args = [a for a in BASE if not (a.startswith("xyz=") and any(e.startswith("xyz=") for e in extra))] + extra
    out = HERE / "neg" / f"{name}.json"
    r = subprocess.run([str(EXE), *args, f"out={out}"], capture_output=True, text=True)
    d = json.loads(out.read_text()) if out.exists() and out.stat().st_size else {}
    print(f"{name:15s} exit={r.returncode} gradient={'gradient' in d} error={d.get('error', r.stderr.strip())[:150]!r}")
