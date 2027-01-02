"""The same binding energy with several methods and basis sets."""
import json
import subprocess

settings = [
    ("b3lyp", "d4", "def2-svp"), ("b3lyp", "d4", "def2-tzvp"), ("b3lyp", "d4", "def2-qzvppd"), None,
    ("b3lyp", "none", "def2-tzvp"), ("pbe", "d4", "def2-tzvp"), ("r2scan", "d4", "def2-tzvp"), ("pbe0", "d4", "def2-tzvp"),
    ("wb97x-v", "none", "def2-tzvp"), ("hf", "none", "def2-tzvp")]


def energy(structure, method, dispersion, basis):
    subprocess.run(["dusk_cli", "xyz=" + structure, "method=" + method, "dispersion=" + dispersion, "basis=" + basis,
                    "aux_basis=def2-universal-jkfit", "out=x.json"], check=True, capture_output=True)
    return json.load(open("x.json"))["total_energy"]


for s in settings:
    if s:
        print("%-8s %-5s %-12s %6.1f kcal/mol" % (*s, 627.5095 * (energy("dimer.xyz", *s) - 2 * energy("water.xyz", *s))))
    else:
        print()
