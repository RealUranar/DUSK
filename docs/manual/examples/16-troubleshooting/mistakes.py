"""Runs dusk_cli with common mistakes and prints its answers."""
import subprocess

MISTAKES = """
metod=b3lyp
method=b3lyb
basis=def2-tvzp
charge=1
multiplicity=3
solvent_name=wasser
method=wb97x-v dispersion=d4
td_roots=10
post=mp2 aux_basis=def2-universal-jkfit
post=ccsd method=pbe
post=df-mp2
method=b2plyp task=opt
jk=cosx task=opt
solvent_name=water task=freq freq_method=analytic
max_iterations=2
task=opt opt_max_steps=2
task=freq
"""
for mistake in MISTAKES.split("\n")[1:-1]:
    keys = mistake.split()
    if not mistake.startswith("basis"):
        keys.append("basis=def2-svp")
    r = subprocess.run(["dusk_cli", "xyz=water.xyz", "out=mistake.json"] + keys, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(mistake + "\n    " + r.stdout.strip().split("\n")[-1].replace("dusk_cli: error: ", "")[:150])
