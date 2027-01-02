"""Prints the charges of the atoms: python3 charges.py job.json"""
import json
import sys

r = json.load(open(sys.argv[1]))
rows = {"mulliken": r["scf"]["mulliken_charges"], "eeq": r.get("eeq_charges")}
rows = {name: q for name, q in rows.items() if q}
print("atom   Z" + "".join("%10s" % name for name in rows))
for i, z in enumerate(r["atomic_numbers"]):
    print("%4d %3d" % (i + 1, z) + "".join("%10.2f" % q[i] for q in rows.values()))
