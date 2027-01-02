"""Difference of two or more results of dusk_cli in kcal/mol:  difference.py dimer.json minus water.json water.json

Files before "minus" are added, those after it subtracted. Enthalpies and free energies are printed if every file has them."""
import json
import sys

sign, rows = 1, []
for word in sys.argv[1:]:
    if word == "minus":
        sign = -1
        continue
    r = json.load(open(word))
    thermo = r.get("frequencies", {}).get("thermo", {})
    rows.append((sign, r["total_energy"], thermo.get("h"), thermo.get("g")))
for column, name in enumerate(("energy", "enthalpy", "free energy"), 1):
    if all(row[column] is not None for row in rows):
        print("%-12s %8.2f kcal/mol" % (name, 627.5095 * sum(row[0] * row[column] for row in rows)))
