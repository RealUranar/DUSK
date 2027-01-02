"""Difference of two or more results of dusk_cli in kcal/mol:  difference.py dimer.json minus water.json water.json

Files before "minus" are added, those after it subtracted. Enthalpies and free energies, and the energies of several correlated methods,
are printed if every file has them."""
import json
import sys

sign, rows = 1, []
for word in sys.argv[1:]:
    if word == "minus":
        sign = -1
        continue
    r = json.load(open(word))
    if "error" in r:
        sys.exit("%s: %s" % (word, r["error"]))
    thermo = r.get("frequencies", {}).get("thermo", {})
    row = {"energy": r["total_energy"], "enthalpy": thermo.get("h"), "free energy": thermo.get("g")}
    if "post" in r:
        row = {"hf": r["scf"]["energy"], **{name: p.get("e_total") for name, p in r["post"].items()}}
    rows.append((sign, row))
for name in rows[0][1]:
    if all(row.get(name) is not None for _, row in rows):
        print("%-12s %8.2f kcal/mol" % (name, 627.5095 * sum(sign * row[name] for sign, row in rows)))
