"""Prints the energies of a scan in kcal/mol, relative to the lowest one: python3 scan.py job.json"""
import json
import sys

scan = json.load(open(sys.argv[1]))["scan"]
lowest = min(scan["energies"])
for value, energy in zip(scan["values"], scan["energies"]):
    kcal = 627.5095 * (energy - lowest)
    print("%8.2f %8.2f  %s" % (value, kcal, "*" * round(4 * kcal)))
