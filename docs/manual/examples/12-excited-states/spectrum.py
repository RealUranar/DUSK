"""Prints the excited states of a result of dusk_cli: python3 spectrum.py job.json"""
import json
import sys

print("state     eV     nm  strength")
for k, s in enumerate(json.load(open(sys.argv[1]))["excited_states"]["states"], 1):
    print("%5d %6.2f %6.0f  %8.3f" % (k, s["energy_ev"], 1239.84 / s["energy_ev"], s["oscillator_strength"]))
