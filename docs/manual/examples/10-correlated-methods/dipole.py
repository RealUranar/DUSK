"""Prints the dipole moment of every correlated method in debye: python3 dipole.py dipole.json"""
import json
import math
import sys

post = json.load(open(sys.argv[1]))["post"]
print({name: round(2.541746 * math.hypot(*p["densities"]["relaxed"]["dipole"]), 2) for name, p in post.items()})
