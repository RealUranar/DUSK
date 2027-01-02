"""Prints minima, transition states and the energy along the path: python3 barrier.py job.path.json"""
import json
import sys

r = json.load(open(sys.argv[1]))
start = r["minima"][0]


def kcal(state, kind="energy"):
    if state[kind] is None or start[kind] is None:             # task=path without +freq has no free energies
        return "-"
    return "%.1f" % (627.5095 * (state[kind] - start[kind]))


print(r["message"])
print("                E        G   (kcal/mol, relative to minimum 0)")
for k, m in enumerate(r["minima"]):
    print("minimum %2d %7s  %7s" % (k, kcal(m), kcal(m, "free_energy")))
for k, t in enumerate(r["transition_states"]):
    print("ts      %2d %7s  %7s   between %d and %d" % (k, kcal(t), kcal(t, "free_energy"), t["from"], t["to"]), end="")
    print(", %.0f cm^-1" % t["imaginary_frequency"] if t["imaginary_frequency"] is not None else "")
if r["images"]:
    print("path: " + " ".join(kcal(i) for i in r["images"]))
