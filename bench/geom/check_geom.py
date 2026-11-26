"""check_geom.py <xyz>...: formula, min interatomic distance, bond-length ranges per bond type, min distance between
atoms three or more bonds apart (bonds = pairs closer than 1.25 x the sum of covalent radii)."""
import itertools
import math
import sys

R = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66}
for path in sys.argv[1:]:
    L = open(path).read().split("\n")
    n = int(L[0])
    at = [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in L[2:2 + n]]
    nb = {i: set() for i in range(n)}
    bonds = {}
    for i, j in itertools.combinations(range(n), 2):
        d = math.dist(at[i][1], at[j][1])
        if d < 1.25 * (R[at[i][0]] + R[at[j][0]]):
            nb[i].add(j), nb[j].add(i)
            bonds.setdefault("-".join(sorted((at[i][0], at[j][0]))), []).append(d)
    def gd(i, j):
        seen, front, k = {i}, {i}, 0
        while front and j not in seen and k < 3:
            front = {y for x in front for y in nb[x]} - seen
            seen |= front
            k += 1
        return j in seen
    far = [math.dist(at[i][1], at[j][1]) for i, j in itertools.combinations(range(n), 2) if not gd(i, j)]
    form = {}
    for e, _ in at: form[e] = form.get(e, 0) + 1
    print(path, n, form, "min dist all %.3f" % min(math.dist(a[1], b[1]) for a, b in itertools.combinations(at, 2)),
          "min dist >=4 bonds apart %.3f" % min(far, default=float("nan")))
    print("  bonds:", {k: "%d x %.3f..%.3f" % (len(v), min(v), max(v)) for k, v in sorted(bonds.items())})
    print("  max neighbours:", {e: max(len(nb[i]) for i in range(n) if at[i][0] == e) for e in form},
          " isolated:", [i for i in nb if not nb[i]])
