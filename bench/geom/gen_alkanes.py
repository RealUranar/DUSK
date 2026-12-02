"""All-trans n-alkanes C_nH_(2n+2) for the local-correlation size series (issue #10).

Idealised geometry, not optimised: r(CC) 1.53 A, r(CH) 1.09 A, CCC 111.0 deg, HCH 107.0 deg; carbons zigzag in the
xy plane, every CH2 hydrogen pair symmetric above and below it; a terminal CH3 has one hydrogen in the plane where the
next carbon of the zigzag would be. Usage: python gen_alkanes.py <out dir> <n_min> <n_max>
"""
import math
import os
import sys

RCC, RCH, CCC, HCH = 1.53, 1.09, 111.0, 107.0


def norm(v):
    r = math.sqrt(sum(x * x for x in v))
    return [x / r for x in v]


def carbon(k):
    half = math.radians(CCC) / 2
    return [k * RCC * math.sin(half), (k % 2) * RCC * math.cos(half), 0.0]


def alkane(n):
    c = [carbon(k) for k in range(n)]
    atoms = [("C", p) for p in c]
    for k in range(n):
        nb = [carbon(k - 1), carbon(k + 1)]  # zigzag neighbours (a virtual one at a chain end)
        u = norm([2 * c[k][d] - nb[0][d] - nb[1][d] for d in range(3)])  # in-plane, away from both neighbours
        a = math.radians(HCH) / 2
        for s in (1, -1):
            atoms.append(("H", [c[k][d] + RCH * (math.cos(a) * u[d] + (s * math.sin(a) if d == 2 else 0.0)) for d in range(3)]))
        for end in ([k - 1] if k == 0 else []) + ([k + 1] if k == n - 1 else []):
            v = norm([carbon(end)[d] - c[k][d] for d in range(3)])
            atoms.append(("H", [c[k][d] + RCH * v[d] for d in range(3)]))
    return atoms


def main():
    out, lo, hi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    for n in range(lo, hi + 1):
        atoms = alkane(n)
        with open(os.path.join(out, "alkane_c%d.xyz" % n), "w") as f:
            f.write("%d\n" % len(atoms))
            f.write("n-C%dH%d all-trans, idealised (bench/geom/gen_alkanes.py)\n" % (n, 2 * n + 2))
            for s, p in atoms:
                f.write("%-2s %16.10f %16.10f %16.10f\n" % (s, p[0], p[1], p[2]))


if __name__ == "__main__":
    main()
