#!/usr/bin/env python3
"""Draws the pictures of the manual (docs/manual/pictures/*.svg) from the files and results of its examples.

    python3 tools/check_manual.py --bin build/release --lib build/release/tests/libdusk_py.so --keep /tmp/manual
    python3 tools/manual_pictures.py /tmp/manual

Standard library only. The pictures are checked in; draw them again when an example changes.
"""
import json
import math
import os
import sys

import molden_eval

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "docs", "manual", "pictures")
# element: covalent radius (angstrom), colour
ELEMENTS = {"H": (0.31, "#f4f4f4"), "C": (0.76, "#6b6b6b"), "N": (0.71, "#4a6fe3"), "O": (0.66, "#e0483e"), "Cl": (1.02, "#4fbf4f"), "Mo": (1.54, "#54b5b5"),
            "Ag": (1.45, "#b8b8c8"), "I": (1.39, "#8a3fa8")}
FONT = 'font-family="Helvetica, Arial, sans-serif" fill="#222"'


def read_xyz(path, frame=0):
    lines = open(path).read().splitlines()
    n = int(lines[0])
    at = frame * (n + 2) if frame >= 0 else len(lines) - n - 2
    return [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in lines[at + 2:at + 2 + n]]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def axes(points):
    """The principal axes of the points, the longest first (Jacobi)."""
    A = [[sum(p[i] * p[j] for p in points) for j in range(3)] for i in range(3)]
    V = [[float(i == j) for j in range(3)] for i in range(3)]
    for _ in range(50):
        for p, q in ((0, 1), (0, 2), (1, 2)):
            if abs(A[p][q]) < 1e-12:
                continue
            t = 0.5 * math.atan2(2 * A[p][q], A[q][q] - A[p][p])
            c, s = math.cos(t), math.sin(t)
            for M in (A, V):
                for k in range(3):
                    M[k][p], M[k][q] = c * M[k][p] - s * M[k][q], s * M[k][p] + c * M[k][q]
            for k in range(3):
                A[p][k], A[q][k] = c * A[p][k] - s * A[q][k], s * A[p][k] + c * A[q][k]
    return [[V[k][i] for k in range(3)] for i in sorted(range(3), key=lambda i: -A[i][i])]


def view(points):
    """Axes for the eye: flat on the page, the first atom on the left of the second, the third above it."""
    x, y, _ = axes(points)
    if dot(points[0], x) > dot(points[1 % len(points)], x):
        x = [-c for c in x]
    if dot(points[2 % len(points)], y) < dot(points[1 % len(points)], y):
        y = [-c for c in y]
    return [x, y, [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]]]


def molecule(atoms, x0, y0, width, height, scale, turn=(15, -20), numbers=False, partial=False, contacts=(), frame=None):
    """Balls and sticks in the middle of a box; partial: bonds that are half formed are dashed; contacts: pairs of atoms with a thin dashed line."""
    mid = [sum(a[1][k] for a in atoms) / len(atoms) for k in range(3)]
    points = [[a[1][k] - mid[k] for k in range(3)] for a in atoms]
    frame = frame or view(points)
    ax, ay = (math.radians(t) for t in turn)
    place = []
    for p in points:
        x, y, z = (dot(p, f) for f in frame)
        x, z = x * math.cos(ay) + z * math.sin(ay), -x * math.sin(ay) + z * math.cos(ay)
        y, z = y * math.cos(ax) - z * math.sin(ax), y * math.sin(ax) + z * math.cos(ax)
        place.append((x0 + width / 2 + scale * x, y0 + height / 2 - scale * y, z))
    things = []
    for i, (el, p) in enumerate(atoms):
        r, colour = ELEMENTS[el]
        x, y, z = place[i]
        radius = scale * (0.20 + 0.25 * r)
        ball = '<circle cx="%.1f" cy="%.1f" r="%.1f" fill="%s" stroke="#333" stroke-width="1"/>' % (x, y, radius, colour)
        ball += '<circle cx="%.1f" cy="%.1f" r="%.1f" fill="#fff" opacity="0.45"/>' % (x - 0.3 * radius, y - 0.3 * radius, 0.3 * radius)
        if numbers:
            ball += '<text x="%.1f" y="%.1f" font-size="12" text-anchor="middle" %s>%d</text>' % (x, y + 4, FONT, i + 1)
        things.append((z, ball))
        for j in range(i):
            d, s = math.dist(p, atoms[j][1]), r + ELEMENTS[atoms[j][0]][0]
            if d < (1.55 if partial else 1.25) * s and not (el == atoms[j][0] == "H"):
                dash = ' stroke-dasharray="5,4"' if d > 1.2 * s else ""
                things.append((min(z, place[j][2]) - 0.01, '<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#8c8c8c" stroke-width="%.1f"%s/>'
                               % (x, y, place[j][0], place[j][1], 0.14 * scale, dash)))
    for i, j in contacts:
        things.append((-99, '<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="#8c8c8c" stroke-width="2" stroke-dasharray="5,5"/>' % (*place[i][:2], *place[j][:2])))
    return "\n".join(t for _, t in sorted(things, key=lambda t: t[0]))


def text(x, y, s, size=14, anchor="middle", more=""):
    return '<text x="%.1f" y="%.1f" font-size="%d" text-anchor="%s" %s %s>%s</text>' % (x, y, size, anchor, FONT, more, s)


def plot(x0, y0, width, height, curves, xlabel, ylabel, xticks, yticks, sticks=False):
    """Curves [(x values, y values, colour, name or None)] in a box with two axes."""
    left, bottom, top = x0 + 55, y0 + height - 45, y0 + 15
    right = x0 + width - 15
    X = lambda v: left + (v - xticks[0]) / (xticks[-1] - xticks[0]) * (right - left)
    Y = lambda v: bottom - (v - yticks[0]) / (yticks[-1] - yticks[0]) * (bottom - top)
    s = ['<path d="M%.1f %.1f V%.1f H%.1f" fill="none" stroke="#333" stroke-width="1.5"/>' % (left, top, bottom, right)]
    for v in xticks:
        s.append('<path d="M%.1f %.1f v5" stroke="#333"/>' % (X(v), bottom) + text(X(v), bottom + 19, "%g" % v, 12))
    for v in yticks:
        s.append('<path d="M%.1f %.1f h-5" stroke="#333"/><path d="M%.1f %.1f H%.1f" stroke="#ddd"/>' % (left, Y(v), left, Y(v), right) + text(left - 9, Y(v) + 4, "%g" % v, 12, "end"))
    s.append(text((left + right) / 2, bottom + 38, xlabel, 13))
    s.append(text(x0 + 16, (top + bottom) / 2, ylabel, 13, more='transform="rotate(-90 %.1f %.1f)"' % (x0 + 16, (top + bottom) / 2)))
    for k, (xs, ys, colour, name) in enumerate(curves):
        if sticks:
            s += ['<path d="M%.1f %.1f V%.1f" stroke="%s" stroke-width="3"/>' % (X(a), Y(0), Y(b), colour) for a, b in zip(xs, ys)]
        else:
            s.append('<polyline points="%s" fill="none" stroke="%s" stroke-width="2"/>' % (" ".join("%.1f,%.1f" % (X(a), Y(b)) for a, b in zip(xs, ys)), colour))
            s += ['<circle cx="%.1f" cy="%.1f" r="3.5" fill="%s"/>' % (X(a), Y(b), colour) for a, b in zip(xs, ys)] if len(xs) < 50 else []
        if name:
            s.append('<path d="M%.1f %.1f h22" stroke="%s" stroke-width="3"/>' % (right - 130, top + 8 + 18 * k, colour) + text(right - 102, top + 12 + 18 * k, name, 12, "start"))
    return "\n".join(s)


def contours(f, x0, y0, width, height, scale, values, step=6):
    """Lines of equal f(x, y) in angstrom, the origin in the middle of the box: marching squares, blue above and orange below zero."""
    nx, ny = width // step, height // step
    at = [[f((i * step - width / 2) / scale, (height / 2 - j * step) / scale) for i in range(nx + 1)] for j in range(ny + 1)]
    s = []
    for v in values:
        path = ""
        for j in range(ny):
            for i in range(nx):
                corner = [(i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1)]
                cut = []
                for (a, b), (c, d) in zip(corner, corner[1:] + corner[:1]):
                    p, q = at[b][a] - v, at[d][c] - v
                    if (p > 0) != (q > 0):
                        w = p / (p - q)
                        cut.append((x0 + step * (a + w * (c - a)), y0 + step * (b + w * (d - b))))
                for (a, b), (c, d) in zip(cut[::2], cut[1::2]):
                    path += "M%.1f %.1fL%.1f %.1f" % (a, b, c, d)
        s.append('<path d="%s" fill="none" stroke="%s" stroke-width="1.5"/>' % (path, "#2b6cb0" if v > 0 else "#d9822b"))
    return "\n".join(s)


def levels(x0, y0, width, height, states):
    """Energy levels [(name, kcal/mol, is it a transition state)] joined by lines."""
    low, high, step = min(s[1] for s in states), max(s[1] for s in states), width / len(states)
    Y = lambda e: y0 + 40 + (high - e) / (high - low) * (height - 90)
    s = []
    for k, (name, e, top) in enumerate(states):
        x = x0 + step * (k + 0.5)
        s.append('<path d="M%.1f %.1f h%.1f" stroke="%s" stroke-width="4"/>' % (x - 0.28 * step, Y(e), 0.56 * step, "#d9822b" if top else "#2b6cb0"))
        if k:
            s.append('<path d="M%.1f %.1f L%.1f %.1f" stroke="#999" stroke-dasharray="4,4"/>' % (x - 0.72 * step, Y(states[k - 1][1]), x - 0.28 * step, Y(e)))
        s.append(text(x, Y(e) + (-22 if top else 18), name, 12) + text(x, Y(e) + (-8 if top else 33), "%.1f" % e, 12))
    return "\n".join(s)


def save(name, width, height, *parts):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name + ".svg"), "w", newline="\n") as f:
        f.write('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 %d %d" width="%d" height="%d">\n<rect width="100%%" height="100%%" rx="8" fill="#fff"/>\n%s\n</svg>\n'
                % (width, height, width, height, "\n".join(parts)))


def kcal(energies, zero=None):
    zero = min(energies) if zero is None else zero
    return [627.5095 * (e - zero) for e in energies]


def main(run):
    at = lambda *p: os.path.join(run, *p)
    result = lambda *p: json.load(open(at(*p)))

    p = "02-choosing-a-method"
    save("dimer", 300, 150, molecule(read_xyz(at(p, "dimer.xyz")), 0, 0, 300, 150, 48, contacts=[(2, 3)]))

    p = "03-dft-and-hartree-fock"
    wet = molecule(read_xyz(at(p, "zwitterion.opt.xyz")), 0, 0, 220, 170, 40)
    dry = molecule(read_xyz(at(p, "gas.xyz")), 240, 0, 220, 170, 40)
    save("glycine", 460, 200, wet, dry, text(110, 188, "optimised in water"), text(350, 188, "optimised in the gas"))

    p = "04-radicals-and-metals"
    save("mocl6", 220, 180, molecule(read_xyz(at(p, "mocl6.xyz")), 0, 0, 220, 180, 32, (25, -30), frame=[[1, 0, 0], [0, 0, 1], [0, -1, 0]]))

    p = "05-geometry-optimisation"
    start = molecule(read_xyz(at(p, "ethanol.xyz")), 0, 0, 220, 170, 42)
    end = molecule(read_xyz(at(p, "final.xyz")), 250, 0, 220, 170, 42)
    save("ethanol", 470, 200, start, end, text(110, 188, "drawn by hand"), text(360, 188, "optimised"), text(235, 92, "&#8594;", 26))

    p = "07-scans"
    curve = lambda file: (result(p, file)["scan"]["values"], kcal(result(p, file)["scan"]["energies"]))
    save("h2o2-scan", 660, 260, molecule(read_xyz(at(p, "h2o2.xyz")), 0, 20, 200, 200, 55, numbers=True),
         plot(200, 0, 460, 260, [(*curve("job.json"), "#2b6cb0", None)], "dihedral H-O-O-H (degrees)", "energy (kcal/mol)", range(0, 181, 30), range(0, 11, 2)))
    save("biphenyl-scan", 720, 260, molecule(read_xyz(at(p, "biphenyl.xyz")), 0, 30, 270, 200, 21, (50, -15)),
         plot(260, 0, 460, 260, [(*curve("relaxed.json"), "#2b6cb0", "relaxed"), (*curve("rigid.json"), "#d9822b", "rigid")], "angle between the rings (degrees)", "energy (kcal/mol)", range(0, 91, 15), range(0, 5)))

    p = "08-reaction-paths"
    parts = []
    for k, (file, name) in enumerate((("start.xyz", "vinyl alcohol"), ("job.ts.xyz", "transition state"), ("end.xyz", "acetaldehyde"))):
        parts += [molecule(read_xyz(at(p, file)), 210 * k, 0, 200, 160, 42, partial=k == 1), text(210 * k + 100, 178, name)]
    save("path-structures", 620, 190, *parts)
    images = result(p, "job.path.json")["images"]
    ys = kcal([i["energy"] for i in images], images[0]["energy"])
    save("path-energy", 460, 260, plot(0, 0, 460, 260, [([0.529177 * i["s"] for i in images], ys, "#2b6cb0", None)], "way along the path (angstrom)", "energy (kcal/mol)", range(0, 5), range(-20, 61, 20)))

    p = "09-transition-states"
    r = result(p, "job.path.json")
    parts = []
    for k, (state, name) in enumerate(((r["minima"][0], "HCN"), (r["transition_states"][0], "transition state"), (r["minima"][1], "HNC"))):
        parts += [molecule(list(zip(r["atoms"], state["geometry"])), 190 * k, 0, 180, 130, 42, (0, 0), partial=k == 1, frame=[[1, 0, 0], [0, 1, 0], [0, 0, 1]]), text(190 * k + 90, 148, name)]
    save("hcn", 560, 160, *parts)
    r = result(p, "explore.json")["exploration"]
    minima, saddles = r["minima"], r["transition_states"]
    zero = minima[0]["energy"]
    low = lambda *ends: min((s for s in saddles if (s["from"], s["to"])[:len(ends)] == ends), key=lambda s: s["energy"])  # the numbers differ from run to run
    there, apart = low(0, 1), low(1)
    turn = min((s for s in saddles if s["from"] == 0 and s["to"] > 1), key=lambda s: s["energy"])
    way = [("H2 + CO", minima[apart["to"]], 0), ("ts 1", apart, 1), ("formaldehyde", minima[1], 0), ("ts 0", there, 1), ("hydroxycarbene", minima[0], 0),
           ("O-H turned", turn, 1), ("its conformer", minima[turn["to"]], 0)]
    save("explore", 720, 300, levels(0, 0, 720, 300, [(name, kcal([state["energy"]], zero)[0], top) for name, state, top in way]))

    p = "11-casci-and-full-ci"
    axis = [[0, 0, 1], [1, 0, 0], [0, 1, 0]]
    save("ethylene", 460, 190, *[molecule(read_xyz(at(p, f + ".xyz")), 230 * k, 0, 230, 160, 42, (25, 25), frame=axis) + text(230 * k + 115, 178, f) for k, f in enumerate(("flat", "twisted"))])

    p = "12-excited-states"
    curves = []
    for file, colour, name in (("job.json", "#2b6cb0", "TDA"), ("rpa.json", "#d9822b", "full TDDFT")):
        states = [(s["energy_ev"], s["oscillator_strength"]) for s in result(p, file)["excited_states"]["states"]]
        xs = [3 + 0.05 * k for k in range(101)]
        curves.append((xs, [sum(f * math.exp(-4 * math.log(2) * ((x - e) / 0.4) ** 2) for e, f in states) for x in xs], colour, name))
    save("acrolein", 720, 260, molecule(read_xyz(at(p, "acrolein.xyz")), 0, 30, 260, 180, 40),
         plot(250, 0, 470, 260, curves, "energy (eV)", "absorption", range(3, 9), [0, 0.2, 0.4, 0.6, 0.8]))

    p = "13-force-field-and-outside-forces"
    parts = []
    for k, (file, name, turn) in enumerate((("drawing.xyz", "the drawing", (20, -20)), ("good.xyz", "with UFF first", (20, -20)), ("bad.xyz", "without", (20, -20)))):
        parts += [molecule(read_xyz(at(p, file)), 230 * k, 0, 220, 170, 34, turn), text(230 * k + 110, 188, name)]
    save("propanol", 680, 200, *parts)

    p = "14-densities-and-orbitals"
    atoms = read_xyz(at(p, "formamide.xyz"))
    mid = [sum(a[1][k] for a in atoms) / len(atoms) for k in range(3)]
    nuclei, shells, orbitals = molden_eval.parse(at(p, "orbitals.molden"))
    parts = []
    for k, name in enumerate(("HOMO", "LUMO")):
        mo = sum({"H": 1, "C": 6, "N": 7, "O": 8}[a[0]] for a in atoms) // 2 - 1 + k

        def value(x, y):
            ao = molden_eval.aos(nuclei, shells, [(x + mid[0]) / 0.529177, (y + mid[1]) / 0.529177, 0.8])
            return sum(c * ao[i] for i, c in orbitals[mo])

        parts += [contours(value, 300 * k, 0, 300, 240, 50, (-0.15, -0.1, -0.05, 0.05, 0.1, 0.15)),
                  molecule(atoms, 300 * k, 0, 300, 240, 50, (0, 0), frame=[[1, 0, 0], [0, 1, 0], [0, 0, 1]]), text(300 * k + 150, 258, name)]
    save("formamide", 600, 270, *parts)


if __name__ == "__main__":
    main(sys.argv[1])
