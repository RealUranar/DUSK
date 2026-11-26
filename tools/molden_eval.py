r"""Independent evaluator of Molden orbitals, written from the Molden format specification (standard library only).

    python -I tools\molden_eval.py FILE.molden POINTS REF [TOL]

POINTS: one point per line, "x y z" in bohr. REF: lines "mo point value" (0-based MO number in file order, 0-based point
number, value from another program). Prints the largest |value - reference| and exits 1 if it exceeds TOL (default 1e-8).

What is assumed, from the Molden format description (and nothing from molscf or gtoint):
  * [Atoms] AU: coordinates in bohr; [GTO]: per atom "n 0", then shells "type nprim scale" followed by nprim lines
    "exponent coefficient", ended by an empty line; the coefficients refer to normalised primitives; type s p d f g.
  * [5D] [7F] [9G]: pure (spherical) functions. Order of the components of a shell: p: x y z; d: m = 0, +1, -1, +2, -2;
    f: 0, +1, -1, +2, -2, +3, -3; g: 0 ... -4. The angular part is the REAL spherical harmonic, orthonormal on the unit
    sphere, cos(m phi) for +m and sin(m |phi|) for -m, WITHOUT the Condon-Shortley phase (so +x, +xz, +(x^2-y^2) etc.).
  * Each shell (one contracted function per Molden shell) is normalised to unit self-overlap.
  * [MO]: "Sym=", "Ene=", "Spin=", "Occup=", then one line "k coefficient" per function, k counting the functions of the
    [GTO] section in the order above (all atoms, all shells, all components).
"""
import math
import sys


def parse(path):
    sec, atoms, shells, mos = None, [], {}, []
    cur_atom, cur = None, None
    lines = open(path).read().splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i].strip()
        i += 1
        if ln.startswith("["):
            sec = ln.split("]")[0].lower() + "]"
            if sec == "[mo]":
                mos = []
            continue
        if sec == "[atoms]":
            if ln:
                t = ln.split()
                atoms.append((float(t[3]), float(t[4]), float(t[5])))  # AU: bohr
        elif sec == "[gto]":
            if not ln:
                cur_atom = None
                continue
            t = ln.split()
            if cur_atom is None:
                cur_atom = int(t[0]) - 1
                shells.setdefault(cur_atom, [])
                continue
            l = "spdfg".index(t[0].lower())
            n = int(t[1])
            prim = []
            for _ in range(n):
                e, c = lines[i].split()[:2]
                prim.append((float(e.replace("D", "E")), float(c.replace("D", "E"))))
                i += 1
            shells[cur_atom].append((l, prim))
        elif sec == "[mo]":
            if ln.lower().startswith("sym"):
                mos.append([])
            elif "=" in ln:
                continue
            elif ln:
                k, c = ln.split()
                mos[-1].append((int(k) - 1, float(c)))
    return atoms, shells, mos


def legendre(l, m, x):
    """Associated Legendre P_l^m(x), m >= 0, without the Condon-Shortley phase."""
    pmm = 1.0
    if m > 0:
        s = math.sqrt(max(0.0, (1.0 - x) * (1.0 + x)))
        f = 1.0
        for _ in range(m):
            pmm *= f * s
            f += 2.0
    if l == m:
        return pmm
    pm1 = x * (2 * m + 1) * pmm
    if l == m + 1:
        return pm1
    for ll in range(m + 2, l + 1):
        pm2 = (x * (2 * ll - 1) * pm1 - (ll + m - 1) * pmm) / (ll - m)
        pmm, pm1 = pm1, pm2
    return pm1


def real_ylm(l, m, x, y, z):
    """Orthonormal real spherical harmonic (no Condon-Shortley phase) times nothing: unit-sphere function at direction (x,y,z)."""
    r = math.sqrt(x * x + y * y + z * z)
    if r == 0.0:
        return 0.0
    ct, phi = z / r, math.atan2(y, x)
    am = abs(m)
    nrm = math.sqrt((2 * l + 1) / (4 * math.pi) * math.factorial(l - am) / math.factorial(l + am))
    if m == 0:
        return nrm * legendre(l, 0, ct)
    ang = math.cos(am * phi) if m > 0 else math.sin(am * phi)
    return math.sqrt(2.0) * nrm * legendre(l, am, ct) * ang


def order(l):
    if l == 1:
        return [1, -1, 0]  # x, y, z as m = +1, -1, 0 of the real harmonics
    return [0] + [s * k for k in range(1, l + 1) for s in (1, -1)]


def radial_norm(l, a):
    return math.sqrt(2.0 * (2.0 * a) ** (l + 1.5) / math.gamma(l + 1.5))


def shell_values(l, prim, d):
    """Radial part of the unit-normalised contracted shell at distance d (including r^l)."""
    nn = 0.0
    for ap, cp in prim:
        for aq, cq in prim:
            nn += cp * cq * radial_norm(l, ap) * radial_norm(l, aq) * math.gamma(l + 1.5) / (2.0 * (ap + aq) ** (l + 1.5))
    return sum(c * radial_norm(l, a) * math.exp(-a * d * d) for a, c in prim) * d ** l / math.sqrt(nn)


def aos(atoms, shells, p):
    out = []
    for ia, pos in enumerate(atoms):
        x, y, z = (p[k] - pos[k] for k in range(3))
        d = math.sqrt(x * x + y * y + z * z)
        for l, prim in shells.get(ia, []):
            rad = shell_values(l, prim, d)
            for m in order(l):
                # rad contains r^l; the angular function is the unit-sphere harmonic
                out.append(rad * real_ylm(l, m, x, y, z))
    return out


def main():
    f, pf, rf = sys.argv[1:4]
    tol = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-8
    atoms, shells, mos = parse(f)
    pts = [tuple(float(v) for v in ln.split()[:3]) for ln in open(pf).read().splitlines() if ln.strip()]
    cache = {}
    worst = 0.0
    n = 0
    for ln in open(rf).read().splitlines():
        if not ln.strip():
            continue
        mo, ip, val = ln.split()
        mo, ip, val = int(mo), int(ip), float(val)
        if ip not in cache:
            cache[ip] = aos(atoms, shells, pts[ip])
        ao = cache[ip]
        mine = sum(c * ao[k] for k, c in mos[mo])
        worst = max(worst, abs(mine - val))
        n += 1
    print(f"max |molden - reference| = {worst:.3e} over {n} values, {len(pts)} points, {len(mos)} MOs, {sum(len(v) for v in shells.values())} shells")
    sys.exit(0 if worst < tol and n > 0 else 1)


if __name__ == "__main__":
    main()
