"""Interleaved A/B(/C) of dusk_bench executables, fresh process per run, arm order rotated every round.
usage: abn.py <rounds> <threads> <out.csv> <case,...> <name=exe> ...   case = mol:basis:method
Per case and quantity: mean +- 95 % t half-width per arm, and the paired ratio first-arm / arm (geometric mean of the
per-round ratios, 95 % t-interval). 'vxc/dens' = c_vxc_assembly / c_density of the same run (the density work is
the same in every arm, so the ratio divides out most of the machine load)."""
import math, os, statistics, subprocess, sys
from pathlib import Path

G = str(Path(__file__).resolve().parents[2] / 'geom')
rounds, threads, out = int(sys.argv[1]), sys.argv[2], sys.argv[3]
cases = [tuple(c.split(':')) for c in sys.argv[4].split(',')]
arms = [a.split('=', 1) for a in sys.argv[5:]]
hdr = subprocess.run([arms[0][1], '--header'], capture_output=True, text=True).stdout.strip().split(',')
keys = ['energy', 'iterations', 'wall_run', 'i_xc', 'c_density', 'c_vxc_assembly', 'c_libxc', 'c_ao_values']
T = {1: 12.71, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365, 8: 2.306, 9: 2.262, 10: 2.228, 11: 2.201}

rows = []
with open(out, 'w') as f:
    f.write('round,case,arm,' + ','.join(keys) + '\n')
    for r in range(rounds):
        order = arms[r % len(arms):] + arms[:r % len(arms)]
        if (r // len(arms)) % 2: order = order[::-1]
        for c in cases:
            for name, exe in order:
                o = subprocess.run([exe, os.path.join(G, c[0] + '.xyz'), c[1], c[2], 'ri', 'def2-universal-jkfit', threads, '3', '1',
                                    'default', '100000'], capture_output=True, text=True).stdout.strip().splitlines()
                d = dict(zip(hdr, o[-1].split(',')))
                d['vxc/dens'] = str(float(d['c_vxc_assembly']) / float(d['c_density']))
                f.write(f'{r},{":".join(c)},{name},' + ','.join(d[k] for k in keys) + '\n')
                f.flush()
                rows.append((r, ':'.join(c), name, d))

def ci(xs):
    m = statistics.mean(xs)
    return m, (T.get(len(xs) - 1, 2.0) * statistics.stdev(xs) / math.sqrt(len(xs)) if len(xs) > 1 else float('nan'))

for c in dict.fromkeys(x[1] for x in rows):
    print(c, f'(n = {rounds} per arm)')
    for k in ['wall_run', 'i_xc', 'c_density', 'c_vxc_assembly', 'vxc/dens']:
        vals = {n: [float(x[3][k]) for x in sorted(rows) if x[1] == c and x[2] == n] for n, _ in arms}
        s = f'  {k:15s}'
        for n, _ in arms:
            m, h = ci(vals[n]); s += f'  {n} {m:8.3f} +- {h:6.3f}'
        a0 = arms[0][0]
        for n, _ in arms[1:]:
            m, h = ci([math.log(x / y) for x, y in zip(vals[a0], vals[n])])
            s += f'  {a0}/{n} {math.exp(m):.3f} [{math.exp(m - h):.3f}, {math.exp(m + h):.3f}]'
        print(s)
    for n, _ in arms:
        es = sorted({x[3]['energy'] for x in rows if x[1] == c and x[2] == n})
        its = sorted({x[3]['iterations'] for x in rows if x[1] == c and x[2] == n})
        print(f'  {n}: energies {es} iterations {its}')
