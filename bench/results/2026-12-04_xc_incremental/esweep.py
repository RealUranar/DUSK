"""Final SCF energies, main build (A) against the worktree build (B), same options, same thread count."""
import os, subprocess, sys

A = r'D:\Claude_SCF\build\win-clang-release\dusk_bench.exe'
B = r'D:\Claude_SCF\.claude\worktrees\wf_8ee3bd27-548-3\build\win-clang-release\dusk_bench.exe'
G = r'D:\Claude_SCF\.claude\worktrees\wf_8ee3bd27-548-3\bench\geom'
hdr = subprocess.run([A, '--header'], capture_output=True, text=True).stdout.strip().split(',')

cases = []
for m in ['lda', 'pbe', 'blyp', 'b3lyp', 'pbe0', 'tpss', 'r2scan', 'scan-l', 'wb97x-v']:
    cases.append(('water', 'def2-svp', m, 'ri', 'default', {}))
for m in ['pbe', 'b3lyp', 'r2scan']:
    cases.append(('water', 'def2-svp', m, 'direct', 'tight', {}))
    cases.append(('water', 'def2-svp', m, 'ri', 'default', {'BENCH_UHF': '1', 'BENCH_CHARGE': '1', 'BENCH_MULT': '2'}))
    cases.append(('alanine', 'def2-svp', m, 'ri', 'default', {}))
    cases.append(('alanine', 'def2-svp', m, 'ri', 'tight', {}))
if len(sys.argv) > 1:
    cases = cases[: int(sys.argv[1])]

def run(exe, c):
    mol, bas, m, jk, conv, env = c
    e = dict(os.environ, **env)
    aux = 'def2-universal-jkfit' if jk == 'ri' else '-'
    out = subprocess.run([exe, os.path.join(G, mol + '.xyz'), bas, m, jk, aux, '8', '3', '1', conv, '100000'],
                         capture_output=True, text=True, env=e).stdout.strip().splitlines()
    d = dict(zip(hdr, out[-1].split(',')))
    return float(d['energy']), int(d['iterations']), int(d['converged'])

worst = 0
for c in cases:
    ea, ia, ca = run(A, c)
    eb, ib, cb = run(B, c)
    worst = max(worst, abs(eb - ea))
    tag = 'uks' if c[5] else 'rks'
    print(f'{c[0]:8s} {c[2]:8s} {c[3]:6s} {c[4]:7s} {tag}  it {ia}/{ib} conv {ca}/{cb}  E_A {ea:.12f}  E_B-E_A {eb - ea:+.1e}', flush=True)
print(f'max |E_B - E_A| = {worst:.2e}')
