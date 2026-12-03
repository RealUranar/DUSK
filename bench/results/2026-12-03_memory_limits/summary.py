# Table for memlimit.sbatch / memlimit2.sbatch:  python summary.py runs-<job>.txt
# Lines: <part> <case> <arm> <round> <driver output>; dusk_post prints key=value, dusk_bench a CSV line.
# Wall: dusk_post "wall" (the post-HF call), dusk_bench "wall_run" (the SCF). Every ratio is paired by round, with the
# half-width of its 95 % t-interval and n; an interval that contains 1 is no difference.
import re, statistics, sys

T95 = [0, 12.71, 4.30, 3.18, 2.78, 2.57, 2.45, 2.36, 2.31, 2.26, 2.23, 2.20, 2.18]
CSV = ("xyz,basis,method,jk,aux,threads,grid,rep,nbf,naux,npts,converged,iterations,energy,enuc,wall_total,wall_run").split(",")


def ci(xs):
    m = statistics.fmean(xs)
    return m, (T95[len(xs) - 1] * statistics.stdev(xs) / len(xs) ** 0.5 if len(xs) > 1 else float("nan"))


def parse(rest):
    if "wall=" in rest:  # dusk_post
        kv = dict(re.findall(r"(\w+)=(\S+)", rest))
        energy = " ".join(kv.get(k, "") for k in ("e_ss", "e_os", "e_ccsd", "e_t", "dsum"))
        return float(kv["wall"]), float(kv.get("peak_mb", "nan")), energy
    f = rest.split(",")
    if len(f) < len(CSV):
        raise ValueError
    peak = f[-2]
    return float(f[CSV.index("wall_run")]), float(peak), f[CSV.index("energy")]


runs, failed = {}, []
for line in open(sys.argv[1]):
    p = line.split(None, 4)
    if len(p) < 5 or p[0] not in ("ab", "disk"):
        if line.startswith("LEFTOVER"):
            failed.append(line.strip())
        continue
    part, case, arm, rnd, rest = p
    try:
        runs.setdefault((part, case), {}).setdefault(arm, {})[int(rnd)] = parse(rest)
    except (ValueError, KeyError):
        failed.append(line.strip()[:160])

print(f"failed or unreadable lines: {len(failed)}")
for f in failed:
    print("  ", f)

ref = {"ri_sucrose": "core", "stored_sucrose": "memory", "mp2_alanine": "memory", "ccsdtd_butane": "memory"}
for (part, case), arms in sorted(runs.items()):
    base = "A" if part == "ab" else ref.get(case)
    print(f"\n{part} {case}  (reference arm {base})")
    print("  arm | n | wall s (mean +- 95 %) | ratio to reference (paired) | peak MB | energies equal to reference")
    for arm, rr in sorted(arms.items(), key=lambda a: a[0] != base):
        walls = [w for w, _, _ in rr.values()]
        m, h = ci(walls)
        peak = max(pk for _, pk, _ in rr.values())
        if arm == base or base not in arms:
            print(f"  {arm} | {len(walls)} | {m:.2f} +- {h:.2f} | - | {peak:.0f} | -")
            continue
        common = sorted(set(rr) & set(arms[base]))
        ratios = [rr[k][0] / arms[base][k][0] for k in common]
        rm, rh = ci(ratios) if ratios else (float("nan"), float("nan"))
        same = all(rr[k][2] == arms[base][k][2] for k in common)
        print(f"  {arm} | {len(walls)} | {m:.2f} +- {h:.2f} | {rm:.3f} +- {rh:.3f} (n {len(ratios)}) | {peak:.0f} | {'yes' if same else 'NO'}")
