"""Median stage timers (the t_* fields of dusk_post) per case, thread count and arm of an ab_post.py raw.jsonl.

usage: python bench/stages_post.py <raw.jsonl> [threads]
Prints one markdown table per case: the timers that take at least 2 % of the wall time in either arm, median seconds.
s_* are the wall time of a stage (s_cc_amplitudes: all CCSD iterations), t_* the time of a kind of work wherever it
runs (t_tn_gemm: all dgemm calls of the tensor code); the t_* exclude nested timers, the s_* include them.
"""
import json
import statistics
import sys

recs = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
recs = [r for r in recs if r["rc"] == 0 and (len(sys.argv) < 3 or r["threads"] == int(sys.argv[2]))]
for case, nt in sorted({(r["case"], r["threads"]) for r in recs}, key=lambda k: (k[1], k[0])):
    arms = {a: [r for r in recs if r["case"] == case and r["threads"] == nt and r["arm"] == a] for a in ("A", "B")}
    med = {a: {} for a in arms}
    for a, rs in arms.items():
        for k in {k for r in rs for k in r if k[:2] in ("t_", "s_") or k == "wall"}:
            med[a][k] = statistics.median(r.get(k, 0.0) for r in rs)
    wall = max(med["A"].get("wall", 0), med["B"].get("wall", 0)) or 1
    keys = sorted({k for a in med for k, v in med[a].items() if k != "wall" and v >= 0.02 * wall},
                  key=lambda k: -max(med["A"].get(k, 0), med["B"].get(k, 0)))
    print(f"\n{case}, {nt} threads (n = {len(arms['A'])} / {len(arms['B'])})\n| stage | A s | B s |\n|---|---|---|")
    print(f"| wall | {med['A'].get('wall', 0):.2f} | {med['B'].get('wall', 0):.2f} |")
    for k in keys:
        print(f"| {k} | {med['A'].get(k, 0):.2f} | {med['B'].get(k, 0):.2f} |")
