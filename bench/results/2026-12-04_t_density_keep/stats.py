import re, sys, statistics as st
T95 = {2: 12.706, 3: 4.303, 4: 3.182, 5: 2.776, 6: 2.571, 7: 2.447}
for path in sys.argv[1:]:
    raw = open(path, 'rb').read()
    text = raw.decode('utf-16') if raw[:2] in (b'\xff\xfe', b'\xfe\xff') else raw.decode('utf-8', 'ignore').replace('\x00', '')
    runs = {}
    for line in text.splitlines():
        m = re.match(r'(dusk_post_\w+) run=(\d+) (.*)', line.strip())
        if not m:
            continue
        kv = dict(x.split('=', 1) for x in m.group(3).split())
        runs.setdefault(int(m.group(2)), {})[m.group(1)[10:]] = kv
    pairs = [r for r in runs.values() if 'old' in r and 'new' in r]
    print(path.split('/')[-1].split('\\')[-1], 'pairs', len(pairs))
    for key in ('s_cc_triples', 'wall', 's_cc_amplitudes'):
        o = [float(p['old'][key]) for p in pairs]
        n = [float(p['new'][key]) for p in pairs]
        rat = [b / a for a, b in zip(o, n)]
        k = len(rat)
        half = T95.get(k, 2.0) * st.stdev(rat) / k ** 0.5 if k > 1 else float('nan')
        print(f"  {key:16s} old median {st.median(o):8.2f} s  new median {st.median(n):8.2f} s  new/old mean {st.mean(rat):.3f} [{st.mean(rat)-half:.3f}, {st.mean(rat)+half:.3f}]")
    same = all(p['old'].get('e_t') == p['new'].get('e_t') and p['old'].get('dsum') == p['new'].get('dsum') for p in pairs)
    print('  e_t and dsum identical in every pair:', same, 'peak_mb old/new', pairs[0]['old']['peak_mb'], pairs[0]['new']['peak_mb'])
