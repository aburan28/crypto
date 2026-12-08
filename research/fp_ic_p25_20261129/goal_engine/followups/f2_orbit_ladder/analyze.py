#!/usr/bin/env python3
# Reads rows.jsonl (or rows.jsonl.gz) and prints every number used in RESULTS.md. [pcc:unverified]
import json, math, sys, gzip, os, collections
fn = 'rows.jsonl' if os.path.exists('rows.jsonl') else 'rows.jsonl.gz'
op = gzip.open if fn.endswith('.gz') else open
R = [json.loads(l) for l in op(fn, 'rt')]
ARMS = ['A_plain', 'B_orbit', 'C_mult']
T95 = {1: 12.706, 2: 4.303, 3: 3.182, 4: 2.776, 5: 2.571, 6: 2.447, 7: 2.365}
def native(r, arm): return r['lookups'] + r['canon_ops'] + r['scalings']
def cost(r, mode):
    if mode == 'literal': return r['additions_setup'] + r['additions_probe']
    if mode == 'negfree': return r['additions_setup_negfree'] + r['additions_probe']
    c = {'c0.1': 0.1, 'c1': 1.0}[mode]
    return r['additions_setup'] + r['additions_probe'] + c * native(r, None)
def fit(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    s = sxy / sxx; ic = my - s * mx
    sse = sum((y - ic - s * x) ** 2 for x, y in zip(xs, ys))
    se = math.sqrt(sse / (n - 2) / sxx); t = T95[n - 2]
    return s, s - t * se, s + t * se
lad = [r for r in R if r['cell'].startswith('ladder_')]
bits = sorted(set(r['bits'] for r in lad))
data = {}  # (bits, arm) -> list of rows
for r in lad: data.setdefault((r['bits'], r['arm']), []).append(r)
def mean(v): return sum(v) / len(v)
print('== rows:', len(R), 'ladder rows', len(lad), 'all solved:', all(r['solved'] is True for r in lad), 'statuses:', collections.Counter(r['status'] for r in lad))
print('\n== Table: per prime, per arm (10 targets): mean counted additions (setup + probe, x34 literal), range, queries')
print('bits p n B | arm unk entries probes/q setup | mean adds [min,max] queries(min-max) rows(mean) LA ring mults(mean)')
for k in bits:
    r0 = data[(k, 'A_plain')][0]
    for a in ARMS:
        rs = data[(k, a)]; c = [cost(r, 'literal') for r in rs]
        print(f"{k} p={r0['p']} n={r0['n']} B={r0['B']} | {a} unk={rs[0]['unknowns']} ent={rs[0]['entries']} probes/q={rs[0]['probes_per_query']} setup={rs[0]['additions_setup']} | {mean(c):.0f} [{min(c)},{max(c)}] q={min(r['queries'] for r in rs)}-{max(r['queries'] for r in rs)} rows={mean([r['rows'] for r in rs]):.1f} ring={mean([r['ring_mults'] for r in rs]):.3g} tier={rs[0]['tier']}")
modes = ['literal', 'negfree', 'c0.1', 'c1']
for mode in modes:
    print(f'\n== Ratios of mean cost, pricing mode {mode}')
    print('bits  A/B   A/C   C/B(orbit vs multiplier)   per-target C/B range')
    cb = []
    for k in bits:
        m = {a: mean([cost(r, mode) for r in data[(k, a)]]) for a in ARMS}
        pt = [cost(c_, mode) / cost(b_, mode) for b_, c_ in zip(data[(k, 'B_orbit')], data[(k, 'C_mult')])]
        cb.append(m['C_mult'] / m['B_orbit'])
        tier = data[(k, 'A_plain')][0]['tier']
        print(f"{k:3d} {m['A_plain']/m['B_orbit']:6.3f} {m['A_plain']/m['C_mult']:6.3f} {m['C_mult']/m['B_orbit']:6.3f}   [{min(pt):.2f},{max(pt):.2f}] {tier}")
    prim = [x for x, k in zip(cb, bits) if k <= 24]
    gm = math.exp(sum(math.log(x) for x in prim) / len(prim))
    print(f"orbit/multiplier (C/B) over the five primary primes: geo-mean {gm:.3f} range [{min(prim):.3f},{max(prim):.3f}]; all {len(bits)} primes range [{min(cb):.3f},{max(cb):.3f}]")
    for scope, ks in (('primary(5)', [k for k in bits if k <= 24]), ('all', bits)):
        sl = {}
        for a in ARMS:
            xs = [math.log(data[(k, a)][0]['n']) for k in ks]
            ys = [math.log(mean([cost(r, mode) for r in data[(k, a)]])) for k in ks]
            sl[a] = fit(xs, ys)
        print(f"slopes {scope} n={len(ks)}: " + '; '.join(f"{a} {sl[a][0]:.3f} [{sl[a][1]:.3f},{sl[a][2]:.3f}]" for a in ARMS))
        sepB = sl['B_orbit'][2] < sl['A_plain'][1] and sl['B_orbit'][2] < sl['C_mult'][1]
        print(f"   orbit slope interval entirely below both others: {sepB}")
print('\n== Counted probe-only vs setup split at 2^24 (literal)')
for a in ARMS:
    rs = data[(24, a)]; print(a, 'setup', rs[0]['additions_setup'], 'probe mean', mean([r['additions_probe'] for r in rs]))
print('\n== LA ring multiplications (not added to additions) at each prime: mean per arm')
for k in bits: print(k, {a: f"{mean([r['ring_mults'] for r in data[(k,a)]]):.3g}" for a in ARMS})
print('\n== Yield: mean admitted rows per query per unknown')
for k in bits: print(k, {a: round(mean([r['rows'] / r['queries'] / r['unknowns'] for r in data[(k, a)]]), 2) for a in ARMS})
print('\n== Hits per row (dup hits / hits), degenerate counts')
for k in bits: print(k, {a: (sum(r['hits'] for r in data[(k, a)]), sum(r['dup_hits'] for r in data[(k, a)]), sum(r['degenerate'] for r in data[(k, a)])) for a in ARMS})
# controls
print('\n== A/A (ladder_20 vs AA_20, all counted fields except walls)')
skip = {'cell', 'replicate', 'tier', 'wall_setup_s', 'wall_probe_s', 'wall_rank_s'}
a1 = {(r['arm'], r['target']): r for r in R if r['cell'] == 'ladder_20'}
a2 = {(r['arm'], r['target']): r for r in R if r['cell'] == 'AA_20'}
ident = len(a1) == len(a2) == 30 and all({k: v for k, v in a1[key].items() if k not in skip} == {k: v for k, v in a2[key].items() if k not in skip} for key in a1)
print('compared', len(a1), 'rows; identical:', ident)
print('\n== Negative control B = 12')
for r in R:
    if r['cell'] == 'neg_B12': print(r['arm'], 'target', r['target'], r['status'], 'rows', r['rows'], 'rank', r['rank'], '/', r['ncols'], 'queries', r['queries'], 'solved', r['solved'])
print('\n== Seeds / curves')
seen = set()
for r in lad:
    if r['bits'] not in seen:
        seen.add(r['bits']); print(r['bits'], 'p', r['p'], 'b', r['b'], 'n', r['n'], 'curve_seed', r['curve_seed'], 'zeta', r['zeta'], 'lambda', r['lambda'])
