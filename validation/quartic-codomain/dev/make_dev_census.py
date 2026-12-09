#!/usr/bin/env python3
"""Dry-run population (development only, NOT census data): rebuild census-format rows from the earlier study's
rows (research/g3_affine_twist_20261121/data/main.jsonl) at p = 31, 37, 41, 43, so the full sample/run/analyze
pipeline could be exercised before any census kernel was built. Usage: python3 -I make_dev_census.py REPO OUT"""
import json, sys
repo, out = sys.argv[1], sys.argv[2]
tw = [json.loads(l) for l in open(repo + '/research/g3_affine_twist_20261121/data/main.jsonl')]
def leg(x, p):
    x %= p
    return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)
byp = {}
for r in tw:
    cur = byp.setdefault(r['p'], [])
    if not cur or cur[-1][0]['f'] != r['f']:
        cur.append([r])
    else:
        cur[-1].append(r)
rows = []
for p in (31, 37, 41, 43):
    for ci, rs in enumerate(byp[p]):
        r0 = rs[0]; P = r0['P']; e1 = -P[5]; e2 = P[4]; e3 = -P[3]
        S1 = e1; S2 = e1 * e1 - 2 * e2; S3 = e1 ** 3 - 3 * e1 * e2 + 3 * e3
        N = [p + 1 - S1, p * p + 1 - S2, p ** 3 + 1 - S3]
        e0 = r0['evals'][0]
        ks = []
        for r in rs:
            e = r['evals'][0]; v = e['val']
            lab = 'degenerate' if v == 0 else ('jac' if leg(-1, p) * leg(e['c'], p) * leg(v, p) == 1 else 'twist')
            ks.append({'L': r['L'], 'val': v, 'aa': True, 'label': lab})
        rows.append({'p': p, 'curve': ci + 1, 'draw': ci, 'f': r0['f'], 'N': N, 'nJ': sum(P), 't': e0['t'], 'c': e0['c'], 'kernels': ks})
open(out, 'w').write('\n'.join(json.dumps(x) for x in rows) + '\n')
print(len(rows), 'rows')
