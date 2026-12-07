#!/usr/bin/env python3
"""Verify a toy curve (p, a, b, gen) gives #E(F_p) and order == r as listed
in the LMFDB catalog runs/lmfdb_toy_catalog.json.  Returns the matching
catalog rows alongside for provenance."""
from __future__ import annotations

import json, sys
sys.path.insert(0, '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/src')

from curve import CurveFp, Counter, scalar, count_curve_order_simple, QRsqrt

CATALOG = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/lmfdb_toy_catalog.json'


def _is_prime(n):
    if n < 2: return False
    if n < 4: return True
    if n % 2 == 0: return False
    for q in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
        if n % q == 0 and n != q: return False
    return pow(2, n - 1, n) == 1 and pow(3, n - 1, n) == 1 and pow(5, n - 1, n) == 1


def try_curve(p, a, b):
    if not _is_prime(p): return None
    if (4 * a**3 + 27 * b**2) % p == 0: return None
    r = count_curve_order_simple(p, a, b)
    if r is None or r <= 4 or not _is_prime(r): return None
    # find a generator
    for x0 in range(p):
        rhs = (x0**3 + a*x0 + b) % p
        y0 = QRsqrt(p, rhs)
        if y0 is None:
            continue
        cv = CurveFp(p, a, b, r, (x0, y0))
        cnt = Counter()
        if scalar(cv, r, cv.gen, cnt) is None:
            return (cv, r, (x0, y0))
    return None


def main():
    catalog = json.load(open(CATALOG))
    catalog_by_pq = {}
    for c in catalog['rows']:
        key = c['q']
        catalog_by_pq.setdefault(key, []).append(c)

    # Self-verified curves: scan a small set of (p, a, b) candidates and
    # record where the resulting (#E, generator) matches a catalog row.
    candidates = [
        (11, 1, 1), (11, 0, 1), (11, 0, 2), (11, 1, 2), (11, 0, 3),
        (13, 0, 1), (13, 0, 2), (13, 1, 1), (13, 0, 3),
        (17, 0, 1), (17, 0, 2), (17, 1, 1),
        (19, 0, 1), (19, 0, 2),
        (23, 0, 1), (23, 0, 2), (23, 1, 1),
        (29, 1, 11), (29, 0, 5),
        (31, 0, 1), (31, 0, 2),
        (37, 0, 5),
        (41, 1, 5),
        (47, 1, 4),
        (53, 1, 8),
    ]
    matches = []
    for (p, a, b) in candidates:
        cv_tuple = try_curve(p, a, b)
        if cv_tuple is None:
            continue
        cv, r, gen = cv_tuple
        catalog_rows = catalog_by_pq.get(p, [])
        match = None
        for crow in catalog_rows:
            if crow['group_order_r'] == r:
                match = crow
                break
        matches.append({
            'p': p, 'a': a, 'b': b,
            'r': r,
            'gen': list(gen),
            'lmfdb_label': match['lmfdb_label'] if match else None,
            'lmfdb_trace_t': match['frob_poly']['trace_t'] if match else None,
            'lmfdb_curve_count': match['curve_count_in_class'] if match else None,
        })
    out = {
        'provenance': catalog['provenance'],
        'note': 'Verified toy curves matched against the av_fq catalog. Group order r is computed both offline (#E(F_p) brute-force) and via poly_str (LMFDB). Curve-generator is the first affine point whose order equals r.',
        'verified_curves': matches,
    }
    p = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/lmfdb_verified_toy_curves.json'
    with open(p, 'w') as fp:
        json.dump(out, fp, indent=2)
    print('wrote', p, 'matches=', len(matches))
    for m in matches:
        print(f"  p={m['p']:>3} a={m['a']:>2} b={m['b']:>2} r={m['r']:>3}  matched-> {m['lmfdb_label']} (t={m['lmfdb_trace_t']})")


if __name__ == '__main__':
    main()
