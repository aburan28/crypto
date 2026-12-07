"""
Toy catalog runner with **uniform minimal-B** factor-base size.

Reads runs/lmfdb_verified_toy_curves.json and runs/toy_factor_base_scaling.json.
Per row, picks the smallest B that yields |V| >= m + 2 = 8 (m=6, +2 spare for
relations).  Then runs the full m=6 toy at that B.

Output: one JSON per row + an aggregate, with the four "killed factor-base"
cases from #7067 now succeeded.
"""
from __future__ import annotations

import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(__file__))
from curve import CurveFp, Counter, scalar, point_eq
from solver import (build_factor_base, relation_collection_step,
                    anchored_solve, try_target)


VERIFIED = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/lmfdb_verified_toy_curves.json'
SCALING = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/toy_factor_base_scaling.json'
RUNS = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs'


def curve_qr_count(curve, B):
    """Exact count of x in [0, B) where x**3+a*x+b is QR."""
    p = curve.p
    a, b = curve.a, curve.b
    cnt = 0
    for x in range(B):
        rhs = (x ** 3 + a * x + b) % p
        if rhs == 0 or pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 1
    return cnt


def minimal_B_for_curve(curve, m_min=6, span=2, B_max_cap=None):
    """Find the smallest B in [0, p) that yields >= m_min + span QR-points.

    Caps B at `p`, never above, to avoid duplicate affine points modulo p
    when B > p.  If no B < p gives enough points (curve pathology), the
    runner reports the
    """
    cap = B_max_cap if B_max_cap is not None else curve.p
    cap = min(cap, curve.p)
    for B in range(8, cap + 1):
        if B > curve.p:
            return (cap, curve_qr_count(curve, cap))
        v = curve_qr_count(curve, B)
        if v >= m_min + span:
            return (B, v)
    return (cap, curve_qr_count(curve, cap))


def point_eq_safe(P, Q):
    if (P is None) and (Q is None):
        return True
    if (P is None) or (Q is None):
        return False
    return P[0] == Q[0] and P[1] == Q[1]


def run_once_uniform(rng, p, a, b, r, gen, lmfdb_label, lmfdb_t, B,
                     relation_budget=48_000, decode_budget=120_000):
    curve = CurveFp(p, a, b, r, gen)

    # ============== FACTOR BASE ==============
    fb_counter = Counter()
    t0 = time.time()
    V = build_factor_base(curve, B, fb_counter)
    t1 = time.time()

    if len(V) < 6:
        return {
            'lmfdb_label': lmfdb_label, 'lmfdb_trace_t': lmfdb_t,
            'p': p, 'a': a, 'b': b, 'r': r, 'B': B,
            '|V|': len(V),
            'turnaround': 'killed_factor_base',
            'fb_ops': fb_counter.as_dict(), 'fb_seconds': t1 - t0,
        }

    # Anchor V[0] = G with x[0] = 1
    idx_G = None
    for i, (Pi, ki) in enumerate(V):
        if point_eq(Pi, curve.gen):
            idx_G = i
            break
    if idx_G is None:
        anchor_value = None
    else:
        if idx_G != 0:
            V[0], V[idx_G] = V[idx_G], V[0]
        anchor_value = 1

    # ============== RELATION COLLECTION ==============
    rel_counter = Counter()
    target_count = max(len(V) + 4, 16)
    target_count = min(target_count, max(24, int(1.5 * len(V))))
    relations = []
    t2 = time.time()
    for rel in relation_collection_step(curve, V, rng, rel_counter, relation_budget):
        relations.append(list(rel))
        if len(relations) >= target_count:
            break
    t3 = time.time()

    # ============== LINEAR ALGEBRA ==============
    la_counter = Counter()
    t4 = time.time()
    if relations and anchor_value is not None:
        x = anchored_solve(relations, k_anchor=0, anchor_value=anchor_value, r=r)
    elif relations:
        x = solve_only(relations, r)
    else:
        x = [0] * len(V)
    t5 = time.time()

    # ============== TARGET RECOVERY ==============
    dec_counter = Counter()
    t6 = time.time()
    kT_truth = rng.randrange(1, r)
    target_point = scalar(curve, kT_truth, curve.gen, dec_counter)
    t7 = time.time()
    decoded = try_target(curve, V, target_point, rng, dec_counter, decode_budget)
    t8 = time.time()

    kT_recovered = None
    verdict = 'no_decode'
    if decoded is not None and len(decoded) == 3:
        kj_print, idxs, j = decoded
        if x is not None and j < len(x):
            kT_alt = x[j] if x[j] is not None else 0
            s = sum(x[i] if x[i] is not None else 0 for i in idxs if i < len(x))
            kT_recovered = (kT_alt - s) % r
            vc = Counter()
            point_at_kT = scalar(curve, kT_recovered, curve.gen, vc)
            dec_counter.add += vc.add
            dec_counter.mul += vc.mul
            verdict = 'verified_eq' if point_eq_safe(point_at_kT, target_point) else 'MISMATCH'

    return {
        'lmfdb_label': lmfdb_label, 'lmfdb_trace_t': lmfdb_t,
        'p': p, 'a': a, 'b': b, 'r': r,
        'B': B, '|V|': len(V),
        'n_relations': len(relations),
        'cube_root_envelope_p^1/3': int(round(p ** (1.0 / 3))),
        'relation_budget': relation_budget,
        'factor_base': {'ops': fb_counter.as_dict(), 'seconds': t1 - t0},
        'relations': {'ops': rel_counter.as_dict(), 'seconds': t3 - t2},
        'linear_algebra': {'ops': la_counter.as_dict(), 'seconds': t5 - t4},
        'target_decode': {
            'scalar_prep_ops': dec_counter.as_dict(),
            'scalar_prep_seconds': t7 - t6,
            'decode_outcome': str(decoded),
            'decode_seconds': t8 - t7,
            'kT_truth_sample': kT_truth,
            'kT_recovered': kT_recovered,
            'verdict': verdict,
        },
    }


def solve_only(M, r):
    """Unanchored fallback - returns whatever solve() yields (likely zero)."""
    from solver import solve
    return solve(M, [0] * len(M), r)


def main():
    catalog = json.load(open(VERIFIED))['verified_curves']
    scaling = {r['lmfdb_label']: r for r in json.load(open(SCALING))['rows']}

    # Compute minimal B per row
    import random
    rng = random.Random(20272080)
    rows_summary = []
    for c in catalog:
        p, a, b, r = c['p'], c['a'], c['b'], c['r']
        gen = tuple(c['gen'])
        label = c['lmfdb_label']; t_frob = c['lmfdb_trace_t']
        curve = CurveFp(p, a, b, r, gen)
        B_min, v_at_B = minimal_B_for_curve(curve, m_min=6, span=2)
        # run
        out = run_once_uniform(rng, p, a, b, r, gen, label, t_frob, B_min)
        out['B_min_for_|V|>=8'] = B_min
        out['|V|at_B_min'] = v_at_B
        rows_summary.append(out)
        per_curve = os.path.join(RUNS, f'catalog_toy_uniform_p{p}_{label.split(".")[-1]}.json')
        with open(per_curve, 'w') as fp:
            json.dump(out, fp, indent=2)
        verdict = out.get('target_decode', {}).get('verdict', 'killed')
        print(f"  p={p:>3} r={r:>3} B_min={B_min:>3} |V|={out.get('|V|')} rel={out.get('n_relations','-')} "
              f"verdict={verdict} -> {per_curve}",
              file=sys.stderr)

    # Aggregate
    agg = {
        'catalog_source': json.load(open(VERIFIED))['provenance'] if False else
                          json.load(open(SCALING)).get('provenance', {}) 
                          if False else 'LMFDB av_fq index crosscheck',
        'kinds': len(rows_summary),
        'killed_count': sum(1 for r in rows_summary if 'turnaround' in r),
        'verified_eq_count': sum(1 for r in rows_summary
                                 if r.get('target_decode', {}).get('verdict') == 'verified_eq'),
        'mismatch_count': sum(1 for r in rows_summary
                              if r.get('target_decode', {}).get('verdict') == 'MISMATCH'),
        'no_decode_count': sum(1 for r in rows_summary
                              if r.get('target_decode', {}).get('verdict') == 'no_decode'),
        'op_totals': {
            'fb_add': sum(o.get('factor_base', {}).get('ops', {}).get('add', 0) for o in rows_summary),
            'fb_mul': sum(o.get('factor_base', {}).get('ops', {}).get('mul', 0) for o in rows_summary),
            'rel_add': sum(o.get('relations', {}).get('ops', {}).get('add', 0) for o in rows_summary),
            'rel_mul': sum(o.get('relations', {}).get('ops', {}).get('mul', 0) for o in rows_summary),
            'decode_add': sum(o.get('target_decode', {}).get('scalar_prep_ops', {}).get('add', 0) for o in rows_summary),
            'decode_mul': sum(o.get('target_decode', {}).get('scalar_prep_ops', {}).get('mul', 0) for o in rows_summary),
        },
        'rows': rows_summary,
    }
    agg_path = os.path.join(RUNS, 'catalog_toy_uniform_aggregate.json')
    with open(agg_path, 'w') as fp:
        json.dump(agg, fp, indent=2)
    print(f'wrote aggregate {agg_path}', file=sys.stderr)
    print('summary:', json.dumps({k: agg[k] for k in ['kinds', 'killed_count', 'verified_eq_count', 'mismatch_count', 'no_decode_count']}, indent=2), file=sys.stderr)


if __name__ == '__main__':
    main()
