"""
Catalog runner: walks every LMFDB-verified toy curve enumerated in
runs/lmfdb_verified_toy_curves.json and runs the m=6 index-calculus toy
on each.  Writes one JSON per curve + an aggregate per-phase ledger.

Each input row carries:
  - LMFDB av_fq label (provenance)
  - p (= q in the catalog)
  - a, b, gen (self-verified offline; cross-checked to match the catalog
    row's group order r and Frobenius trace t)
  - cube-root envelope B^2 ~= p^{1/3}

Honest placeholder: the decomposition engine is still the brute-force
random-6-tuple search; this artifact's only enhancement is per-curve
provenance + a per-curve ledger.
"""
from __future__ import annotations

import json
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(__file__))
from curve import Counter, CurveFp, QRsqrt, scalar, point_eq
from solver import (build_factor_base, relation_collection_step, solve,
                    anchored_solve, try_target)
import run_toy  # for the run_toy helpers


VERIFIED = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/lmfdb_verified_toy_curves.json'
CATALOG = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/lmfdb_toy_catalog.json'
RUNS = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs'


def factor_base_size(p, m_min=6):
    base = max(2, 3 * int(round(p ** (1.0 / 6))) + 3)
    while base < m_min + 4:
        base += 1
    return base


def cube_root_envelope(p):
    return int(round(p ** (1.0 / 3)))


def run_once(rng, p, a, b, r, gen, lmfdb_label, lmfdb_t,
             relation_budget=8_000, decode_budget=20_000):
    curve = CurveFp(p, a, b, r, gen)

    # ============== FACTOR BASE ==============
    fb_counter = Counter()
    B = factor_base_size(p)
    t0 = time.time()
    V = build_factor_base(curve, B, fb_counter)
    t1 = time.time()
    if len(V) < 6:
        return {
            'lmfdb_label': lmfdb_label, 'lmfdb_trace_t': lmfdb_t,
            'p': p, 'a': a, 'b': b, 'r': r,
            'B': B, '|V|': len(V),
            'turnaround': 'killed_factor_base',
            'fb_ops': fb_counter.as_dict(), 'fb_seconds': t1 - t0,
        }
    # Anchor V[0] = G with x[0] = 1 so anchored_solve converges.
    # Find G's index; if it's not 0, swap with V[0].
    idx_G = None
    for i, (Pi, ki) in enumerate(V):
        if point_eq(Pi, curve.gen):
            idx_G = i
            break
    if idx_G is None:
        # Generator is not in V (small-B toy).  We can still attempt
        # the LA but with no anchor: results will be the trivial nullspace
        # solution and the verdict will be impossible.  Log this.
        anchor_value = None
    else:
        if idx_G != 0:
            V[0], V[idx_G] = V[idx_G], V[0]
        anchor_value = 1  # log(G) = 1 by convention

    # ============== RELATION COLLECTION ==============
    rel_counter = Counter()
    target_count = max(min(20, len(V) + 6), 8)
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
        # Unanchored fallback (rare): returns zero solution so the verdict
        # below will mark as impossible.
        x = solve(relations, [0] * len(relations), r)
    else:
        x = [0] * len(V)
    t5 = time.time()

    # ============== TARGET RECOVERY (honest negative expected) ==============
    dec_counter = Counter()
    t6 = time.time()
    kT_truth = rng.randrange(1, r)
    target_point = scalar(curve, kT_truth, curve.gen, dec_counter)
    t7 = time.time()
    decoded = try_target(curve, V, target_point, rng, dec_counter, decode_budget)
    t8 = time.time()

    # Verify decoded recover against scalar truth
    kT_recovered = None
    decode_verdict = "no_decode"
    if decoded is not None and len(decoded) == 3:
        kj_print, idxs, j = decoded
        # T = V[j] - sum V[i] for i in idxs -> kT = x[j] - sum(x[i]) mod r
        if x is not None and j < len(x):
            kT_alt = x[j] if x[j] is not None else 0
            s = sum(x[i] if x[i] is not None else 0 for i in idxs if i < len(x))
            kT_recovered = (kT_alt - s) % r
            verifier_counter = Counter()
            point_at_kT = scalar(curve, kT_recovered, curve.gen, verifier_counter)
            dec_counter.add += verifier_counter.add
            dec_counter.mul += verifier_counter.mul
            decode_verdict = ("verified_eq" if point_eq_safe(point_at_kT, target_point)
                              else "MISMATCH")

    return {
        'lmfdb_label': lmfdb_label, 'lmfdb_trace_t': lmfdb_t,
        'p': p, 'a': a, 'b': b, 'r': r,
        'B': B, '|V|': len(V),
        'n_relations': len(relations),
        'cube_root_envelope_p^1/3': cube_root_envelope(p),
        'relation_budget': relation_budget,
        'factor_base': {'ops': fb_counter.as_dict(), 'seconds': t1 - t0},
        'relations': {'ops': rel_counter.as_dict(), 'seconds': t3 - t2},
        'linear_algebra': {'ops': la_counter.as_dict(), 'seconds': t5 - t4},
        'target_decode': {'scalar_prep_ops': dec_counter.as_dict(),
                          'scalar_prep_seconds': t7 - t6,
                          'decode_outcome': str(decoded),
                          'decode_seconds': t8 - t7,
                          'kT_truth_sample': kT_truth,
                          'kT_recovered': kT_recovered,
                          'verdict': decode_verdict},
    }


def point_eq_safe(P, Q):
    if (P is None) and (Q is None):
        return True
    if (P is None) or (Q is None):
        return False
    return P[0] == Q[0] and P[1] == Q[1] and P[0] is not None and P[1] is not None


def main():
    catalog = json.load(open(VERIFIED))['verified_curves']
    print(f'# verified toy curves: {len(catalog)}', file=sys.stderr)
    summary = []
    rng = random.Random(15213)
    for c in catalog:
        p = c['p']; a = c['a']; b = c['b']; r = c['r']
        gen = tuple(c['gen'])
        label = c['lmfdb_label']; t_frob = c['lmfdb_trace_t']
        out = run_once(rng, p, a, b, r, gen, label, t_frob)
        summary.append(out)
        # write per-curve JSON
        per_curve = os.path.join(RUNS, f'catalog_toy_p{p}_{label.split(".")[-1]}.json')
        with open(per_curve, 'w') as fp:
            json.dump(out, fp, indent=2)
        print(f"  p={p:>3} r={r:>3} |V|={out.get('|V|')} rel={out.get('n_relations','-')} "
              f"decode={out.get('target_decode',{}).get('decode_outcome','-')[:30]} -> {per_curve}",
              file=sys.stderr)

    aggregate = {
        'catalog_source': json.load(open(CATALOG))['provenance'],
        'kinds': len(summary),
        'all_phases_finished': all(o.get('target_decode', {}).get('decode_outcome') is not None for o in summary),
        'op_totals': {
            'fb_add': sum(o.get('factor_base', {}).get('ops', {}).get('add', 0) for o in summary),
            'fb_mul': sum(o.get('factor_base', {}).get('ops', {}).get('mul', 0) for o in summary),
            'rel_add': sum(o.get('relations', {}).get('ops', {}).get('add', 0) for o in summary),
            'rel_mul': sum(o.get('relations', {}).get('ops', {}).get('mul', 0) for o in summary),
            'decode_add': sum(o.get('target_decode', {}).get('scalar_prep_ops', {}).get('add', 0) for o in summary),
            'decode_mul': sum(o.get('target_decode', {}).get('scalar_prep_ops', {}).get('mul', 0) for o in summary),
        },
        'rows': summary,
    }
    agg_path = os.path.join(RUNS, 'catalog_toy_aggregate.json')
    with open(agg_path, 'w') as fp:
        json.dump(aggregate, fp, indent=2)
    print(f'wrote aggregate {agg_path}', file=sys.stderr)


if __name__ == '__main__':
    main()
