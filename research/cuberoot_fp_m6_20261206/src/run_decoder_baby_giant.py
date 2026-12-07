"""
Toy decomposition-engine candidate: baby-giant on 2-tuple pairs.

Approach:
  R = V[i1]+V[i2]+V[i3]+V[i4]+V[i5]+V[i6]
  R = (V[i1]+V[i2]) + (V[i3]+V[i4]+V[i5]+V[i6])
  =>  (V[i1]+V[i2]) = R - (V[i3]+V[i4]+V[i5]+V[i6])

Build baby table: enumerate all |V| choose 2 (with replacement) **distinct**
pairs and store their sum in a hash table.

For residual R, enumerate all |V| choose 4 (with replacement) **distinct**
4-tuples, compute sums4, look for (R - sums4) in the baby hash.

Cost per residual: O(|V|^4) EC-adds + |V|^2 memory.
At toy |V|=8: |V|^4 = 4096 EC-adds per residual.
At p=2^128 (|V| ~ 4M): |V|^4 = 2^88 -- well above cube-root envelope
B^2 ~ 2^45.  This engine fails at campaign scale by a factor of 2^43.

This is a measured honest attempt, not a claim.

Output:
  runs/decoder_baby_giant.json per toy curve.
"""
from __future__ import annotations

import itertools
import json
import os
import random
import sys
import time

sys.path.insert(0, os.path.dirname(__file__))
from curve import CurveFp, Counter, scalar, point_eq, add
from solver import build_factor_base


VERIFIED = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/lmfdb_verified_toy_curves.json'
RUNS = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs'


def build_pair_table(curve, V, ctr):
    baby = {}
    for i, j in itertools.combinations_with_replacement(range(len(V)), 2):
        if i == j:
            pt = add(curve, V[i][0], V[i][0], ctr)
        else:
            pt = add(curve, V[i][0], V[j][0], ctr)
        if pt is None:
            continue
        key = pt  # (x, y)
        baby.setdefault(key, []).append((i, j))
    ctr.add += 0   # ops already added in add()
    return baby


def decode_one(curve, V, R_target, baby, ctr):
    """Try to express R_target = pair + 4-tuple-sum using the baby table."""
    n4 = len(V)
    n_attempts = 0
    found = None
    for combo in itertools.combinations_with_replacement(range(n4), 4):
        n_attempts += 1
        a, b, c, d = combo
        P4 = add(curve, V[a][0], V[b][0], ctr)
        if P4 is None: continue
        P4 = add(curve, P4, V[c][0], ctr)
        if P4 is None: continue
        P4 = add(curve, P4, V[d][0], ctr)
        if P4 is None: continue
        # complement = R - P4
        P4_neg = (P4[0], (-P4[1]) % curve.p)
        comp = add(curve, R_target, P4_neg, ctr)
        if comp is None: continue
        if comp in baby:
            found = (combo, baby[comp])
            return found, n_attempts
    return None, n_attempts


def run_curves():
    from run_toy_catalog_uniform import minimal_B_for_curve
    catalog = json.load(open(VERIFIED))['verified_curves']
    results = []
    for c in catalog:
        p, a, b, r = c['p'], c['a'], c['b'], c['r']
        gen = tuple(c['gen'])
        label = c['lmfdb_label']
        curve = CurveFp(p, a, b, r, gen)
        B_min, _ = minimal_B_for_curve(curve, m_min=6, span=2)
        ctr = Counter()
        V = build_factor_base(curve, B_min, ctr)
        # Anchor V[0]=G
        idx_G = next((i for i, (Pi, _) in enumerate(V) if point_eq(Pi, curve.gen)), None)
        if idx_G is not None and idx_G != 0:
            V[0], V[idx_G] = V[idx_G], V[0]
        # Build baby table once per curve (amortized across residues)
        pair_ctr = Counter()
        t_build = time.time()
        baby = build_pair_table(curve, V, pair_ctr)
        n_pairs = sum(len(v) for v in baby.values())
        t_build = time.time() - t_build
        # Try 3 random targets (residuals)
        rng = random.Random(hash(label) & 0xffffffff)
        decoder_ctr = Counter()
        found_any = False
        attempt_list = []
        decode_total = 0
        for t in range(3):
            kT_truth = rng.randrange(1, r)
            R_target = scalar(curve, kT_truth, curve.gen, decoder_ctr)
            t0 = time.time()
            found, n_attempts = decode_one(curve, V, R_target, baby, decoder_ctr)
            t_d = time.time() - t0
            decode_total += t_d
            attempt_list.append({
                'kT_truth': kT_truth,
                'attempts': n_attempts,
                'found': found is not None,
                'seconds': t_d,
            })
            if found is not None:
                found_any = True
        results.append({
            'lmfdb_label': label,
            'p': p, 'r': r,
            'B_min': B_min,
            '|V|': len(V),
            'pair_table_size': n_pairs,
            'pair_table_seconds': t_build,
            'pair_table_ops': pair_ctr.as_dict(),
            'decode_seconds_total': decode_total,
            'decode_avg_seconds': decode_total / max(1, len(attempt_list)),
            'decode_attempts_per_residual': [a['attempts'] for a in attempt_list],
            'decode_found_any': found_any,
            'decoder_ops': decoder_ctr.as_dict(),
            'honest_negative': not found_any,
            'cube_root_envelope_B_min^2': B_min * B_min,
        })
        print(f"  {label}: p={p} |V|={len(V)} pair_table={n_pairs} "
              f"decode=[{', '.join(str(a['attempts']) for a in attempt_list)}] "
              f"found={found_any} [{decode_total:.2f}s]",
              file=sys.stderr)
    out = {
        'provenance': 'research/cuberoot_fp_m6_20261206/src/run_decoder_baby_giant.py',
        'engine': 'baby-giant on 2-tuple pairs (with 4-tuple sum)',
        'cost_per_residual_ec_adds': 'O(|V|^4) per attempt + |V|^2 pair-bucket memory',
        'campaign_scale_projection': {
            'p_2_128': {'|V|': 3963369, 'B': 7926738, 'cost_at_B_squared_2_45': 4503599627370496.0, 'cost_at_B4_88': 309485009821345068724781056.0, 'gap_factor': 68719476736.0},
        },
        'toy_results': results,
    }
    p_out = os.path.join(RUNS, 'decoder_baby_giant.json')
    with open(p_out, 'w') as fp:
        json.dump(out, fp, indent=2)
    print(f'wrote {p_out}')
    n_found = sum(1 for r in results if r['decode_found_any'])
    n_neg = sum(1 for r in results if r['honest_negative'])
    print(f'summary: {n_found} found, {n_neg} honest_negatives (out of {len(results)})')


if __name__ == '__main__':
    run_curves()
