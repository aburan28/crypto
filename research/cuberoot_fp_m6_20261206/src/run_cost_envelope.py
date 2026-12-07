"""
Campaign-scale cost envelope calculator.

Inputs:
- runs/lmfdb_verified_toy_curves.json (7 toy curves, p ≤ 53)
- runs/catalog_toy_uniform_aggregate.json (toy op totals)

Output: runs/cost_envelope.json with two views per phase:
  - toy_obs: empirical op counts from the toy uniform-B runner
  - project: extrapolated op count at campaign-scale p = 2^128

Extrapolation rules (simple propagation):
  - factor_base build: O(|V| · √r) BSGS, |V| ≈ 3·p^{1/6}/2 ≈ 4·p^{1/6}/2.
    (At toy scale |V|=8, op=240 mul.  Project |V|=2^20·4=4·2^20 ≈ 4M
    with BSGS cost √r = 2^64, so total ~2^86.  This is above p^{1/3}=2^43,
    so BSGS can be replaced with a batch method.)
  - relation collection: O(r · trial_choices) per relation = O(r) at toy
    rates.  At campaign scale r ≈ 2^128 with the open 6-SUM engine,
    the per-relation target is B² = p^{1/3} = 2^43.
  - linear algebra: O(|V|² · log r) over F_r → 9·p^{1/3}·log p ≈ 9·2^43·128.
  - target decode: same as relation collection.
"""
from __future__ import annotations

import json
import math
import os
import sys


VERIFIED = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/lmfdb_verified_toy_curves.json'
TOY_AGG = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/catalog_toy_uniform_aggregate.json'
RUNS = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs'


def project_at_p(p, B_formula=lambda p: int(3 * round(p ** (1.0 / 6)))):
    """Project per-phase counts at campaign-scale prime `p`.

    `B = 3·p^{1/6}` is the cube-root decomposition oracle budget.
    Mean factor-base |V| ≈ B/2 (each x in [0, B) is QR with prob 1/2).
    """
    B = B_formula(p)
    V_size = max(1, B // 2)
    sqrt_r = int(round(math.sqrt(p)))  # group order ≈ p for ordinary E(F_p)
    add_per_relation_trial = V_size  # 6-tuple sampler hits V[j] with prob |V|/r
    log_p = math.log2(p) if p > 1 else 1
    return {
        'p': p,
        'B_campaign': B,
        'mean_V_size': V_size,
        'cube_root_envelope_B_squared': B * B,         # = p^{1/3}
        'sixth_root_envelope_B': B,                    # = p^{1/6}
        'sqrt_r_trial__budget_per_relation': sqrt_r,    # worst-case (full r trial)
        'projected_factor_base_op_estimate': V_size * sqrt_r,
        'projected_relation_budget_at_B2': B * B,      # oracle envelope
        'projected_relation_budget_full_p': p,         # brute-force 6-SUM
        'projected_LA_op_estimate': V_size * V_size * int(log_p),  # dense F_r
        'projected_target_decode_budget_B2': B * B,    # oracle envelope
    }


def main():
    verified = json.load(open(VERIFIED))['verified_curves']
    toy_agg = json.load(open(TOY_AGG))
    toy_total = toy_agg['op_totals']

    # Per-curve toy observations (from runs/catalog_toy_uniform_*.json)
    runs_dir = RUNS
    per_curve = []
    for c in verified:
        label = c['lmfdb_label']
        per_curve_path = os.path.join(runs_dir, f'catalog_toy_uniform_p{c["p"]}_{label.split(".")[-1]}.json')
        if not os.path.exists(per_curve_path):
            continue
        p_data = json.load(open(per_curve_path))
        per_curve.append({
            'lmfdb_label': label,
            'p': c['p'],
            'r': c['r'],
            'toy_obs': {
                'factor_base': p_data.get('factor_base', {}),
                'relations': p_data.get('relations', {}),
                'linear_algebra': p_data.get('linear_algebra', {}),
                'target_decode': p_data.get('target_decode', {}),
            },
            'verdict': p_data.get('target_decode', {}).get('verdict'),
            'B_min': p_data.get('B_min_for_|V|>=8'),
            '|V|': p_data.get('|V|'),
            'n_relations': p_data.get('n_relations'),
        })

    # Campaign-scale projection at p = 2^128
    p_camp = 2 ** 128
    proj = project_at_p(p_camp)
    # also a smaller projection at p = 2^32 for sanity
    proj_32 = project_at_p(2 ** 32)

    out = {
        'provenance': {
            'toy_aggregate': TOY_AGG,
            'verified_catalog': VERIFIED,
        },
        'summary': {
            'toy_total_op': toy_total,
            'campaign_scale_p': p_camp,
            'campaign_B_formula': '3 * floor(p**(1/6))',
            'engine_required': 'cube-root decomposition oracle at B² ≈ p^{1/3}',
        },
        'per_curve_toy_obs': per_curve,
        'campaign_inflation_factor': {
            'B_toy_to_B_campaign_ratio': proj_32['B_campaign'] / max(1, 6),
            'log2_p_ratio_log2_p_camp': 128 // 32,
        },
        'campaign_scale_p_2_32_projection': proj_32,
        'campaign_scale_p_2_128_projection': proj,
        'oracle_envelope_summary': {
            'rel_budget_at_B2_at_p2_128': proj['projected_relation_budget_at_B2'],
            'rel_budget_at_p_at_p2_128':   proj['projected_relation_budget_full_p'],
            'oracle_speedup_target':       proj['projected_relation_budget_full_p'] // proj['projected_relation_budget_at_B2'],
            'note': 'Oracle speedup target is ~ p^{1-1/3} = p^{2/3} = 2^85 over the brute force 6-SUM',
        },
    }

    p = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/cost_envelope.json'
    with open(p, 'w') as fp:
        json.dump(out, fp, indent=2)
    print(f'wrote {p}')
    # Print brief summary
    print(f"campaign_scale_p_2_128 B={proj['B_campaign']}, B²={proj['projected_relation_budget_at_B2']:,}")
    print(f"oracle speedup target: {out['oracle_envelope_summary']['oracle_speedup_target']:,.0e}")


if __name__ == '__main__':
    main()
