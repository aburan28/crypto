"""
Per-curve cost dashboard.

Aggregates the toy cost ledger (from runs/catalog_toy_uniform_*.json)
and per-phase campaign-scale projections (from runs/cost_envelope.json)
into a single dashboard JSON.

Output: runs/per_curve_cost_dashboard.json
  Columns:
    lmfdb_label, p, r
    toy: factor_base_add/mul, relation_add/mul, LA_add/mul, decode_add/mul
    toy: verdict (verified_eq / no_decode / killed)
    campaign_projection_at_p_2_128:
      B_campaign, mean_V_size
      LA cost (fits envelope)
      factor-base BSGS cost (above envelope)
      relation/target-decode oracle speedup target
"""
from __future__ import annotations

import json
import math
import os
import sys


VERIFIED = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/lmfdb_verified_toy_curves.json'
COST_ENV = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/cost_envelope.json'
RUNS = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs'


def main():
    verified = json.load(open(VERIFIED))['verified_curves']
    cost = json.load(open(COST_ENV))
    proj = cost['campaign_scale_p_2_128_projection']

    rows = []
    for c in verified:
        label = c['lmfdb_label']
        per_curve_path = os.path.join(RUNS, f'catalog_toy_uniform_p{c["p"]}_{label.split(".")[-1]}.json')
        if not os.path.exists(per_curve_path):
            continue
        p_data = json.load(open(per_curve_path))
        fb = p_data.get('factor_base', {}).get('ops', {})
        rel = p_data.get('relations', {}).get('ops', {})
        la = p_data.get('linear_algebra', {}).get('ops', {})
        dec = p_data.get('target_decode', {}).get('scalar_prep_ops', {})
        verdict = p_data.get('target_decode', {}).get('verdict', 'no_decode')

        n_rel = p_data.get('n_relations', 0)
        n_V = p_data.get('|V|', 0)
        # toy cube-root envelope for this curve (B² = B_min^2)
        B_min = p_data.get('B_min_for_|V|>=8', 0)
        env_cur = (B_min * B_min) if B_min else None

        rows.append({
            'lmfdb_label': label,
            'p': c['p'],
            'r': c['r'],
            'B_min': B_min,
            '|V|': n_V,
            'n_relations': n_rel,
            'toy': {
                'factor_base_add': fb.get('add', 0),
                'factor_base_mul': fb.get('mul', 0),
                'relation_add': rel.get('add', 0),
                'relation_mul': rel.get('mul', 0),
                'LA_add': la.get('add', 0),
                'LA_mul': la.get('mul', 0),
                'target_decode_add': dec.get('add', 0),
                'target_decode_mul': dec.get('mul', 0),
                'cube_root_envelope_B^2_at_toy': env_cur,
                'verdict': verdict,
            },
            'campaign_projection_at_p_2_128': {
                'B_campaign': proj['B_campaign'],
                'mean_V_size': proj['mean_V_size'],
                'LA_fits_envelope': proj['projected_LA_op_estimate'] < proj['cube_root_envelope_B_squared'],
                'factor_base_BSGS_exceeds_envelope': proj['projected_factor_base_op_estimate'] > proj['cube_root_envelope_B_squared'],
                'oracle_speedup_factor': proj['projected_relation_budget_full_p'] // proj['projected_relation_budget_at_B2'],
            },
        })

    summary = {
        'provenance': {'verified': VERIFIED, 'cost_env': COST_ENV},
        'n_catalog_rows': len(rows),
        'n_verified_eq': sum(1 for r in rows if r['toy']['verdict'] == 'verified_eq'),
        'n_no_decode': sum(1 for r in rows if r['toy']['verdict'] == 'no_decode'),
        'n_killed': sum(1 for r in rows if r['toy']['verdict'] == 'killed'),
        'n_mismatch': sum(1 for r in rows if r['toy']['verdict'] == 'MISMATCH'),
    }

    out = {'summary': summary, 'rows': rows}
    p = '/Volumes/SSD990/llm/tmp/opencode/crypto-d3log/research/cuberoot_fp_m6_20261206/runs/per_curve_cost_dashboard.json'
    with open(p, 'w') as fp:
        json.dump(out, fp, indent=2)
    print(f'wrote {p}')
    print(f'summary: {summary}')


if __name__ == '__main__':
    main()
