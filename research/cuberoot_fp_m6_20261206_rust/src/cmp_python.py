#!/usr/bin/env python3
"""
Cross-language comparison: Python toy vs Rust port.

Reads per-row output JSONs from both implementations and emits a
single comparison JSON showing whether they produce matching
verdicts, decoded-outcome structure, and other qualitative fields.

Output: runs/python_vs_rust_comparison.json
"""

from __future__ import annotations

import json
import os
import sys


HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # cuberoot_fp_m6_20261206_rust/
PY_RUNS = os.path.join(ROOT, '..', 'cuberoot_fp_m6_20261206', 'runs')
RS_RUNS = os.path.join(ROOT, 'runs')
OUT = os.path.join(RS_RUNS, 'python_vs_rust_comparison.json')


def load_or_none(path):
    if not os.path.exists(path):
        return None
    return json.load(open(path))


def main():
    rows = []
    mapping = [
        ('1.13.f', 'p13_f'),
        ('1.19.ah', 'p19_ah'),
        ('1.29.ab', 'p29_ab'),
        ('1.37.ab', 'p37_ab'),
        ('1.41.f', 'p41_f'),
        ('1.47.l', 'p47_l'),
        ('1.53.h', 'p53_h'),
    ]
    for label, key in mapping:
        py = load_or_none(os.path.join(PY_RUNS, f'catalog_toy_uniform_{key}.json'))
        rs = load_or_none(os.path.join(RS_RUNS, f'rust_catalog_toy_uniform_{key}.json'))
        if py is None or rs is None:
            rows.append({'lmfdb_label': label, 'available': False,
                         'python': py is not None, 'rust': rs is not None})
            continue
        # Compare qualitative outcomes
        py_decoded = bool(py.get('target_decode', {}).get('decode_outcome'))
        rs_decoded = bool(rs.get('target_decode', {}).get('decode_outcome'))
        py_verdict = py.get('target_decode', {}).get('verdict')
        rs_verdict = rs.get('target_decode', {}).get('verdict')
        py_kT = py.get('target_decode', {}).get('kT_recovered')
        rs_kT = rs.get('target_decode', {}).get('kT_recovered')
        # Also compare scalar-prep op counts
        py_fb = py.get('factor_base', {}).get('ops', {})
        rs_fb = rs.get('factor_base', {}).get('ops', {})
        py_rel = py.get('relations', {}).get('ops', {})
        rs_rel = rs.get('relations', {}).get('ops', {})
        py_dec = py.get('target_decode', {}).get('scalar_prep_ops', {})
        rs_dec = rs.get('target_decode', {}).get('scalar_prep_ops', {})
        # Byte-equality on stable fields (RNG-driven fields like kT_recovered
        # and decode_outcome are kept in qualitative-match above).
        BYTE_FIELDS = [
            'lmfdb_label', 'lmfdb_trace_t',
            'p', 'a', 'b', 'r',
            'B', '|V|',
            'B_min_for_|V|>=8', '|V|at_B_min',
            'cube_root_envelope_p^1/3',
            'n_relations',
        ]
        byte_diffs = []
        for f in BYTE_FIELDS:
            py_v = py.get(f)
            rs_v = rs.get(f)
            if py_v != rs_v:
                byte_diffs.append({'field': f, 'python': py_v, 'rust': rs_v})
        rows.append({
            'lmfdb_label': label,
            'available': True,
            'match_verdict': py_verdict == rs_verdict,
            'match_decoded': py_decoded == rs_decoded,
            'match_kT': py_kT == rs_kT,
            'match_byte_fields': len(byte_diffs) == 0,
            'n_byte_diffs': len(byte_diffs),
            'byte_diffs': byte_diffs,
            'python': {
                'B': py.get('B'),
                '|V|': py.get('|V|'),
                'n_relations': py.get('n_relations'),
                'verdict': py_verdict,
                'decoded': py_decoded,
                'kT_recovered': py_kT,
                'fb_add': py_fb.get('add', 0),
                'fb_mul': py_fb.get('mul', 0),
                'rel_add': py_rel.get('add', 0),
                'rel_mul': py_rel.get('mul', 0),
                'dec_add': py_dec.get('add', 0),
                'dec_mul': py_dec.get('mul', 0),
            },
            'rust': {
                'B': rs.get('B'),
                '|V|': rs.get('|V|'),
                'n_relations': rs.get('n_relations'),
                'verdict': rs_verdict,
                'decoded': rs_decoded,
                'kT_recovered': rs_kT,
                'fb_add': rs_fb.get('add', 0),
                'fb_mul': rs_fb.get('mul', 0),
                'rel_add': rs_rel.get('add', 0),
                'rel_mul': rs_rel.get('mul', 0),
                'dec_add': rs_dec.get('add', 0),
                'dec_mul': rs_dec.get('mul', 0),
            },
        })

    n_match_verdict = sum(1 for r in rows if r.get('available') and r.get('match_verdict'))
    n_match_decoded = sum(1 for r in rows if r.get('available') and r.get('match_decoded'))
    n_match_byte = sum(1 for r in rows if r.get('available') and r.get('match_byte_fields'))
    n_rows = sum(1 for r in rows if r.get('available'))

    out = {
        'provenance': 'research/cuberoot_fp_m6_20261206_rust/src/cmp_python.py',
        'n_rows': n_rows,
        'n_match_verdict': n_match_verdict,
        'n_match_decoded': n_match_decoded,
        'n_match_byte_fields': n_match_byte,
        'byte_fields': [
            'lmfdb_label', 'lmfdb_trace_t',
            'p', 'a', 'b', 'r',
            'B', '|V|',
            'B_min_for_|V|>=8', '|V|at_B_min',
            'cube_root_envelope_p^1/3',
            'n_relations',
        ],
        'rows': rows,
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, 'w') as fp:
        json.dump(out, fp, indent=2)
    print(f'wrote {OUT}')
    print(f'matched verdict: {n_match_verdict}/{n_rows}; matched decoded: {n_match_decoded}/{n_rows}; byte-fields all good: {n_match_byte}/{n_rows}')


if __name__ == '__main__':
    main()
