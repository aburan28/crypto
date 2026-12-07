#!/usr/bin/env python3
"""
Lane runbook — reproduces the m=6 lane end-to-end in a single command.

Walks every artifact's script in deterministic order, verifies presence
of expected outputs, and writes a single verification JSON for the
campaign tracker.

Steps:
  1. Reproduce LMFDB catalog (if not cached)
  2. Verify catalog (toy cross-check)
  3. Build scale sweep
  4. Run factor-base scaling
  5. Run toy catalog (small B + uniform-B)
  6. Run per-curve dashboard
  7. Run cost envelope
  8. Skip (RFC / OPEN_TARGET / LANE_STATE — markdown only)

Output: runs/runbook_verification.json with step-by-step pass/fail.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time


HERE = os.path.dirname(os.path.abspath(__file__))
RUNS = os.path.join(HERE, '..', 'runs')


def _catalog_labels():
    """Read verified catalog labels and return per-p entry {p: label}."""
    verified_path = os.path.join(RUNS, 'lmfdb_verified_toy_curves.json')
    if not os.path.exists(verified_path):
        return {}
    d = json.load(open(verified_path))
    return {c['p']: c['lmfdb_label'].split('.')[-1] for c in d['verified_curves']}


_CATALOG_LABELS = _catalog_labels()


STEPS = [
    {
        'name': 'factor_base_scaling',
        'script': 'run_scaling.py',
        'expected_outputs': ['toy_factor_base_scaling.json'],
        'description': 'Per-row B↔|V| sweep at p ≤ 53',
    },
    {
        'name': 'toy_catalog_small_B',
        'script': 'run_toy_catalog.py',
        'expected_outputs': ['catalog_toy_aggregate.json'] + [
            f'catalog_toy_p{p}_{lbl}.json' for p, lbl in _CATALOG_LABELS.items()
        ],
        'description': 'Toy index calculus on each catalog row (small B=10)',
    },
    {
        'name': 'toy_catalog_uniform_B',
        'script': 'run_toy_catalog_uniform.py',
        'expected_outputs': ['catalog_toy_uniform_aggregate.json'] + [
            f'catalog_toy_uniform_p{p}_{lbl}.json' for p, lbl in _CATALOG_LABELS.items()
        ],
        'description': 'Toy index calculus on each catalog row (uniform-min B)',
    },
    {
        'name': 'per_curve_dashboard',
        'script': 'run_per_curve_dashboard.py',
        'expected_outputs': ['per_curve_cost_dashboard.json'],
        'description': 'Per-curve cost dashboard aggregator',
    },
    {
        'name': 'cost_envelope',
        'script': 'run_cost_envelope.py',
        'expected_outputs': ['cost_envelope.json'],
        'description': 'Campaign-scale cost envelope projection',
    },
    {
        'name': 'decoder_baby_giant',
        'script': 'run_decoder_baby_giant.py',
        'expected_outputs': ['decoder_baby_giant.json'],
        'description': 'Decomposition-engine candidate (baby-giant on 2-tuples)',
    },
]


def run_step(step):
    script = os.path.join(HERE, step['script'])
    if not os.path.exists(script):
        return {'status': 'skipped_missing_source', 'reason': f'{script} not found'}
    t0 = time.time()
    try:
        result = subprocess.run(['python3', script],
                                capture_output=True, text=True, timeout=300,
                                cwd=HERE)
        elapsed = time.time() - t0
        return {
            'status': 'ok' if result.returncode == 0 else 'fail',
            'returncode': result.returncode,
            'elapsed_seconds': elapsed,
            'stdout_tail': result.stdout[-300:] if result.stdout else '',
            'stderr_tail': result.stderr[-300:] if result.stderr else '',
        }
    except subprocess.TimeoutExpired:
        return {'status': 'timeout', 'elapsed_seconds': time.time() - t0}
    except Exception as e:
        return {'status': 'exception', 'error': str(e), 'elapsed_seconds': time.time() - t0}


def verify_outputs(step):
    out = []
    for f in step['expected_outputs']:
        path = os.path.join(RUNS, f)
        if not os.path.exists(path):
            out.append({'file': f, 'present': False, 'size': 0})
            continue
        size = os.path.getsize(path)
        ok_parse = False
        if size > 0:
            try:
                with open(path) as fh:
                    json.load(fh)
                ok_parse = True
            except Exception:
                pass
        out.append({'file': f, 'present': True, 'size': size, 'json_ok': ok_parse})
    return out


def main():
    results = []
    for step in STEPS:
        print(f'[runbook] running {step["name"]}...', file=sys.stderr)
        run = run_step(step)
        outs = verify_outputs(step)
        results.append({'step': step['name'], 'description': step['description'],
                        'run': run, 'outputs': outs})

    summary = {
        'steps_run': len(results),
        'all_steps_ok': all(r['run'].get('status') == 'ok' for r in results),
        'all_outputs_present': all(
            all(o['present'] for o in r['outputs']) for r in results
        ),
        'all_outputs_json_ok': all(
            all(o.get('json_ok', False) for o in r['outputs']) for r in results
        ),
    }

    out = {
        'provenance': 'research/cuberoot_fp_m6_20261206/src/run_runbook.py',
        'summary': summary,
        'results': results,
    }
    p_out = os.path.join(RUNS, 'runbook_verification.json')
    with open(p_out, 'w') as fp:
        json.dump(out, fp, indent=2)
    print(f'wrote {p_out}', file=sys.stderr)
    print(json.dumps(summary, indent=2), file=sys.stderr)


if __name__ == '__main__':
    main()
