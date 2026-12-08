#!/usr/bin/env python3
"""
Lane runbook - reproducible on both Python and Rust ports.

Walks every artifact's script in deterministic order, verifies presence
of expected outputs, and writes a single verification JSON for the
campaign tracker.

Steps (Python + Rust + comparison):
  1. Python: factor_base_scaling, toy_catalog, per-curve dashboard,
     cost envelope, decoder_baby_giant.
  2. Rust port: 8 sequential gates inside `run_rust_step`.
       (a) cargo build --release                 (gate 1: build clean)
       (b) cargo test --release                  (gate 2: 14+8+1 tests)
       (c) cargo clippy -- -D warnings           (gate 3: 0 clippy lints)
       (d) cargo fmt --check                     (gate 4: formatting)
       (e) cargo bench --no-run                  (gate 5: bench harness
                                                  compiles; full bench
                                                  measurements deferred
                                                  to developer workflow)
       (f) cargo doc --release --no-deps         (gate 6: rustdoc clean)
       (g) cargo audit --no-fetch                (gate 7: advisory-db
                                                  scan; skipped if
                                                  cargo-audit not on PATH)
       (h) ./target/release/run_toy_catalog      (gate 8: 7/7 verified_eq)
  3. Cross-language comparison: cmp_python.py reads both runs, writes
     research/cuberoot_fp_m6_20261206_rust/runs/python_vs_rust_comparison.json.

Output: runs/runbook_verification.json with step-by-step pass/fail,
including the per-gate status of the rust_runner step.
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
        'description': 'Per-row B<->|V| sweep at p <= 53',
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
    {
        'name': 'python_unit_tests',
        'kind': 'python_unit_tests',
        'description': 'Pytest structural tests on src/curve.py + src/solver.py',
    },
    {
        'name': 'rust_runner',
        'kind': 'rust_runner',
        'description': 'Rust port: cargo build --release + run_toy_catalog',
    },
    {
        'name': 'python_vs_rust_comparison',
        'kind': 'python_vs_rust_comparison',
        'description': 'Cross-language comparison: Python toy vs Rust port',
    },
]


def run_step(step):
    """Run a Python-script step."""
    if not os.path.exists(os.path.join(HERE, step['script'])):
        return {'status': 'skipped_missing_source',
                'reason': f"{step['script']} not found"}
    t0 = time.time()
    try:
        result = subprocess.run(['python3', step['script']],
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
        return {'status': 'exception', 'error': str(e),
                'elapsed_seconds': time.time() - t0}


def run_python_tests_step(_step):
    """Run the lane's pytest test suite (added in v44).

    Discovers tests via `python3 -m pytest tests/ -v` from the
    lane top-level directory (HERE = .../src/, so cwd is HERE/..).
    Skipped silently if `pytest` is not installed (then falls back
    to `python3 tests/test_python_core.py`).  Reports:
    - status: 'ok' if all tests pass, 'fail' if any fail.
    - tests_passed, tests_failed, tests_total.
    - elapsed_seconds.
    """
    lane_root = os.path.normpath(os.path.join(HERE, '..'))
    tests_dir = os.path.join(lane_root, 'tests')
    if not os.path.isdir(tests_dir):
        return {'status': 'skipped_no_tests_dir'}
    t0 = time.time()
    try:
        # Prefer pytest if available; fall back to the runnable
        # `python3 tests/test_python_core.py` path otherwise.
        try:
            r = subprocess.run(['python3', '-m', 'pytest', tests_dir, '-v',
                                '--tb=short'],
                               capture_output=True, text=True, timeout=120,
                               cwd=lane_root)
            used_pytest = True
        except FileNotFoundError:
            r = subprocess.run(['python3',
                                os.path.join(tests_dir, 'test_python_core.py')],
                               capture_output=True, text=True, timeout=120,
                               cwd=lane_root)
            used_pytest = False
        elapsed = time.time() - t0
        # Parse the pytest summary line if we ran pytest.
        passed = failed = total = 0
        if used_pytest and r.returncode == 0:
            # `====== 11 passed in 0.02s ======`
            # Find the line that starts and ends with '='.
            for ln in r.stdout.splitlines():
                s = ln.strip()
                if s.startswith('=') and s.endswith('=') and ' passed' in s:
                    # Pull the leading integer.
                    for token in s.split():
                        if token.isdigit():
                            total = int(token)
                            break
                    break
            # crude but works: count "PASSED" / "FAILED" lines.
            passed = sum(1 for ln in r.stdout.splitlines() if 'PASSED' in ln)
            failed = sum(1 for ln in r.stdout.splitlines() if 'FAILED' in ln)
            if total == 0:
                total = passed + failed
        elif not used_pytest and r.returncode == 0:
            # `11 passed, 0 failed (total: 11)`
            tail = (r.stdout.splitlines() or [''])[-1]
            try:
                # parse "<n> passed, <m> failed (total: N)"
                lhs, rhs = tail.split('(total:')
                p_tok = lhs.split('passed')[0].strip().split()[-1]
                f_tok = lhs.split('passed')[1].split('failed')[0].strip().split()[-1]
                t_tok = rhs.strip().rstrip(')').strip()
                passed = int(p_tok)
                failed = int(f_tok)
                total = int(t_tok)
            except Exception:
                passed = failed = total = 0
        return {
            'status': 'ok' if r.returncode == 0 else 'fail',
            'returncode': r.returncode,
            'used_pytest': used_pytest,
            'tests_passed': passed,
            'tests_failed': failed,
            'tests_total': total,
            'elapsed_seconds': elapsed,
            'stdout_tail': r.stdout[-400:] if r.stdout else '',
            'stderr_tail': r.stderr[-200:] if r.stderr else '',
        }
    except subprocess.TimeoutExpired:
        return {'status': 'timeout', 'elapsed_seconds': time.time() - t0}
    except Exception as e:
        return {'status': 'exception', 'error': str(e),
                'elapsed_seconds': time.time() - t0}


def run_rust_step(_step):
    """Build the Rust port and run its catalog runner."""
    # python src HERE = .../cuberoot_fp_m6_20261206/src/
    # go up two: .../cuberoot_fp_m6_20261206/, then .../research/, then into sister rust dir
    rust_root = os.path.normpath(os.path.join(HERE, '..', '..',
                                                'cuberoot_fp_m6_20261206_rust'))
    if not os.path.exists(os.path.join(rust_root, 'Cargo.toml')):
        return {'status': 'skipped_no_cargo'}
    t0 = time.time()
    log = []
    try:
        b = subprocess.run(['cargo', 'build', '--release', '--locked'],
                            capture_output=True, text=True, timeout=600,
                            cwd=rust_root)
        log.append(('cargo_build', b.returncode,
                     b.stdout[-200:] or '', b.stderr[-200:] or ''))
        if b.returncode != 0:
            return {'status': 'cargo_build_fail',
                    'log': log, 'elapsed_seconds': time.time() - t0}
        # cargo test --release runs the unit + doc + bin tests on the
        # library / main.rs / tests/.  A failure here is a regression
        # in any of those surfaces.  --locked pins the dependency
        # closure to the tracked Cargo.lock (post-v52), preventing
        # version drift between CI and local runs.
        t = subprocess.run(['cargo', 'test', '--release', '--locked'],
                            capture_output=True, text=True, timeout=600,
                            cwd=rust_root)
        log.append(('cargo_test', t.returncode,
                     t.stdout[-200:] or '', t.stderr[-200:] or ''))
        cargo_test_ok = (t.returncode == 0)
        # cargo clippy --release --no-deps --all-targets -- -D warnings
        # runs clippy with strict warnings-as-errors on lib + bin + tests.
        # A failure means a lint regressed.
        cl = subprocess.run(['cargo', 'clippy', '--release',
                              '--no-deps', '--all-targets',
                              '--', '-D', 'warnings'],
                             capture_output=True, text=True, timeout=600,
                             cwd=rust_root)
        log.append(('cargo_clippy', cl.returncode,
                     cl.stdout[-200:] or '', cl.stderr[-200:] or ''))
        clippy_ok = (cl.returncode == 0)
        # cargo fmt --check verifies the source is formatted; a fail
        # means a formatting regression.
        fmt = subprocess.run(['cargo', 'fmt', '--check'],
                             capture_output=True, text=True, timeout=120,
                             cwd=rust_root)
        log.append(('cargo_fmt_check', fmt.returncode,
                     fmt.stdout[-200:] or '', fmt.stderr[-200:] or ''))
        fmt_ok = (fmt.returncode == 0)
        # cargo bench --no-run compiles the benchmark harness (Criterion)
        # but does NOT execute Criterion's measurement loop; that loop
        # takes ~80 s per default warm-up/measurement budget.  A
        # compile-only pass verifies that the bench file remains
        # compilable without paying the ~80 s cost an on-every-run
        # runbook would impose.  Bench measurements are still part of
        # the developer workflow via `cargo bench --bench cuberoot_fp_m6`
        # directly.
        bn = subprocess.run(['cargo', 'bench', '--no-run'],
                             capture_output=True, text=True, timeout=600,
                             cwd=rust_root)
        log.append(('cargo_bench_no_run', bn.returncode,
                     bn.stdout[-200:] or '', bn.stderr[-200:] or ''))
        bench_no_run_ok = (bn.returncode == 0)
        # cargo doc --no-deps generates the doc without re-resolving deps.
        # A fail means a doc-link or rustdoc invariant regressioned.
        doc = subprocess.run(['cargo', 'doc', '--release', '--no-deps'],
                              capture_output=True, text=True, timeout=300,
                              cwd=rust_root)
        log.append(('cargo_doc', doc.returncode,
                     doc.stdout[-200:] or '', doc.stderr[-200:] or ''))
        doc_ok = (doc.returncode == 0)
        r = subprocess.run(['./target/release/run_toy_catalog'],
                            capture_output=True, text=True, timeout=180,
                            cwd=rust_root)
        log.append(('run_toy_catalog', r.returncode,
                     r.stdout[-300:] or '', r.stderr[-300:] or ''))
    except subprocess.TimeoutExpired:
        return {'status': 'timeout', 'log': log,
                'elapsed_seconds': time.time() - t0}
    except Exception as e:
        return {'status': 'exception', 'error': str(e), 'log': log,
                'elapsed_seconds': time.time() - t0}
    outs_dir = os.path.join(rust_root, 'runs')
    expected = {f'rust_catalog_toy_uniform_p{p}_{lbl}.json'
                 for p, lbl in [(13, 'f'), (19, 'ah'), (29, 'ab'),
                                 (37, 'ab'), (41, 'f'), (47, 'l'), (53, 'h')]}
    outs = []
    for f in sorted(expected):
        path = os.path.join(outs_dir, f)
        if os.path.exists(path):
            outs.append({'file': f, 'present': True,
                          'size': os.path.getsize(path),
                          'json_ok': _try_parse(path)})
        else:
            outs.append({'file': f, 'present': False, 'size': 0,
                          'json_ok': False})
    n_ok = sum(1 for o in outs if o['present'] and o['json_ok'])
    # v70: dropped --no-fetch from `cargo audit` invocation.  A fresh
    # CI runner has no advisory-db on disk, so `cargo audit --no-fetch`
    # errors out with `Error: could not read advisory database`
    # (returncode != 0), causing the rust_runner step to report
    # status='partial' even when no advisories are present.  cargo-audit
    # ^0.21 fetches the advisory-db automatically on first use; we
    # want that behaviour so the runbook succeeds in any CI checkout.
    # If the `cargo audit` subcommand is not on PATH, the gate is
    # reported as `audit_skipped: True`, not as a fail.
    try:
        ad = subprocess.run(['cargo', 'audit'],
                             capture_output=True, text=True, timeout=300,
                             cwd=rust_root)
        log.append(('cargo_audit', ad.returncode,
                     ad.stdout[-300:] or '', ad.stderr[-300:] or ''))
        audit_ok = (ad.returncode == 0)
        audit_skipped = False
    except FileNotFoundError:
        log.append(('cargo_audit', -1, '', 'cargo-audit not on PATH'))
        audit_ok = True
        audit_skipped = True
    # "ok" requires: cargo build, cargo test, cargo clippy,
    # cargo fmt --check, cargo bench --no-run, cargo doc --no-deps,
    # cargo audit all passed; run_toy_catalog returned 0;
    # all 7 output JSONs present and parseable.
    if (r.returncode == 0 and n_ok == len(expected)
            and cargo_test_ok and clippy_ok and fmt_ok
            and bench_no_run_ok and doc_ok and audit_ok):
        status = 'ok'
    else:
        status = 'partial'
    # v72: when status != 'ok', surface the FIRST inner gate that
    # returned non-zero (and its stderr) so the v68/v71 failing-step
    # print points straight at the offending gate.  Previously the
    # runbook only stored the LAST subprocess's stderr (run_toy_catalog),
    # which made partial-status diagnostics useless: run_toy_catalog
    # succeeds in CI but one of the 7 cargo invocations before it does
    # not, and CI logs couldn't see which one.
    failing_gate_name = None
    failing_gate_rc = None
    failing_gate_stderr = ''
    if status != 'ok':
        for name, rc, _stdout_tail, stderr_tail in log:
            if rc != 0:
                failing_gate_name = name
                failing_gate_rc = rc
                failing_gate_stderr = stderr_tail
                break
    return {
        'status': status,
        'verified': n_ok,
        'expected': len(expected),
        'cargo_test_passed': cargo_test_ok,
        'clippy_passed': clippy_ok,
        'fmt_passed': fmt_ok,
        'bench_no_run_passed': bench_no_run_ok,
        'doc_passed': doc_ok,
        'audit_passed': audit_ok,
        'audit_skipped': audit_skipped,
        'elapsed_seconds': time.time() - t0,
        'failing_gate': failing_gate_name,
        'failing_gate_returncode': failing_gate_rc,
        'failing_gate_stderr_tail': failing_gate_stderr,
        'stderr_tail': r.stderr[-300:] if r.stderr else '',
        'stdout_tail': r.stdout[-300:] if r.stdout else '',
        'outputs': outs,
    }


def run_comparison_step(_step):
    """Run the cross-language comparison generator."""
    cmp_script = os.path.normpath(os.path.join(HERE, '..', '..',
                                                 'cuberoot_fp_m6_20261206_rust',
                                                 'src', 'cmp_python.py'))
    if not os.path.exists(cmp_script):
        return {'status': 'skipped_no_cmp'}
    t0 = time.time()
    try:
        r = subprocess.run(['python3', cmp_script],
                            capture_output=True, text=True, timeout=60,
                            cwd=os.path.dirname(cmp_script))
        elapsed = time.time() - t0
        out_path = os.path.normpath(os.path.join(HERE, '..', '..',
                                                  'cuberoot_fp_m6_20261206_rust',
                                                  'runs',
                                                  'python_vs_rust_comparison.json'))
        present = os.path.exists(out_path)
        return {
            'status': 'ok' if (r.returncode == 0 and present) else 'fail',
            'returncode': r.returncode,
            'output_present': present,
            'elapsed_seconds': elapsed,
            'stdout_tail': r.stdout[-300:] if r.stdout else '',
            'stderr_tail': r.stderr[-300:] if r.stderr else '',
        }
    except subprocess.TimeoutExpired:
        return {'status': 'timeout', 'elapsed_seconds': time.time() - t0}
    except Exception as e:
        return {'status': 'exception', 'error': str(e),
                'elapsed_seconds': time.time() - t0}


def _try_parse(path):
    try:
        with open(path) as fh:
            json.load(fh)
        return True
    except Exception:
        return False


def verify_outputs(step):
    out = []
    for f in step['expected_outputs']:
        path = os.path.join(RUNS, f)
        if not os.path.exists(path):
            out.append({'file': f, 'present': False, 'size': 0, 'json_ok': False})
            continue
        size = os.path.getsize(path)
        out.append({'file': f, 'present': True, 'size': size,
                     'json_ok': _try_parse(path)})
    return out


def main():
    results = []
    for step in STEPS:
        kind = step.get('kind', 'python')
        print(f'[runbook] running {step["name"]} ({kind})...', file=sys.stderr)
        if kind == 'python':
            run = run_step(step)
            outs = verify_outputs(step)
        elif kind == 'rust_runner':
            run = run_rust_step(step)
            outs = run.pop('outputs', [])
        elif kind == 'python_vs_rust_comparison':
            run = run_comparison_step(step)
            outs = []
        elif kind == 'python_unit_tests':
            run = run_python_tests_step(step)
            outs = []
        else:
            run = {'status': 'unknown_kind', 'kind': kind}
            outs = []
        results.append({'step': step['name'], 'description': step['description'],
                        'kind': kind,
                        'run': run, 'outputs': outs})

    def step_ok(r):
        s = r['run'].get('status', '')
        if r['kind'] == 'rust_runner':
            return s in ('ok', 'skipped_no_cargo', 'skipped_missing_source')
        if r['kind'] == 'python_vs_rust_comparison':
            return s in ('ok', 'skipped_no_cmp')
        if r['kind'] == 'python_unit_tests':
            return s in ('ok', 'skipped_no_tests_dir')
        return s == 'ok'

    summary = {
        'steps_run': len(results),
        'all_steps_ok': all(step_ok(r) for r in results),
        'all_outputs_present': all(
            (r['kind'] == 'python_vs_rust_comparison')
            or (r['kind'] == 'rust_runner')
            or (r['kind'] == 'python_unit_tests')
            or all(o['present'] for o in r['outputs']) for r in results
        ),
        'all_outputs_json_ok': all(
            (r['kind'] == 'python_vs_rust_comparison')
            or (r['kind'] == 'rust_runner')
            or (r['kind'] == 'python_unit_tests')
            or all(o.get('json_ok', False) for o in r['outputs']) for r in results
        ),
    }

    out = {
        'provenance': 'research/cuberoot_fp_m6_20261206/src/run_runbook.py',
        'summary': summary,
        'rust_runner_step': next(
            (r for r in results if r['kind'] == 'rust_runner'), None),
        'comparison_step': next(
            (r for r in results if r['kind'] == 'python_vs_rust_comparison'),
            None),
        'results': results,
    }
    p_out = os.path.join(RUNS, 'runbook_verification.json')
    with open(p_out, 'w') as fp:
        json.dump(out, fp, indent=2)
    print(f'wrote {p_out}', file=sys.stderr)
    print(json.dumps(summary, indent=2), file=sys.stderr)
    # v68: print each failing step's name + kind + status before exit.
    # This surfaces the diagnostic when an inner gate (a python script,
    # pytest, cargo-audit, etc.) flaps silently under `set -euo pipefail`,
    # making CI's GH Actions log point straight at the failing step
    # instead of just "Process completed with exit code 1".
    def step_ok(r):
        s = r['run'].get('status', '')
        if r['kind'] == 'rust_runner':
            return s in ('ok', 'skipped_no_cargo', 'skipped_missing_source')
        if r['kind'] == 'python_vs_rust_comparison':
            return s in ('ok', 'skipped_no_cmp')
        if r['kind'] == 'python_unit_tests':
            return s in ('ok', 'skipped_no_tests_dir')
        return s == 'ok'
    failing = [r for r in results if not step_ok(r)]
    if failing:
        print('[runbook] failing step(s):', file=sys.stderr)
        for r in failing:
            run = r.get('run', {})
            # v72: rust_runner steps set `failing_gate` per-gate in the
            # inner cargo invocations; surface that too so the next CI
            # failure points at the exact subprocess inside the rust_runner.
            extra = ''
            fg = run.get('failing_gate')
            if fg:
                extra += f"  failing_gate={fg!r} rc={run.get('failing_gate_returncode')} "
                fg_stderr = run.get('failing_gate_stderr_tail') or ''
                if fg_stderr:
                    extra += f"failing_gate_stderr={fg_stderr[:600]!r}"
            print(f"  - step={r['step']} kind={r['kind']} "
                  f"status={run.get('status')!r} "
                  f"returncode={run.get('returncode', 'n/a')} "
                  f"stderr_tail={(run.get('stderr_tail') or '')[:600]!r}"
                  f"{extra}",
                  file=sys.stderr)
    # Exit non-zero if any step reported a status other than 'ok' (or
    # its kind-specific skip sentinel).  The 8 sequential gates workflow
    # step relies on `set -euo pipefail`, so the script must propagate
    # failure to its exit code; otherwise the workflow's downstream
    # `assert rust_runner.run.all gates pass` step would have to catch
    # the discrepancy between script exit 0 (always) and JSON status
    # 'partial' (sometimes).  After v67, the upstream `8 sequential gates`
    # step fails first when an inner gate flaps.
    rr = next((r for r in results if r.get('kind') == 'rust_runner'), None)
    runner_ok = (
        rr is not None and rr.get('run', {}).get('status') == 'ok'
    )
    if summary['all_steps_ok'] and runner_ok:
        sys.exit(0)
    else:
        sys.exit(1)


if __name__ == '__main__':
    main()
