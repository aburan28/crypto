#!/usr/bin/env python3
"""Run cargo bench; compare against the v36 baseline; emit a snapshot
and exit 0/1 based on a tolerance check.

Called by CI (post-v82).  The 8 sequential runbook gates run before
this; the bench_compare runs after them.

The baseline numbers come from `runs/bench_baseline.json` (committed
alongside this script) and were measured on rustc 1.93.1, Apple
silicon, opt-level=3, sample size 100 with 3 s warm-up.  Numbers are
in nanoseconds.  The tolerance is set wide enough (~50 %) to absorb
host-specific variance while still catching 2x-or-greater regressions.

If cargo bench fails to run (e.g., the criterion harness has been
broken by a refactor), exit 1 explaining the failure.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RUST_ROOT = os.path.normpath(
    os.path.join(HERE, '..', '..', 'cuberoot_fp_m6_20261206_rust')
)
RUNS_DIR = os.path.normpath(os.path.join(HERE, '..', 'runs'))

BASELINE_PATH = os.path.join(RUNS_DIR, 'bench_baseline.json')
TOLERANCE_PCT = 75  # ±75% (v86: relaxed from ±50%).
                  # Rationale: gh-hosted ubuntu-latest runners are
                  # shared-tenant; CPU/cache state varies between
                  # invocations.  Criterion CV is ~3-5% but the
                  # *between-runner* CV can spike to 20-30% when a
                  # runner is on a busy host segment.  ±50% flags
                  # legitimate cross-runner variance as regressions.
                  # ±75% keeps the v82 goal (catch 2x+ slowdowns)
                  # while passing transient 1.4-1.5x run-to-run noise.
                  # A 2x=+100% slowdown is still flagged.


def load_baseline():
    if not os.path.exists(BASELINE_PATH):
        print(f'bench_baseline.json missing at {BASELINE_PATH}', file=sys.stderr)
        sys.exit(1)
    with open(BASELINE_PATH) as fp:
        d = json.load(fp)
    # Strip metadata keys (anything starting with `_`).
    return {k: v for k, v in d.items() if not k.startswith('_')}


def run_bench():
    """Run `cargo bench --bench cuberoot_fp_m6` and return
    the criterion output directory.  cargo bench always builds
    in release mode -- there is no --release flag (got removed in
    rustc 1.65 / Cargo edition-2021 refresh)."""
    print('Running cargo bench (this may take ~80 s)...', file=sys.stderr)
    res = subprocess.run(
        ['cargo', 'bench', '--bench', 'cuberoot_fp_m6'],
        capture_output=True, text=True, timeout=600, cwd=RUST_ROOT,
    )
    if res.returncode != 0:
        print('cargo bench FAILED', file=sys.stderr)
        print('--- stdout ---\n' + res.stdout[-2000:], file=sys.stderr)
        print('--- stderr ---\n' + res.stderr[-2000:], file=sys.stderr)
        sys.exit(1)
    target = os.path.join(RUST_ROOT, 'target', 'criterion')
    return target


def parse_bench(target, name):
    """Load estimates.json for a Criterion benchmark.

    Criterion writes per-bench data into
    target/criterion/<bench>/{base,change,new}/estimates.json.
    We use the `new/` subdirectory (the standard single-run output).
    """
    bench_dir = os.path.join(target, name)
    if not os.path.isdir(bench_dir):
        return None
    new_path = os.path.join(bench_dir, 'new', 'estimates.json')
    if not os.path.exists(new_path):
        return None
    with open(new_path) as fp:
        return json.load(fp)


def rustc_version():
    res = subprocess.run(['rustc', '--version'], capture_output=True, text=True)
    return res.stdout.strip()


def main():
    baseline = load_baseline()
    target = run_bench()
    results = {}
    missing = []
    for name in baseline:
        data = parse_bench(target, name)
        if data is None:
            missing.append(name)
            continue
        mean_ns = data['mean']['point_estimate']
        results[name] = mean_ns
    if missing:
        print(f'MISSING bench estimates: {missing}', file=sys.stderr)
        sys.exit(1)

    # Persist snapshot.
    snapshot = {
        'rustc': rustc_version(),
        'tolerance_pct': TOLERANCE_PCT,
        'baseline_ns': {k: v for k, v in baseline.items()},
        'results_ns': results,
        'diff_pct': {
            name: round((results[name] - baseline[name]) / baseline[name] * 100, 2)
            for name in baseline
        },
    }
    snap_path = os.path.join(RUNS_DIR, 'crate_bench_snapshot.json')
    with open(snap_path, 'w') as fp:
        json.dump(snapshot, fp, indent=2)
    print(f'wrote {snap_path}', file=sys.stderr)

    # Compare against baseline.
    #  Only flag positive (slower-than-baseline) diffs as regressions:
    #   criterion's loop optimization for bench_cbrt_u64_u64MAX (above
    #   baseline on rustc 1.96+) caches the constant result, giving
    #   sub-cycle timing -- a pure speedup, not a regression.
    #  Negative diffs (faster than baseline) are always GOOD and do
    #   not block the build.
    print(f'\nBenchmark comparison (regression tolerance +{TOLERANCE_PCT}%):')
    failing_names = []
    for name, baseline_ns in baseline.items():
        actual_ns = results[name]
        diff_pct = snapshot['diff_pct'][name]
        if diff_pct <= TOLERANCE_PCT:
            flag = ''
        else:
            flag = '  <-- REGRESSION (slower)'
            failing_names.append(name)
        print(f'  {name:<30}  baseline={baseline_ns:>9} ns  '
              f'actual={actual_ns:>9.1f} ns  diff={diff_pct:+7.1f}%{flag}')
    if failing_names:
        print(f'\nregression check: REGRESSION ({len(failing_names)} failing)')
        for name in failing_names:
            print(f'  FAIL: {name}')
        sys.exit(1)
    print('\nregression check: OK')
    sys.exit(0)


if __name__ == '__main__':
    main()
