#!/usr/bin/env python3
"""Bounded abstract singular-system control for two upstream toy helpers."""
import hashlib
import importlib.util
import json
import random
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE / 'upstream_fast_ecdlp' / 'scripts' / 'index_calculus' / 'theorem1_planted' / 'impl_b'
SOURCES = {'sparse': ROOT / 'wied.py', 'dense': ROOT / 'pl.py'}
N, Q, M, SEED = 42, 7057, 7, 7


def matrices():
    unshifted = [[int((j - i) % N < M) for j in range(N)] for i in range(N)]
    shifted = [[(unshifted[i][j] - (M if i == j else 0)) % Q
                for j in range(N)] for i in range(N)]
    return unshifted, shifted


def load(name):
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location('upstream_' + name, SOURCES[name])
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def child(name):
    module = load(name)
    _, shifted = matrices()
    if name == 'dense':
        result = module.inv_mat_lv(shifted, Q, 1)
        print(json.dumps({'reported_singular': result is None}))
    else:
        matrix = module.Sparse([[(i, shifted[i][j]) for i in range(N) if shifted[i][j]]
                                for j in range(N)], N)
        rhs = [(-1) % Q if i < M else 0 for i in range(N)]
        result = module.wied_solve(matrix, rhs, Q, random.Random(SEED))
        print(json.dumps({'answer': result}))


if len(sys.argv) == 2:
    child(sys.argv[1])
    raise SystemExit(0)

assert all(Q % d for d in range(2, int(Q**0.5) + 1)) and Q > 4 * N * N > M
unshifted, shifted = matrices()
rhs = [(-1) % Q if i < M else 0 for i in range(N)]
certificate = {'all_unshifted_row_sums_m': all(sum(row) == M for row in unshifted),
               'all_unshifted_rows_have_m_distinct_entries':
                   all(sum(v == 1 for v in row) == M for row in unshifted),
               'all_ones_in_right_kernel': all(sum(row) % Q == 0 for row in shifted),
               'rhs_sum_nonzero': sum(rhs) % Q != 0}
receipt = {'dimension': N, 'field_order': Q, 'row_sum_and_shift': M,
           'timeout_seconds_per_case': 2, 'algebra_certificate': certificate,
           'source_sha256': {name: hashlib.sha256(path.read_bytes()).hexdigest()
                             for name, path in SOURCES.items()}, 'cases': {}}
for name in ('sparse', 'dense'):
    start = time.monotonic()
    try:
        proc = subprocess.run([sys.executable, str(HERE / Path(__file__).name), name],
                              capture_output=True, text=True, timeout=2)
        outcome = {'exit_code': proc.returncode, 'timeout': False}
        if proc.returncode == 0:
            outcome.update(json.loads(proc.stdout))
        else:
            outcome['stderr'] = proc.stderr
    except subprocess.TimeoutExpired:
        outcome = {'exit_code': None, 'timeout': True}
    outcome['elapsed_seconds'] = round(time.monotonic() - start, 3)
    receipt['cases'][name] = outcome
print(json.dumps(receipt, indent=2))
raise SystemExit(not (all(certificate.values()) and receipt['cases']['sparse']['timeout'] and
                      receipt['cases']['dense'].get('reported_singular')))
