#!/usr/bin/env python3
"""Check zero-input behavior of two upstream public linear-algebra toys."""
import hashlib
import importlib.util
import json
import random
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE / 'upstream_fast_ecdlp' / 'scripts' / 'index_calculus' / 'theorem1_planted'
SOURCES = {'a': ROOT / 'impl_a' / 'wied_dixon.py', 'b': ROOT / 'impl_b' / 'wied.py'}
N, Q, SEED = 42, 7057, 7


def child(case):
    sys.dont_write_bytecode = True
    implementation = case[0]
    spec = importlib.util.spec_from_file_location('upstream_toy', SOURCES[implementation])
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    rhs = [0] * N
    if case == 'b_nonzero':
        rhs[0] = 1
    if implementation == 'a':
        matrix = module.Sparse([{i: 1} for i in range(N)], N)
        result = module.wiedemann_solve_modl(matrix, rhs, Q, random.Random(SEED))
    else:
        matrix = module.Sparse([[(i, 1)] for i in range(N)], N)
        result = module.wied_solve(matrix, rhs, Q, random.Random(SEED))
    print(json.dumps({'answer': result, 'rhs': rhs}))


if len(sys.argv) == 2:
    child(sys.argv[1])
    raise SystemExit(0)

assert all(Q % d for d in range(2, int(Q**0.5) + 1)) and Q > 4 * N * N
receipt = {'dimension': N, 'field_order': Q, 'seed': SEED,
           'timeout_seconds_per_case': 2,
           'source_sha256': {name: hashlib.sha256(path.read_bytes()).hexdigest()
                             for name, path in SOURCES.items()},
           'cases': {}}
for case in ('b_nonzero', 'b_zero', 'a_zero'):
    start = time.monotonic()
    try:
        proc = subprocess.run([sys.executable, str(HERE / Path(__file__).name), case],
                              capture_output=True, text=True, timeout=2)
        outcome = {'exit_code': proc.returncode, 'timeout': False}
        if proc.returncode == 0:
            data = json.loads(proc.stdout)
            outcome['verified_identity_solution'] = data['answer'] == data['rhs']
        else:
            outcome['stderr'] = proc.stderr
    except subprocess.TimeoutExpired:
        outcome = {'exit_code': None, 'timeout': True}
    outcome['elapsed_seconds'] = round(time.monotonic() - start, 3)
    receipt['cases'][case] = outcome
print(json.dumps(receipt, indent=2))
cases = receipt['cases']
raise SystemExit(not (cases['b_nonzero'].get('verified_identity_solution') and
                      cases['b_zero']['timeout'] and
                      cases['a_zero'].get('verified_identity_solution')))
