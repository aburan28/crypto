#!/usr/bin/env python3
"""Bound a nonzero-input lifting control for two upstream linear-algebra toys."""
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
N, Q, LEVELS, SEED = 42, 7057, 2, 7


def child(name):
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location('upstream_toy', SOURCES[name])
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    rhs = [1] + [0] * (N - 1)
    solve_name = 'wiedemann_solve_modl' if name == 'a' else 'wied_solve'
    original = getattr(module, solve_name)

    def observe(matrix, vector, field, rng):
        print(json.dumps({'rhs_zero': not any(vector)}), file=sys.stderr, flush=True)
        return original(matrix, vector, field, rng)

    setattr(module, solve_name, observe)
    if name == 'a':
        result, _ = module.dixon_solve([{i: 1} for i in range(N)], N, rhs,
                                        Q, LEVELS, random.Random(SEED))
    else:
        matrix = module.Sparse([[(i, 1)] for i in range(N)], N)
        result = module.dixon(matrix, rhs, Q, LEVELS, random.Random(SEED))
    print(json.dumps({'answer': result, 'rhs': rhs}))


if len(sys.argv) == 2:
    child(sys.argv[1])
    raise SystemExit(0)

assert all(Q % d for d in range(2, int(Q**0.5) + 1)) and Q > 4 * N * N
receipt = {'dimension': N, 'field_order': Q, 'lifting_levels': LEVELS,
           'seed': SEED, 'timeout_seconds_per_case': 2,
           'source_sha256': {name: hashlib.sha256(path.read_bytes()).hexdigest()
                             for name, path in SOURCES.items()}, 'cases': {}}
for name in ('b', 'a'):
    start = time.monotonic()
    try:
        proc = subprocess.run([sys.executable, str(HERE / Path(__file__).name), name],
                              capture_output=True, text=True, timeout=2)
        outcome = {'exit_code': proc.returncode, 'timeout': False}
        if proc.returncode == 0:
            data = json.loads(proc.stdout)
            outcome['verified_identity_solution'] = data['answer'] == data['rhs']
        else:
            outcome['stderr'] = proc.stderr
        events = proc.stderr
    except subprocess.TimeoutExpired as exc:
        outcome = {'exit_code': None, 'timeout': True}
        events = exc.stderr or b''
    if isinstance(events, bytes):
        events = events.decode('utf-8', errors='replace')
    outcome['rhs_zero_flags'] = [json.loads(line)['rhs_zero']
                                 for line in events.splitlines() if line.startswith('{')]
    outcome['elapsed_seconds'] = round(time.monotonic() - start, 3)
    receipt['cases'][name] = outcome
print(json.dumps(receipt, indent=2))
raise SystemExit(not (receipt['cases']['b']['timeout'] and
                      receipt['cases']['a'].get('verified_identity_solution') and
                      all(receipt['cases'][name]['rhs_zero_flags'] == [False, True]
                          for name in ('a', 'b'))))
