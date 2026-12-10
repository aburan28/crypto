#!/usr/bin/env python3
"""Check public sweep parameters without running a discrete-log solver."""
import ast
import json
import math
from pathlib import Path

here = Path(__file__).resolve().parent
raw = json.loads((here / 'six_p38_sweep_raw.json').read_text())
headers = [json.loads(record['stdout'].splitlines()[0]) for record in raw]
assert len(headers) == 8
h0 = headers[0]
keys = ('p', 'n', 'a', 'b', 'gx', 'gy')
assert all(tuple(h[k] for k in keys) == tuple(h0[k] for k in keys) for h in headers)

def prime_by_trial_division(n):
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n) + 1))

p, n, a, b = (h0[k] for k in ('p', 'n', 'a', 'b'))
assert prime_by_trial_division(p) and prime_by_trial_division(n)
assert (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p != 0
for h in headers:
    for x_key, y_key in (('gx', 'gy'), ('qx', 'qy')):
        x, y = h[x_key], h[y_key]
        assert 0 <= x < p and 0 <= y < p
        assert (y*y - x*x*x - a*x - b) % p == 0

# Reuse only the inspected independent affine functions; importing the full
# verifier would execute its unrelated top-level receipt summarization.
ref = here.parent / 'prime_field_leads_20261207' / 'verify_and_summarize.py'
tree = ast.parse(ref.read_text())
functions = [node for node in tree.body if isinstance(node, ast.FunctionDef)
             and node.name in {'add', 'mul'}]
assert {node.name for node in functions} == {'add', 'mul'}
namespace = {}
exec(compile(ast.Module(body=functions, type_ignores=[]), str(ref), 'exec'), namespace)
G = (h0['gx'], h0['gy'])  # Affine, hence not the identity.
assert namespace['mul'](n, G, p, a) is None
# Hasse: |#E - (p+1)| <= 2*sqrt(p). Since the prime n is the exact
# order of G, n divides #E; the interval contains no positive multiple
# other than n. All comparisons below use integers only.
radius = math.isqrt(4 * p)
lower, upper = p + 1 - radius, p + 1 + radius
assert lower <= n <= upper and 2 * n > upper
print('PASS: 8 headers, prime p and n, nonsingular curve, public points on curve')
print(f'PASS: exact point order n and, by Hasse, full curve order n={n}')
