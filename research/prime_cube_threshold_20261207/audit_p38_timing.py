#!/usr/bin/env python3
"""Compare recorded outer wall time with recorded component intervals."""
import json
from pathlib import Path

here = Path(__file__).resolve().parent
rows = json.loads((here / 'six_p38_sweep_raw.json').read_text())
assert len(rows) == 8
for row in rows:
    assert row['exit_code'] == 0 and not row.get('timeout', False)
    records = [json.loads(line) for line in row['stdout'].splitlines()]
    candidate, = [r for r in records if r['arm'] == 'result']
    bsgs, = [r for r in records if r['arm'] == 'bsgs']
    rhos = [r for r in records if r['arm'] == 'rho']
    assert len(rhos) == 3
    components = (candidate['cold_ms'] + bsgs['cold_ms']
                  + sum(r['cold_ms'] for r in rhos)) / 1000
    outer = row['elapsed_s']
    assert outer >= components
    print(f"seed={row['seed']} B={row['size']} outer_s={outer:.6f} "
          f"components_s={components:.6f} unattributed_s={outer-components:.6f}")
print('PASS: recorded outer intervals exceed the sums; the gap is not independently attributed')
