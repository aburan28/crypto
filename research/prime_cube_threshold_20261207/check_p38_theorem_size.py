#!/usr/bin/env python3
"""Check a published size hypothesis using exact integer arithmetic."""
import json
from pathlib import Path

here = Path(__file__).resolve().parent
raw = json.loads((here / 'six_p38_sweep_raw.json').read_text())
assert len(raw) == 8
p = raw[0]['p']
assert all(row['p'] == p for row in raw)
assert p == 274877906899

for m in (5, 6, 7):
    # The benchmark lies below 301^m in each of these cases.
    lo, hi = 0, 301
    assert p < hi**m
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**m <= p:
            lo = mid
        else:
            hi = mid
    assert lo**m <= p < (lo + 1)**m
    required = max(12*m, 300)
    assert (lo >= required) == (p >= required**m)
    print(f'm={m} floor_root={lo} required={required} '
          f'size_hypothesis={lo >= required} integer_p_floor={required**m}')
print('PASS: exact theorem-size checks; these are not performance crossovers')
