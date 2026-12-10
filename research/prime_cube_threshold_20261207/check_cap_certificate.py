#!/usr/bin/env python3
"""Check a conditional floor for one displayed upper-bound certificate."""
from pathlib import Path

here = Path(__file__).resolve().parent
constant = 41500529828730765312  # 1/c_7(4), independently checked in Lean.
assert str(constant) in (here / 'coverage_constants.lean').read_text()
assert 7 >= 2 and max(12 * 7, 300) == 300
f_floor = 300 // 2  # On the paper's good-model event, f >= X/2.
cap_floor = 2 * (f_floor + 12) * constant
assert cap_floor == 13446171664508767961088
certificate_scale = cap_floor**3
assert 2**220 <= certificate_scale < 2**221
print('minimum stated good-model cap =', cap_floor, 'draws')
print('cube of cap =', certificate_scale)
print('PASS: integer certificate comparison only; no actual runtime lower bound')
