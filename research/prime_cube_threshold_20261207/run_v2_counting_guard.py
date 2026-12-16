#!/usr/bin/env python3
"""Run the existing guarded Lean build and axiom check for the v2 target."""
from pathlib import Path

here = Path(__file__).resolve().parent
original = (here / 'run_row_multiplicity_guard.py').read_text()
changes = {
    "commands = [prefix + ['lake', 'env', 'lean', '-j', '2', str(here / 'row_multiplicity_link.lean')]]":
        "commands = [prefix + ['lake', 'build', 'ECDLPv2.L132_Final'], "
        "prefix + ['lake', 'env', 'lean', '-j', '2', str(here / 'v2_counting_axiom_check.lean')]]",
    'deadline_seconds = 60': 'deadline_seconds = 1800',
    "row_multiplicity_{index}.log": "v2_counting_guard_{index}.log",
    "row_multiplicity_receipt.json": "v2_counting_guard_receipt.json",
}
for old, new in changes.items():
    if original.count(old) != 1:
        raise RuntimeError(f'Expected exactly one guard fragment: {old}')
    original = original.replace(old, new)
exec(compile(original, str(here / 'run_row_multiplicity_guard.py'), 'exec'))
