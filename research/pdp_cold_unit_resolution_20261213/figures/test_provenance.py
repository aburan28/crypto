#!/usr/bin/env python3
"""Prospective validator tests for the provenance predicate of analyze.py.

Owner review 2026-12-12 found the original predicate (a nested `zip` over
`per_target` and `arms`) silently accepted a wrong input hash, truncated rows,
empty arm lists and an empty panel, and reproduced all four in deterministic
metadata fixtures. These tests pin the repaired predicate against the same
cases and against a missing predecessor cell, on synthetic metadata only: no
curve, no field arithmetic, no measurement is involved.

Run: python3 figures/test_provenance.py
"""
import copy
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('analyze', os.path.join(HERE, 'analyze.py'))
analyze = importlib.util.module_from_spec(spec)
sys.modules['analyze'] = analyze
spec.loader.exec_module(analyze)          # running it also regenerates the summary
check = analyze.check_provenance
MERGED = analyze.MERGED


def arm(h, adds, glc):
    return {'found': True, 'verified': True, 'adds': adds, 'glc': glc, 'pc': 1,
            'membership_pc': 0, 'wit_hash': h}


def fixtures(n_targets=3):
    """A cell of this study and the predecessor cell it must reproduce."""
    mine, theirs = [], []
    for t in range(n_targets):
        eight, four = [], []
        for k in range(8):
            h = f'wit{t}_{k // 2}'            # a merged arm and its twin share a witness
            eight.append(arm(h, 10 * (k // 2), 20 * (k // 2)))
        for j in range(4):
            four.append(arm(f'wit{t}_{j}', 10 * j, 20 * j))
        mine.append({'input_hash': f'in{t}', 'arms': eight})
        theirs.append({'input_hash': f'in{t}', 'arms': four})
    cell = {'p': 1, 'mult': 4, 'b': 8, 'arms': [f'a{k}' for k in range(8)],
            'split_states': 2, 'per_target': mine,
            'median_query_adds': [0, 0, 10, 10, 20, 20, 30, 30],
            'median_query_glc': [0, 0, 20, 20, 40, 40, 60, 60],
            'median_query_pc': [1, 1, 1, 1, 1, 1, 1, 1],
            'identity_ok': True, 'invariance_ok': True, 'parity_ok': True}
    pred = {'per_target': theirs,
            'median_query_adds': [cell['median_query_adds'][i] for i in MERGED],
            'median_query_glc': [cell['median_query_glc'][i] for i in MERGED],
            'median_query_pc': [cell['median_query_pc'][i] for i in MERGED]}
    return cell, pred


def main():
    failures = []

    def expect(name, problems, want_ok):
        ok = not problems
        if ok != want_ok:
            failures.append(f'{name}: expected {"accept" if want_ok else "reject"}, '
                            f'got {"accept" if ok else "reject: " + "; ".join(problems)}')
        else:
            print(f'  {"accepts" if ok else "rejects"}  {name}')

    cell, pred = fixtures()
    expect('a faithful cell', check(cell, pred), True)

    c = copy.deepcopy(cell); c['per_target'][1]['input_hash'] = 'different'
    expect('a wrong input hash (panels are not the same targets)', check(c, pred), False)

    c = copy.deepcopy(cell); c['per_target'] = c['per_target'][:1]
    expect('a truncated panel', check(c, pred), False)

    p = copy.deepcopy(pred); p['per_target'] = p['per_target'][:1]
    expect('a truncated predecessor panel', check(cell, p), False)

    c = copy.deepcopy(cell); c['per_target'][0]['arms'] = []
    expect('an empty arm list', check(c, pred), False)

    p = copy.deepcopy(pred); p['per_target'][0]['arms'] = []
    expect('an empty predecessor arm list', check(cell, p), False)

    c = copy.deepcopy(cell); c['per_target'] = []
    p = copy.deepcopy(pred); p['per_target'] = []
    expect('an empty panel on both sides', check(c, p), False)

    expect('a missing predecessor cell', check(cell, None), False)

    c = copy.deepcopy(cell); c['per_target'][2]['arms'][2]['wit_hash'] = 'tampered'
    expect('a tampered witness hash on a merged arm', check(c, pred), False)

    c = copy.deepcopy(cell); c['per_target'][0]['arms'][4]['adds'] = 999
    expect('tampered arithmetic on a merged arm', check(c, pred), False)

    c = copy.deepcopy(cell); c['median_query_pc'][2] = 12345
    expect('a median that differs from the predecessor', check(c, pred), False)

    c = copy.deepcopy(cell); del c['split_states']
    expect('a cell missing a required key', check(c, pred), False)

    c = copy.deepcopy(cell); c['arms'] = c['arms'][:6]
    expect('a cell declaring the wrong number of arms', check(c, pred), False)

    if failures:
        print('\nFAILED:')
        for f in failures:
            print(' ', f)
        sys.exit(1)
    print('\nall provenance predicate tests pass')


if __name__ == '__main__':
    main()
