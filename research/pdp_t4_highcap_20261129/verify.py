#!/usr/bin/env python3
"""Independent group-law and archive replay for the frozen p12289 screen."""

import csv
import hashlib
import json
import sys
from pathlib import Path


P, A, B, R = 12289, 2, 28, 12373


def add(pnt, qnt):
    if pnt is None:
        return qnt
    if qnt is None:
        return pnt
    x1, y1 = pnt
    x2, y2 = qnt
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    slope = ((3 * x1 * x1 + A) * pow(2 * y1, -1, P) if pnt == qnt
             else (y2 - y1) * pow((x2 - x1) % P, -1, P)) % P
    x3 = (slope * slope - x1 - x2) % P
    return x3, (slope * (x1 - x3) - y1) % P


def mul(pnt, k):
    out = None
    while k:
        if k & 1:
            out = add(out, pnt)
        pnt = add(pnt, pnt)
        k >>= 1
    return out


def base(t):
    squares = {}
    for y in range(P):
        squares.setdefault(y * y % P, []).append(y)
    points, columns, signs = [], [], []
    for x in range(1, P):
        if pow(x, 1 << t, P) != 1:
            continue
        ys = squares.get((x**3 + A * x + B) % P, [])
        if not ys:
            continue
        col = max(columns, default=-1) + 1
        for j, y in enumerate(sorted(ys)):
            points.append((x, y))
            columns.append(col)
            signs.append(1 if j == 0 else -1)
    return points, columns, signs, max(columns, default=-1) + 1


def reachable(points):
    pair = [add(u, v) for u in points for v in points]
    return {add(u, v) for u in pair for v in pair}


def run(root):
    checksums = (root / 'SHA256SUMS').read_text().splitlines()
    for line in checksums:
        digest, relative = line.split('  ', 1)
        assert hashlib.sha256((root / relative).read_bytes()).hexdigest() == digest
    records = list(csv.DictReader((root / 'flow.tsv').open(), delimiter='\t'))
    assert len(records) == 9
    cases = [(t, order, kind) for order in ('uuqq', 'qquu', 'uquq')
             for t, kind in ((3, 'cancel'), (4, 'cancel'), (4, 'scalar'))]
    bases = {t: base(t) for t in (3, 4)}
    supports = {t: reachable(bases[t][0]) for t in (3, 4)}
    completed = timed_out = 0
    qualifying = []
    for record, (t, order, kind) in zip(records, cases):
        name = f'p12289-t{t}-m4-pairlift-{order}-{kind}-0'
        assert record['cap'] == '64000000' and record['case'] == name
        path = root / 'cap64000000/cases' / f'{name}.json'
        resource = dict(line.split('=', 1) for line in
                        path.with_suffix('.resource').read_text().splitlines())
        wall_ns = int(resource['wall_ns'])
        code = int(record['exit_code'])
        if code == 124:
            assert not path.read_bytes()
            assert 59_000_000_000 <= wall_ns <= 65_000_000_000
            timed_out += 1
            continue
        assert code == 0
        x = json.loads(path.read_text())
        points, columns, signs, width = bases[t]
        assert (x['schema'], x['p'], x['a'], x['b'], x['r'], x['t'], x['m']) == (
            'pdp-t4-highcap-cold/v1', P, A, B, R, t, 4)
        assert (x['kind'], x['pair_order'], x['max_nnz_cap']) == (kind, order, 64000000)
        assert (x['base_points'], x['base_columns']) == (len(points), width)
        target = tuple(x['target'])
        if kind == 'cancel':
            assert target == mul(points[0], 2)
        truth = target in supports[t]
        assert x['truth'] is truth and x['witness_ok'] is True
        witness = x['witness']
        assert (witness is not None) is truth
        if witness is not None:
            assert len(witness) == 4 and all(0 <= i < len(points) for i in witness)
            total = None
            row = [0] * width
            for i in witness:
                total = add(total, points[i])
                row[columns[i]] = (row[columns[i]] + signs[i]) % R
            assert total == target
            if kind != 'cancel':
                assert x['rank_coefficients'] == row
        flags = x['stop_flags']
        censored = (x['solver']['budget_exceeded'] != 0 or flags['timed_out']
                    or flags['oversize'] or flags['pairs_above_bound'] != 0)
        assert x['status'] == ('exact_with_solver_censoring' if censored else 'exact')
        if t == 4 and kind == 'cancel' and truth and not censored:
            qualifying.append(order)
        completed += 1
    decision = json.loads((root / 'decision.json').read_text())
    assert len(decision['screen']) == 3
    assert all(entry['qualifies'] is False for entry in decision['screen'])
    assert decision['chosen_order'] == (qualifying[0] if qualifying else None)
    assert decision['chosen_cap'] == (64000000 if qualifying else None)
    rank = json.loads((root / 'rank.json').read_text())
    if not qualifying:
        assert rank['status'] == 'not_triggered'
    else:
        raise AssertionError('rank panel needs a separate independent replay')
    return {'schema': 'pdp-t4-highcap-independent-replay/v1',
            'cells': len(records), 'completed': completed, 'process_timeouts': timed_out,
            't3_columns': bases[3][3], 't4_columns': bases[4][3],
            'qualifying_t4_orders': qualifying, 'hashed_files': len(checksums),
            'status': 'pass'}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
