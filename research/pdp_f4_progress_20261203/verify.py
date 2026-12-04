#!/usr/bin/env python3
"""Independent curve and progress replay for the fixed two-cell probe."""

import csv
import hashlib
import json
import sys
from pathlib import Path


P, A, B, R = 12289, 2, 28, 12373
PHASES = {'step_start', 'rows_ready', 'reducer_start', 'reducer',
          'residue_start', 'residue', 'eliminate_done'}


def add(u, v):
    if u is None:
        return v
    if v is None:
        return u
    x1, y1 = u
    x2, y2 = v
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    slope = ((3 * x1 * x1 + A) * pow(2 * y1, -1, P) if u == v else
             (y2 - y1) * pow((x2 - x1) % P, -1, P)) % P
    x3 = (slope * slope - x1 - x2) % P
    return x3, (slope * (x1 - x3) - y1) % P


def points(t):
    roots = {}
    for y in range(P):
        roots.setdefault(y * y % P, []).append(y)
    out = []
    for x in range(1, P):
        if pow(x, 1 << t, P) == 1:
            for y in sorted(roots.get((x**3 + A*x + B) % P, [])):
                out.append((x, y))
    return out


def run(root):
    checksums = (root / 'SHA256SUMS').read_text().splitlines()
    for line in checksums:
        digest, rel = line.split('  ', 1)
        assert hashlib.sha256((root / rel).read_bytes()).hexdigest() == digest
    rows = list(csv.DictReader((root / 'flow.tsv').open(), delimiter='\t'))
    assert [int(row['t']) for row in rows] == [3, 4]
    summary = []
    for row in rows:
        t = int(row['t'])
        code = int(row['exit_code'])
        name = f'p12289-t{t}-m4-pairlift-uuqq-cancel'
        stdout = (root / 'cases' / f'{name}.json').read_text()
        stderr = (root / 'cases' / f'{name}.stderr').read_text()
        events = []
        for line in stderr.splitlines():
            assert line.startswith('pdp_f4_progress/v1 '), line
            fields = dict(piece.split('=', 1) for piece in line.split()[1:])
            assert fields['phase'] in PHASES
            assert all(int(fields[k]) >= 0 for k in
                       ('unix_ns', 'step', 'done', 'total', 'cols', 'nnz',
                        'dense_entries', 'muladds'))
            assert int(fields['done']) <= int(fields['total'])
            events.append(fields)
        assert events and int(row['wall_ns']) > 0
        if code == 124:
            assert not stdout
            assert 59_000_000_000 <= int(row['wall_ns']) <= 65_000_000_000
            assert (t, events[-1]['phase'], int(events[-1]['step'])) == (
                4, 'reducer_start', 35)
            assert int(events[-1]['dense_entries']) > 64_000_000
        else:
            assert code == 0
            data = json.loads(stdout)
            base = points(t)
            witness = data['witness']
            assert data['schema'] == 'pdp-f4-progress-cold/v1'
            assert (data['p'], data['a'], data['b'], data['r'], data['t'],
                    data['m']) == (P, A, B, R, t, 4)
            assert data['pair_order'] == 'uuqq'
            assert data['max_nnz_cap'] == 64_000_000
            assert data['base_points'] == len(base)
            assert tuple(data['target']) == add(base[0], base[0])
            assert data['truth'] is True and data['witness_ok'] is True
            if t == 3:
                assert data['status'] == 'exact'
                assert witness == [9, 8, 0, 0]
                assert data['solver']['ops'] == 11_101_882_604
            assert witness is not None and len(witness) == 4
            assert all(0 <= i < len(base) for i in witness)
            total = None
            for i in witness:
                total = add(total, base[i])
            assert total == tuple(data['target'])
        summary.append({'t': t, 'exit_code': code, 'events': len(events),
                        'last_step': int(events[-1]['step']),
                        'last_phase': events[-1]['phase'],
                        'last_cols': int(events[-1]['cols']),
                        'last_nnz': int(events[-1]['nnz']),
                        'last_dense_entries': int(events[-1]['dense_entries'])})
    return {'schema': 'pdp-f4-progress-independent-replay/v1',
            'hashed_files': len(checksums), 'cells': summary, 'status': 'pass'}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
