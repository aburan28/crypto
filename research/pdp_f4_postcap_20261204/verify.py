#!/usr/bin/env python3
"""Independent curve and progress replay for the fixed post-cap arm."""

import csv
import hashlib
import json
import sys
from pathlib import Path

P, A, B, R = 12289, 2, 28, 12373
PHASES = {'step_start', 'rows_ready', 'reducer_start', 'reducer',
          'residue_start', 'residue', 'eliminate_done', 'stop_oversize',
          'stop_deadline', 'basis_start', 'basis_done', 'f4_returned',
          'snapshot_done'}


def add(u, v):
    if u is None:
        return v
    if v is None:
        return u
    x1, y1 = u
    x2, y2 = v
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    slope = ((3*x1*x1 + A) * pow(2*y1, -1, P) if u == v else
             (y2-y1) * pow((x2-x1) % P, -1, P)) % P
    x3 = (slope*slope - x1 - x2) % P
    return x3, (slope*(x1-x3) - y1) % P


def base(t):
    roots = {}
    for y in range(P):
        roots.setdefault(y*y % P, []).append(y)
    out = []
    for x in range(1, P):
        if pow(x, 1 << t, P) == 1:
            out.extend((x, y) for y in sorted(roots.get((x**3+A*x+B) % P, [])))
    return out


def run(root):
    hashes = (root/'SHA256SUMS').read_text().splitlines()
    for line in hashes:
        digest, rel = line.split('  ', 1)
        assert hashlib.sha256((root/rel).read_bytes()).hexdigest() == digest
    flow = list(csv.DictReader((root/'flow.tsv').open(), delimiter='\t'))
    assert [int(row['t']) for row in flow] == [3, 4]
    result = []
    for row in flow:
        t = int(row['t'])
        code = int(row['exit_code'])
        name = f'p12289-t{t}-m4-pairlift-uuqq-cancel'
        stdout = (root/'cases'/f'{name}.json').read_text()
        stderr = (root/'cases'/f'{name}.stderr').read_text()
        events = []
        for line in stderr.splitlines():
            assert line.startswith('pdp_f4_progress/v1 '), line
            event = dict(piece.split('=', 1) for piece in line.split()[1:])
            assert event['phase'] in PHASES
            assert int(event['done']) <= int(event['total'])
            events.append(event)
        assert events
        assert int(row['wall_ns']) > 0
        status = 'process_timeout'
        if code == 124:
            assert t == 4 and not stdout
            assert 59_000_000_000 <= int(row['wall_ns']) <= 65_000_000_000
        else:
            assert code == 0
            data = json.loads(stdout)
            points = base(t)
            target = tuple(data['target'])
            assert (data['schema'], data['p'], data['a'], data['b'],
                    data['r'], data['t'], data['m']) == (
                'pdp-f4-progress-cold/v1', P, A, B, R, t, 4)
            assert (data['base_points'], data['pair_order'], data['max_nnz_cap']) == (
                len(points), 'uuqq', 64_000_000)
            assert target == add(points[0], points[0])
            assert data['truth'] is True and data['witness_ok'] is True
            witness = data['witness']
            assert witness is not None and len(witness) == 4
            total = None
            for i in witness:
                assert 0 <= i < len(points)
                total = add(total, points[i])
            assert total == target
            status = data['status']
            if t == 3:
                assert status == 'exact' and witness == [9, 8, 0, 0]
                assert data['solver']['ops'] == 11_101_882_604
                assert data['solver']['budget_exceeded'] == 0
            else:
                assert status == 'exact_with_solver_censoring'
                assert data['solver']['budget_exceeded'] > 0
                assert data['stop_flags']['oversize'] is True
        result.append({'t': t, 'exit_code': code, 'status': status,
                       'events': len(events), 'last_phase': events[-1]['phase'],
                       'last_step': int(events[-1]['step']),
                       'last_dense_entries': int(events[-1]['dense_entries'])})
    return {'schema': 'pdp-f4-postcap-independent-replay/v1',
            'hashed_files': len(hashes), 'cells': result, 'status': 'pass'}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
