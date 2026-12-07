#!/usr/bin/env python3
"""Independent signed-curve and progress replay for the reachable F4 probe."""

import csv
import hashlib
import json
import sys
from pathlib import Path

P, A, B, R = 12289, 2, 28, 12373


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
    assert len(hashes) == 6
    for line in hashes:
        digest, rel = line.split('  ', 1)
        assert hashlib.sha256((root/rel).read_bytes()).hexdigest() == digest
    manifest = dict(line.split('\t', 1) for line in (root/'manifest.tsv').read_text().splitlines())
    assert manifest['source_sha'] == '94916a82a2058f0d53b9aa6995bdb98299abc1ba'
    assert manifest['binary_sha256'] == '2ce729fac370d48c10e4aa1a89bde207d5a1a404e581d037d0074503cecb98cd'
    flow = list(csv.DictReader((root/'flow.tsv').open(), delimiter='\t'))
    assert [int(row['t']) for row in flow] == [3, 4]
    results = []
    for row in flow:
        t = int(row['t'])
        name = f'p12289-t{t}-m4-pairlift-uuqq-cancel'
        stdout = (root/'cases'/f'{name}.json').read_text()
        lines = (root/'cases'/f'{name}.stderr').read_text().splitlines()
        events = []
        for line in lines:
            assert line.startswith('pdp_f4_progress/v1 ')
            e = dict(item.split('=', 1) for item in line.split()[1:])
            assert int(e['done']) <= int(e['total'])
            events.append(e)
        assert events and int(row['wall_ns']) > 0
        if t == 3:
            assert int(row['exit_code']) == 0
            d = json.loads(stdout)
            points = base(t)
            assert (d['schema'], d['p'], d['a'], d['b'], d['r'], d['t'], d['m']) == (
                'pdp-f4-progress-cold/v1', P, A, B, R, 3, 4)
            assert d['base_points'] == len(points)
            target = tuple(d['target'])
            assert target == add(points[0], points[0])
            assert d['status'] == 'exact' and d['truth'] is True
            assert d['witness_ok'] is True and d['witness'] == [9, 8, 0, 0]
            total = None
            for i in d['witness']:
                assert 0 <= i < len(points)
                total = add(total, points[i])
            assert total == target
            assert d['solver']['ops'] == 11_101_882_604
            assert d['solver']['budget_exceeded'] == 0
            assert d['stop_flags']['oversize'] is False
            assert d['stop_flags']['timed_out'] is False
            assert not any(e['phase'] == 'reachable_probe' for e in events)
            assert len(events) == 646
        else:
            assert int(row['exit_code']) == 124 and not stdout
            assert 59_000_000_000 <= int(row['wall_ns']) <= 65_000_000_000
            assert len(events) == 322
            probe = [e for e in events if e['phase'] == 'reachable_probe']
            assert len(probe) == 1
            assert probe[0]['step'] == '35'
            assert int(probe[0]['done']) == int(probe[0]['total']) == 36_987
            assert int(probe[0]['dense_entries']) == 610_264_311
            phases = [e['phase'] for e in events]
            assert phases.index('reducer_start') < phases.index('reachable_probe')
            assert phases.index('reachable_probe') < phases.index('stop_oversize')
            assert events[-1]['phase'] == 'snapshot_done'
        results.append({'t': t, 'exit_code': int(row['exit_code']),
                        'events': len(events), 'last_phase': events[-1]['phase']})
    return {'schema': 'pdp-f4-reachable-independent-replay/v1',
            'status': 'pass', 'hashed_files': len(hashes), 'cells': results,
            'reachable_rows': 36_987, 'reachable_dense_entries': 610_264_311}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
