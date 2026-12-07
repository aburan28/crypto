#!/usr/bin/env python3
"""Independent archive, signed-group-law, and censor replay for the extended cell."""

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


def base():
    squares = {}
    for y in range(P):
        squares.setdefault(y*y % P, []).append(y)
    points = []
    for x in range(1, P):
        if pow(x, 16, P) == 1:
            points.extend((x, y) for y in sorted(squares.get((x**3+A*x+B) % P, [])))
    return points


def run(root):
    hashes = (root/'SHA256SUMS').read_text().splitlines()
    assert len(hashes) == 5
    for line in hashes:
        digest, rel = line.split('  ', 1)
        assert hashlib.sha256((root/rel).read_bytes()).hexdigest() == digest
    manifest = dict(line.split('\t', 1) for line in (root/'manifest.tsv').read_text().splitlines())
    assert manifest['source_sha'] == 'ec8ea000fa9c253acf424ec19271637ac2958cc5'
    assert manifest['binary_sha256'] == 'd9bd23d6ddf6305423a6eff5929e45b8bbfea2f5b05bff193b6aae4b1a1bf3e7'
    flow = dict(line.split('\t', 1) for line in (root/'flow.tsv').read_text().splitlines())
    assert flow['exit_code'] == '0'
    assert 60_000_000_000 < int(flow['wall_ns']) < 180_000_000_000
    data = json.loads((root/'case.json').read_text())
    assert (data['schema'], data['p'], data['a'], data['b'], data['r'],
            data['t'], data['m'], data['mode'], data['pair_order'],
            data['kind'], data['max_nnz_cap']) == (
        'pdp-f4-progress-cold/v1', P, A, B, R, 4, 4,
        'pairlift', 'uuqq', 'cancel', 64_000_000)
    points = base()
    assert len(points) == data['base_points'] == 20
    target = tuple(data['target'])
    assert target == add(points[0], points[0])
    assert data['truth'] is True and data['witness_ok'] is True
    assert data['status'] == 'exact_with_solver_censoring'
    witness = data['witness']
    assert len(witness) == 4
    total = None
    for i in witness:
        assert 0 <= i < len(points)
        total = add(total, points[i])
    assert total == target
    assert data['stop_flags']['oversize'] is True
    assert data['solver']['budget_exceeded'] == 1
    assert data['solver']['ops'] == 826_776_086
    assert data['relation_native']['pkm_basis_dfs_visited_nodes'] == 131_135
    events = (root/'case.stderr').read_text().splitlines()
    assert events and all(line.startswith('pdp_f4_progress/v1 ') for line in events)
    assert 'step=35 phase=snapshot_done ' in events[-1]
    return {'schema': 'pdp-f4-extended-independent-replay/v1',
            'status': 'pass', 'hashed_files': len(hashes), 'exit_code': 0,
            'witness': witness, 'dfs_nodes': 131_135,
            'wall_ns': int(flow['wall_ns']), 'events': len(events)}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify_extended.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
