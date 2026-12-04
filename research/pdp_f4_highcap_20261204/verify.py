#!/usr/bin/env python3
"""Independent archive and signed group-law replay of the high-cap PDP cell."""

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
    roots = {}
    for y in range(P):
        roots.setdefault(y*y % P, []).append(y)
    out = []
    for x in range(1, P):
        if pow(x, 16, P) == 1:
            out.extend((x, y) for y in sorted(roots.get((x**3+A*x+B) % P, [])))
    return out


def run(root):
    hashes = (root/'SHA256SUMS').read_text().splitlines()
    assert len(hashes) == 5
    for line in hashes:
        digest, rel = line.split('  ', 1)
        assert hashlib.sha256((root/rel).read_bytes()).hexdigest() == digest
    manifest = dict(line.split('\t', 1) for line in (root/'manifest.tsv').read_text().splitlines())
    assert manifest['source_sha'] == 'b63bdfe1efcc28de487eae5440d8f0336d44dde1'
    assert manifest['binary_sha256'] == 'dd070d6c20bcd99c76dfb323066059c73c6f2dd188a6ca1ce7db08920bf222ff'
    flow = dict(line.split('\t', 1) for line in (root/'flow.tsv').read_text().splitlines())
    assert flow['exit_code'] == '0' and 0 < int(flow['wall_ns']) < 180_000_000_000
    d = json.loads((root/'case.json').read_text())
    assert (d['schema'], d['p'], d['a'], d['b'], d['r'], d['t'], d['m'],
            d['mode'], d['pair_order'], d['kind'], d['max_nnz_cap']) == (
        'pdp-f4-progress-cold/v1', P, A, B, R, 4, 4,
        'pairlift', 'uuqq', 'cancel', 640_000_000)
    points = base()
    assert len(points) == d['base_points'] == 20
    target = tuple(d['target'])
    assert target == add(points[0], points[0])
    assert d['truth'] is True and d['witness_ok'] is True
    assert d['status'] == 'exact_with_solver_censoring'
    witness = d['witness']
    assert len(witness) == 4
    total = None
    for i in witness:
        assert 0 <= i < len(points)
        total = add(total, points[i])
    assert total == target
    assert d['solver']['budget_exceeded'] == 1
    assert d['stop_flags']['timed_out'] is True
    assert d['stop_flags']['oversize'] is False
    assert d['stop_flags']['pairs_above_bound'] == 0
    assert d['relation_native']['pkm_basis_dfs_visited_nodes'] == 131_135
    events = (root/'case.stderr').read_text().splitlines()
    assert len(events) == 344
    assert all(line.startswith('pdp_f4_progress/v1 ') for line in events)
    assert any('step=35 phase=stop_deadline ' in line for line in events)
    assert 'step=35 phase=snapshot_done ' in events[-1]
    return {'schema': 'pdp-f4-highcap-independent-replay/v1',
            'status': 'pass', 'hashed_files': len(hashes),
            'witness': witness, 'events': len(events),
            'wall_ns': int(flow['wall_ns'])}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
