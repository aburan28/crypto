#!/usr/bin/env python3
"""Independent archive, F4 progress, and signed-witness replay."""

import hashlib
import json
import sys
from pathlib import Path

P, A, B = 12289, 2, 28


def plus(u, v):
    if u is None:
        return v
    if v is None:
        return u
    x1, y1 = u
    x2, y2 = v
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if u == v:
        slope = ((3 * x1 * x1 + A) * pow(2 * y1, -1, P)) % P
    else:
        slope = ((y2 - y1) * pow((x2 - x1) % P, -1, P)) % P
    x3 = (slope * slope - x1 - x2) % P
    return x3, (slope * (x1 - x3) - y1) % P


def run(root):
    hashes = (root / 'SHA256SUMS').read_text().splitlines()
    assert len(hashes) == 5
    for line in hashes:
        digest, rel = line.split('  ', 1)
        assert hashlib.sha256((root / rel).read_bytes()).hexdigest() == digest
    manifest = dict(line.split('\t', 1) for line in (root / 'manifest.tsv').read_text().splitlines())
    assert manifest['source_sha'] == '3348617f876385b6d168c385c6684403ce97d241'
    assert manifest['experiment_sha'] == '3900549cfc81b7d48b55dcbd126e2ef099f1bae0'
    assert manifest['binary_sha256'] == '9b8d98f1c1bc44a9bb0a82566e2c4642bc0db2a914e13739a4852b66e629440c'
    flow = dict(line.split('\t', 1) for line in (root / 'flow.tsv').read_text().splitlines())
    assert flow['exit_code'] == '0'
    assert 0 < int(flow['wall_ns']) < 180_000_000_000
    assert 'real 173.' in (root / 'resource.txt').read_text()
    d = json.loads((root / 'case.json').read_text())
    assert (d['p'], d['a'], d['b'], d['t'], d['m'], d['mode'], d['pair_order'],
            d['kind'], d['max_nnz_cap']) == (P, A, B, 4, 4, 'pairlift', 'qquu', 'cancel', 160_000_000)
    assert d['status'] == 'exact_with_solver_censoring'
    assert d['truth'] and d['witness_ok'] and d['solver']['budget_exceeded'] == 1
    assert d['stop_flags']['oversize'] and not d['stop_flags']['timed_out']
    assert d['rank_coefficients'] is None

    # Rebuild the sorted signed Kummer base directly from the curve equation.
    points = []
    for x in range(1, P):
        if pow(x, 16, P) != 1:
            continue
        roots = [y for y in range(P) if y * y % P == (x * x * x + A * x + B) % P]
        if roots:
            points.append((x, roots[0]))
            if roots[0] != roots[-1]:
                points.append((x, roots[-1]))
    assert len(points) == d['base_points'] == 20
    witness = d['witness']
    assert witness == [7, 6, 0, 0]
    total = None
    for i in witness:
        total = plus(total, points[i])
    target = plus(points[0], points[0])
    assert total == target == tuple(d['target']) == (8976, 1843)

    events = []
    for line in (root / 'case.stderr').read_text().splitlines():
        assert line.startswith('pdp_f4_progress/v1 ')
        event = dict(item.split('=', 1) for item in line.split()[1:])
        assert int(event['done']) <= int(event['total'])
        events.append(event)
    assert len(events) == 370
    step35 = [e for e in events if e['step'] == '35']
    assert any(e['phase'] == 'eliminate_done' and int(e['dense_entries']) == 154_378_790
               and int(e['muladds']) == 3_796_769_293 for e in step35)
    step36 = [e for e in events if e['step'] == '36']
    assert any(e['phase'] == 'reachable_probe' and int(e['done']) == int(e['total']) == 51_922
               and int(e['dense_entries']) == 919_763_232 for e in step36)
    assert any(e['phase'] == 'stop_oversize' for e in step36)
    assert events[-1]['step'] == '36' and events[-1]['phase'] == 'snapshot_done'
    assert d['solver']['ops'] == 4_567_631_377
    return {'schema': 'pdp-t4-qquu-160m-independent-replay/v1', 'status': 'pass',
            'hashed_files': len(hashes), 'events': len(events),
            'witness': witness, 'step36_dense_entries': 919_763_232,
            'exit_code': 0, 'wall_ns': int(flow['wall_ns'])}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
