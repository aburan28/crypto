#!/usr/bin/env python3
"""Independent pair-sum replay of exact support counts and rank certificates."""

import hashlib
import json
import sys
from pathlib import Path

P, A, B, R = 12289, 2, 28, 12373
G = (0, 597)


def plus(u, v):
    if u is None:
        return v
    if v is None:
        return u
    a, b = u
    c, d = v
    if a == c and (b+d) % P == 0:
        return None
    if u == v:
        z = ((3*a*a+A) * pow(2*b, -1, P)) % P
    else:
        z = ((d-b) * pow((c-a) % P, -1, P)) % P
    x = (z*z-a-c) % P
    return x, (z*(a-x)-b) % P


def matrix_rank(rows):
    pivots = {}
    for original in rows:
        v = original.copy()
        for j in range(len(v)):
            if not v[j]:
                continue
            if j in pivots:
                factor = v[j]
                for c in range(j, len(v)):
                    v[c] = (v[c]-factor*pivots[j][c]) % R
            else:
                scale = pow(v[j], -1, R)
                pivots[j] = [(x*scale) % R for x in v]
                break
    return len(pivots)


def run(root):
    hashes = (root/'SHA256SUMS').read_text().splitlines()
    assert len(hashes) == 5
    for line in hashes:
        digest, rel = line.split('  ', 1)
        assert hashlib.sha256((root/rel).read_bytes()).hexdigest() == digest
    d = json.loads((root/'result.json').read_text())
    assert (d['schema'], d['p'], d['a'], d['b'], d['r'], tuple(d['generator'])) == (
        'pdp-t4-exact-support-rank/v1', P, A, B, R, G)
    assert d['curve_order'] == R
    assert d['target_scalars'] == list(range(1, 65))
    assert d['tuples_enumerated'] == 160_000
    assert d['charged_group_add_calls'] >= 640_000

    # Rebuild signed columns directly from all y-roots at the sixteen x-roots.
    points, cols, signs = [], [], []
    for x in range(1, P):
        if pow(x, 16, P) != 1:
            continue
        yy = [y for y in range(P) if y*y % P == (x*x*x+A*x+B) % P]
        if not yy:
            continue
        col = len(set(cols))
        for pos, y in enumerate(yy):
            points.append((x, y))
            cols.append(col)
            signs.append(1 if pos == 0 else R-1)
    assert len(points) == d['base_points'] == 20
    assert len(set(cols)) == d['columns'] == 10
    targets = {}
    q = None
    for k in range(1, 65):
        q = plus(q, G)
        assert q is not None
        targets[q] = k

    pair = []
    for i in range(20):
        for j in range(20):
            row = [0]*10
            row[cols[i]] = (row[cols[i]]+signs[i]) % R
            row[cols[j]] = (row[cols[j]]+signs[j]) % R
            pair.append((plus(points[i], points[j]), i, j, row))
    assert len(pair) == 400
    counts, first, all_rows = [0]*64, [None]*64, []
    for u, i, j, ur in pair:
        for v, k, l, vr in pair:
            target = targets.get(plus(u, v))
            if target is None:
                continue
            row = [(a+b) % R for a, b in zip(ur, vr)]
            record = {'k': target, 'tuple': [i, j, k, l], 'row': row}
            counts[target-1] += 1
            if first[target-1] is None:
                first[target-1] = record
            all_rows.append(row)
    assert counts == d['target_counts']
    assert first == d['first_rows']
    assert matrix_rank(all_rows) == d['rank_all']
    assert matrix_rank([x['row'] for x in first if x]) == d['rank_first_per_target']

    def check_certificate(name, want_rank):
        cert = d[name]
        assert len(cert) == want_rank
        for record in cert:
            assert record['k'] in range(1, 65)
            tup = record['tuple']
            assert len(tup) == 4 and all(0 <= i < 20 for i in tup)
            total = None
            row = [0]*10
            for i in tup:
                total = plus(total, points[i])
                row[cols[i]] = (row[cols[i]]+signs[i]) % R
            assert total == list(targets)[record['k']-1]
            assert row == record['row']
        assert matrix_rank([x['row'] for x in cert]) == want_rank

    check_certificate('all_rank_certificate', d['rank_all'])
    check_certificate('first_rank_certificate', d['rank_first_per_target'])
    flow = dict(line.split('\t', 1) for line in (root/'flow.tsv').read_text().splitlines())
    assert flow['exit_code'] == '0' and 0 < int(flow['wall_ns']) < 60_000_000_000
    return {'schema': 'pdp-t4-support-rank-independent-replay/v1',
            'status': 'pass', 'hashed_files': len(hashes),
            'rank_all': d['rank_all'],
            'rank_first_per_target': d['rank_first_per_target'],
            'targets_with_relations': sum(x > 0 for x in counts),
            'enumerated': d['tuples_enumerated']}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
