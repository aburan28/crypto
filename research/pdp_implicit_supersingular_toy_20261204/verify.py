#!/usr/bin/env python3
"""Independent exhaustive reference for the frozen implicit isogeny toy run."""

import hashlib
import json
import sys
from pathlib import Path

P, T, N = 383, 4, 16


def plus(u, v, a):
    if u is None:
        return v
    if v is None:
        return u
    x1, y1 = u
    x2, y2 = v
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if u == v:
        slope = ((3 * x1 * x1 + a) * pow(2 * y1, -1, P)) % P
    else:
        slope = ((y2 - y1) * pow((x2 - x1) % P, -1, P)) % P
    x3 = (slope * slope - x1 - x2) % P
    return x3, (slope * (x1 - x3) - y1) % P


def times(q, k, a):
    out = None
    for _ in range(k):
        out = plus(out, q, a)
    return out


def velu(q, xi, tau):
    if q is None or q[0] == xi:
        return None
    inv = pow((q[0] - xi) % P, -1, P)
    return ((q[0] + tau * inv) % P,
            q[1] * (1 - tau * inv * inv) % P)


def run(root):
    hashes = (root / 'SHA256SUMS').read_text().splitlines()
    assert len(hashes) == 5
    for line in hashes:
        digest, rel = line.split('  ', 1)
        assert hashlib.sha256((root / rel).read_bytes()).hexdigest() == digest
    manifest = dict(line.split('\t', 1) for line in (root / 'manifest.tsv').read_text().splitlines())
    assert manifest['source_sha'] == '52c58da3df2a851895246318cecdce7e4f455240'
    assert manifest['source_sha256'] == '9338bf480fbe7fe965311fdf0301b262e400c589b028b33387da0c9ffc6e258c'
    assert len(manifest['experiment_sha']) == 40
    assert all(c in '0123456789abcdef' for c in manifest['experiment_sha'])
    flow = dict(line.split('\t', 1) for line in (root / 'flow.tsv').read_text().splitlines())
    assert flow['exit_code'] == '0'
    assert 0 < int(flow['wall_ns']) < 10_000_000_000
    assert not (root / 'case.stderr').read_bytes()
    d = json.loads((root / 'case.json').read_text())
    assert (d['schema'], d['p'], d['t'], d['n'], d['auxiliary'], d['seed']) == (
        'pdp-implicit-supersingular-toy/v1', P, T, N, [1, 0], 20261204)
    points = [None]
    for x in range(P):
        for y in range(P):
            if y * y % P == (x * x * x + x) % P:
                points.append((x, y))
    assert len(points) == P + 1 == 384
    q, r, image_r = tuple(d['q']), tuple(d['r']), tuple(d['image_r'])
    assert q in points and r in points
    assert times(q, N, 1) is None and times(q, N // 2, 1) is not None
    assert times(plus(r, r, 1), N, 1) is not None
    assert d['q_draws'] >= 1 and d['r_draws'] >= 1
    a, b, qj, rj = 1, 0, q, r
    assert len(d['steps']) == T
    for j, step in enumerate(d['steps']):
        assert (step['a'], step['b']) == (a, b)
        kernel = times(qj, 1 << (T - j - 1), a)
        assert kernel is not None and kernel[1] == 0
        xi, tau = kernel[0], (3 * kernel[0] * kernel[0] + a) % P
        assert (step['xi'], step['tau']) == (xi, tau)
        qj, rj = velu(qj, xi, tau), velu(rj, xi, tau)
        a, b = (a - 5 * tau) % P, (b - 7 * xi * tau) % P
        assert rj is not None and rj[1] * rj[1] % P == (rj[0] ** 3 + a * rj[0] + b) % P
    assert qj is None and rj == image_r and image_r[1] != 0
    reference = {}
    acc = None
    for j in range(N):
        coset = plus(r, acc, 1)
        assert coset is not None and coset[0] not in reference
        reference[coset[0]] = j
        acc = plus(acc, q, 1)
    assert acc is None and len(reference) == N
    assert d['labels'] == [reference.get(x) for x in range(P)]
    for x in reference:
        y = x
        for step in d['steps']:
            assert y != step['xi']
            y = (y + step['tau'] * pow((y - step['xi']) % P, -1, P)) % P
        assert y == image_r[0]
    for phase in ('setup', 'query_total', 'query_max'):
        c = d[phase]
        assert set(c) == {'field_products', 'inversions', 'sqrt_calls', 'random_words',
                          'group_adds', 'group_doubles'}
        assert all(isinstance(v, int) and v >= 0 for v in c.values())
    assert d['setup']['random_words'] > 0 and d['query_total']['field_products'] > 0
    assert d['query_max']['field_products'] < d['query_total']['field_products']
    return {'schema': 'pdp-implicit-supersingular-toy-independent-replay/v1',
            'status': 'pass', 'hashed_files': len(hashes), 'curve_order': len(points),
            'labels': len(reference), 'field_queries': P,
            'q_draws': d['q_draws'], 'r_draws': d['r_draws']}


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: verify.py ARCHIVE_DIRECTORY')
    print(json.dumps(run(Path(sys.argv[1])), sort_keys=True))
