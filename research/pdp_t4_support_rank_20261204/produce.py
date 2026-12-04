#!/usr/bin/env python3
"""Cold exhaustive four-point support rank; diagnostic, not a relation oracle."""

import itertools
import json
import resource
import time

P, A, B, R = 12289, 2, 28, 12373
G = (0, 597)


class Curve:
    def __init__(self):
        self.adds = 0

    def add(self, u, v):
        self.adds += 1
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

    def mul(self, n, q):
        acc = None
        while n:
            if n & 1:
                acc = self.add(acc, q)
            n >>= 1
            if n:
                q = self.add(q, q)
        return acc


class Rank:
    def __init__(self, columns):
        self.columns = columns
        self.pivots = {}
        self.certificate = []

    def offer(self, row, record):
        if len(self.pivots) == self.columns:
            return
        v = row.copy()
        for j in range(self.columns):
            a = v[j]
            if a == 0:
                continue
            if j in self.pivots:
                pivot = self.pivots[j]
                for c in range(j, self.columns):
                    v[c] = (v[c] - a*pivot[c]) % R
            else:
                inv = pow(a, -1, R)
                self.pivots[j] = [(x*inv) % R for x in v]
                self.certificate.append(record)
                return


def run():
    started = time.perf_counter_ns()
    curve = Curve()
    assert G[1]*G[1] % P == (G[0]**3 + A*G[0] + B) % P
    roots = {}
    for y in range(P):
        roots.setdefault(y*y % P, []).append(y)
    order = 1 + sum(len(roots.get((x**3 + A*x + B) % P, [])) for x in range(P))
    assert order == R and curve.mul(R, G) is None
    xs = [x for x in range(1, P) if pow(x, 16, P) == 1]
    assert len(xs) == 16
    points, col_of, coef_of = [], [], []
    for x in xs:
        ys = sorted(roots.get((x**3 + A*x + B) % P, []))
        if not ys:
            continue
        col = len(set(col_of))
        for y in ys:
            points.append((x, y))
            col_of.append(col)
            coef_of.append(1 if y == ys[0] else R-1)
    columns = max(col_of) + 1
    assert len(points) == 20 and columns == 10

    targets = {}
    q = None
    for k in range(1, 65):
        q = curve.add(q, G)
        assert q is not None
        targets[q] = k
    counts = [0]*64
    first = [None]*64
    all_rank = Rank(columns)
    for tup in itertools.product(range(len(points)), repeat=4):
        q = None
        for i in tup:
            q = curve.add(q, points[i])
        k = targets.get(q)
        if k is None:
            continue
        row = [0]*columns
        for i in tup:
            col = col_of[i]
            row[col] = (row[col] + coef_of[i]) % R
        record = {'k': k, 'tuple': list(tup), 'row': row}
        counts[k-1] += 1
        if first[k-1] is None:
            first[k-1] = record
        all_rank.offer(row, record)
    first_rank = Rank(columns)
    for record in first:
        if record is not None:
            first_rank.offer(record['row'], record)
    return {
        'schema': 'pdp-t4-exact-support-rank/v1',
        'p': P, 'a': A, 'b': B, 'r': R, 'generator': G,
        'curve_order': order, 'base_points': len(points), 'columns': columns,
        'target_scalars': list(range(1, 65)),
        'tuples_enumerated': len(points)**4,
        'target_counts': counts, 'first_rows': first,
        'rank_all': len(all_rank.pivots),
        'rank_first_per_target': len(first_rank.pivots),
        'all_rank_certificate': all_rank.certificate,
        'first_rank_certificate': first_rank.certificate,
        'charged_group_add_calls': curve.adds,
        'process_ns': time.perf_counter_ns()-started,
        'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }


if __name__ == '__main__':
    print(json.dumps(run(), sort_keys=True))
