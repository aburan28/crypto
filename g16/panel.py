"""Held-out full-code hashes. Compare actual fibers and count six-row pair patterns."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, isqrt, prod
from random import Random
from six import Curve, key, netrank, rank
from fibers import Table, run


def ceiling_cuberoot(a, b=1):
    n = 0
    while n**3*b < a:
        n += 1
    return n


def build(E, h, w, rng):
    assert h > 2*E.p and all(h % i for i in range(2, isqrt(h)+1))
    dec = {key(E, x): x for x in E.points}
    assert len(dec) == E.r
    groups = []
    for _ in range(3):
        a, b = rng.randrange(1, h), rng.randrange(h)
        inv = pow(a, -1, h)
        words = [(i-b)*inv % h for i in range(w)]
        pts = [dec[x] for x in words if x in dec]
        assert set(pts) == {x for j, x in dec.items() if (a*j+b) % h < w}
        groups.append(pts)
    tab = Table(E, groups, False)
    idx = {x: i for i, x in enumerate(E.points)}
    ns = [idx[x] for g in groups for x in g]
    for x, rows in tab.fibers.items():
        assert all(sum(y*z for y, z in zip(ns, row)) % E.r == idx[x] for row in rows)
    return tab


def search(tab, seq, all_rows):
    # Three disjoint tuples per side. All-pair unsigned six-circuits are
    # connected bipartite graphs on six rows and have one such split.
    r = tab.E.r
    rows, tags, masks = [], [], []
    for i, y in enumerate(seq):
        vs = tab.fibers.get(y, ())
        for v in vs if all_rows else vs[:1]:
            rows.append(v)
            tags.append(i)
            masks.append(sum(a << j for j, a in enumerate(v)))
    out = Counter()
    out['rows'] = len(rows)
    out['triples'] = comb(len(rows), 3)
    buckets = defaultdict(list)
    for a, b, c in combinations(range(len(rows)), 3):
        x, y, z = masks[a], masks[b], masks[c]
        if x & y or z & (x | y):
            continue
        bucket = buckets[x | y | z]
        out['stored'] += 1
        for left in bucket:
            out['pairs'] += 1
            if a in left or b in left or c in left:
                continue
            ix = left+(a, b, c)
            A = [rows[i] for i in ix]
            if rank(A, r) != 5 or any(rank(A[:j]+A[j+1:], r) < 5 for j in range(6)):
                continue
            p = [tags[i] for i in ix]
            active = sum((p[:3].count(i)-p[3:].count(i)) % r != 0 for i in set(p))
            assert bool(active) == bool(netrank(A, p, len(seq), r))
            out['net' if active else 'neutral'] += 1
            if active and len(set(p)) < 6:
                out['repeated_net'] += 1
                out['active_'+str(active)] += 1
        bucket.append((a, b, c))
    for key in ('net', 'neutral', 'repeated_net'):
        out['streams_'+key] = int(out[key] > 0)
    return out


def brute(tab, seq):
    # Independent planted check directly over six-element sets, no triple index.
    pool = [(v, j) for j, y in enumerate(seq) for v in tab.fibers[y]]
    counts = Counter()
    for subset in combinations(pool, 6):
        rows, tags = zip(*subset)
        if any(sum(col) not in (0, 2) for col in zip(*rows)):
            continue
        if not all(rank(rows[:i]+rows[i+1:], tab.E.r) == 5 for i in range(6)):
            continue
        if rank(rows, tab.E.r) == 5:
            counts['net' if netrank(rows, tags, len(seq), tab.E.r) else 'neutral'] += 1
    return counts


def plant(tab):
    # First try two disjoint rows of a real fiber as positive rows.
    values = [x for g in tab.groups for x in g]
    lookup = {tuple(i for i, a in enumerate(v) if a): y
              for y, vs in tab.fibers.items() for v in vs}
    for y, vs in tab.fibers.items():
        for v, w in combinations(vs, 2):
            if any(a*b for a, b in zip(v, w)):
                continue
            xs = [tuple(i for i, a in enumerate(row) if a) for row in (v, w)]
            for z in lookup:
                if any(i in z for row in xs for i in row):
                    continue
                rows = xs+[z]
                neg = [(rows[(i+1) % 3][0], rows[i][1], rows[(i+2) % 3][2])
                       for i in range(3)]
                seq = [y, lookup[z]]+[lookup[u] for u in neg]
                if len(set(seq)) == 5:
                    for row in rows+neg:
                        point = None
                        for j in row:
                            point = tab.E.plus(point, values[j])
                        assert point == lookup[row]
                    return seq


def main():
    E = Curve(3329, 3, 17, 3407)
    seed = 1603329
    rng = Random(seed)
    h = 8209
    w = ceiling_cuberoot(h**3, E.r**2)
    t = ceiling_cuberoot(27*E.r)
    print('p,r,seed,h,w,t', E.p, E.r, seed, h, w, t)
    print('per dictionary: sizes, rows, nonempty, largest fiber, total draws, misses, all rows')
    setup = Counter()
    costs = {'all': Counter(), 'first': Counter()}
    audits = {'all': Counter(), 'first': Counter()}
    names = 'hit draws nonempty inspected entered neutral madds scales'.split()
    peaks = Counter()
    example = None
    for trial in range(6):
        tab = build(E, h, w, rng)
        assert tab.rows == prod(tab.sizes)
        setup.update({'adds': tab.adds, 'coefficients': tab.d*tab.rows, 'residues': 3*w})
        peaks['table_coefficients'] = max(peaks['table_coefficients'], tab.d*tab.rows)
        misses = total = 0
        for _ in range(32):
            seq = rng.choices(E.points, k=t)
            misses += sum(y not in tab.fibers for y in seq)
            total += sum(len(tab.fibers.get(y, ())) for y in seq)
            first = run(tab, seq, 'first')
            all_run = run(tab, seq, 'all')
            assert all_run[0] >= first[0] and all_run[1] <= first[1]
            for policy, data in (('first', first), ('all', all_run)):
                costs[policy].update(dict(zip(names, data, strict=True)))
                counts = search(tab, seq, policy == 'all')
                audits[policy].update(counts)
                peaks[policy+'_stored'] = max(peaks[policy+'_stored'], counts['stored'])
                peaks[policy+'_rows'] = max(peaks[policy+'_rows'], counts['rows'])
                assert not counts['net'] or data[0]
        print(trial, tab.sizes, tab.rows, len(tab.fibers), max(map(len, tab.fibers.values())),
              32*t, misses, total)
        if example is None and (chosen := plant(tab)):
            check = search(tab, chosen, True)
            direct = brute(tab, chosen)
            assert all(direct[k] == check[k] for k in ('neutral', 'net'))
            example = (trial, chosen, check, search(tab, chosen, False))
    print('shared setup', dict(setup), 'peaks', dict(peaks))
    for policy in ('first', 'all'):
        print(policy, 'to first projection or cap', dict(costs[policy]))
        print(policy, 'full-stream six-row check', dict(audits[policy]))
    trial, seq, yes, control = example
    assert yes['active_5'] and not control['net']
    print('deliberate control ONLY, dictionary', trial, 'point tags', seq)
    print('all', dict(yes), 'first', dict(control))


if __name__ == '__main__':
    main()
