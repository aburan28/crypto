"""Rebuild tag orbits, then verify witnesses in unreduced difference matrices."""
from collections import Counter
from itertools import product, permutations, combinations
from pathlib import Path
import sys
import pairs
import four
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'g15'))
from fibers import rank, netrank

r = 1000003
I = tuple(range(6))


def canonical_edges(edges):
    a, b = zip(*sorted(edges))
    return a+b


def words3():
    full = set()
    for w in product(permutations(range(3), 2), repeat=6):
        a, b = zip(*w)
        if all(a.count(i) != b.count(i) for i in range(3)):
            full.add(tuple(sorted(w)))
    while full:
        w = min(full)
        yield canonical_edges(w)
        for p in permutations(range(3)):
            for sign in (1, -1):
                full.discard(tuple(sorted((p[i], p[j])[::sign] for i, j in w)))


def words4():
    all_w = set()
    for w in product(range(4), repeat=6):
        a = sorted(w)
        if sum(x < 2 for x in a) <= 3 and a.count(0) != a.count(1) and a.count(2) != a.count(3):
            all_w.add(tuple(a+[x ^ 1 for x in a]))
    return all_w


def connected(p, q):
    # Enumerate the smaller side of a common invariant partition.
    for n in (1, 2, 3):
        for s in combinations(I, n):
            if all(p[i] in s and q[i] in s for i in s):
                return False
    return True


def gen(w):
    # Simultaneous recursive placement of both matchings.
    def visit(a, b):
        i = len(a)
        if i == 6:
            if a < b and connected(a, b):
                yield (w, (I, a, b))
            return
        opts = [j for j in I if i != j and w[i] != w[6+j]]
        for x in opts:
            if x not in a:
                for y in opts:
                    if y != x and y not in b and (i > 0 or x < y):
                        yield from visit(a+(x,), b+(y,))
    yield from visit((), ())


def incidence(ps):
    h = len(ps[0])
    return [tuple(int((j if i < h else p[j]+h) == i) for p in ps for j in range(h))
            for i in range(2*h)]


def differences(A, w):
    # Last reference instead of first. Keep all three blocks.
    B = []
    for a in sorted(set(w)):
        rows = [row for row, tag in zip(A, w) if tag == a]
        B.extend(tuple(x-y for x, y in zip(row, rows[-1])) for row in rows[:-1])
    return B


def check(B, cert):
    method, i, pair, units = cert
    cols = [6*s+j for s in range(3) if s != i for j in I]
    base = [6*i+j for j in I]
    x, y = (cols[z] for z in pair)
    if method == 'sparse':
        assert x//6 == y//6
        order = base+[6*(x//6)+j for j in I]
        M = [tuple(row[j] for j in order) for row in B]
        extra = tuple(int(j == x)-int(j == y) for j in order)
        assert rank(M, r) == rank(M+[extra], r)
        return
    assert method == 'double'
    base.extend((x, y))
    trans = list(zip(*B))
    def dim(*extra):
        return rank([trans[j] for j in base+list(extra)], r)
    assert dim() == 7 and len(set(sum(units, ()))) == 8
    for a, b in units:
        u, v = cols[a], cols[b]
        assert u//6 != v//6 and dim(u) == dim(v) == dim(u, v) == 8
    for first, second in (units[:2], units[2:]):
        assert dim(cols[first[0]], cols[second[0]]) == 9


def audit4():
    expected = Counter()
    assert words4() == set(four.words())
    for w in words4():
        options = {}
        for p in permutations(I):
            if p == I or any(w[i] == w[p[i]+6] for i in I):
                continue
            B = differences(incidence((I, p)), w)
            a = rank([b[6:] for b in B], r)
            pr = rank(B, r)
            expected['first', a, pr] += 1
            if pr == 6:
                options[p] = a
        for p, q in combinations(options, 2):
            if options[p] == options[q] and connected(p, q):
                rank2 = rank(differences(incidence((p, q)), w), r)
                expected['last', options[p], rank2] += 1
                assert rank2 != options[p]+2
    seen = Counter()
    assert not list(four.screen(seen)) and expected == seen
    print('four tags direct checks', sum(expected.values()))


def audit3():
    ws = set(words3())
    assert ws == set(pairs.words())
    remaining = {case for w in ws for case in gen(w)}
    hist = Counter()
    for w, ps, cert in pairs.records():
        remaining.remove((w, ps))
        A = incidence(ps)
        B = differences(A, w)
        assert rank(B, r) == 9
        check(B, cert)
        hist[cert[0]] += 1
        if cert[0] == 'double':
            for p in (3, 5, 7):
                active = sum((w[:6].count(i)-w[6:].count(i)) % p != 0 for i in range(3))
                g = netrank(A, w, 3, p)
                assert g == int(active > 0) and rank(B, p) == 8+g
                hist['field '+str(p)+' support '+str(active)] += 1
    assert not remaining
    print('three tags direct checks', sorted(hist.items()))


if __name__ == '__main__':
    audit4()
    audit3()
