"""Residual certificates for three paired matchings on twelve positions."""
from collections import Counter
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations
from functools import lru_cache

I = tuple(range(6))
perms = list(permutations(I))
tags = tuple(permutations(range(3), 2))


def words():
    seen = set()
    for word in combinations_with_replacement(tags, 6):
        if word in seen:
            continue
        p, n = zip(*word)
        u = [p.count(i)-n.count(i) for i in range(3)]
        if not all(u):
            continue
        seen.update(tuple(sorted((g[x], g[y]) for x, y in w))
                    for g in permutations(range(3)) for w in (word, tuple(zip(n, p))))
        yield p+n


def templates():
    for w in words():
        other = [p for p in perms if all(p[i] != i and w[i] != w[6+p[i]] for i in I)]
        for p, q in combinations(other, 2):
            if any(a == b for a, b in zip(p, q)):
                continue
            seen = {0}
            for _ in I:
                seen.update({g[i] for i in seen for g in (p, q)})
            if len(seen) == 6:
                yield w, (I, p, q)


def reduce_rows(matrix, r):
    m = [list(row) for row in matrix]
    piv = []
    for j in range(len(m[0])):
        a = len(piv)
        i = next((h for h in range(a, len(m)) if m[h][j] % r), None)
        if i is None:
            continue
        m[i], m[a] = m[a], m[i]
        c = pow(m[a][j], -1, r)
        m[a] = [x*c % r for x in m[a]]
        for h in range(len(m)):
            if h != a and (c := m[h][j] % r):
                m[h] = [(x-c*y) % r for x, y in zip(m[h], m[a])]
        piv.append(j)
    return m[:len(piv)], piv


def nullspace(matrix, r):
    mat, piv = reduce_rows(matrix, r)
    for j in range(len(matrix[0])):
        if j in piv:
            continue
        y = [int(i == j) for i in range(len(matrix[0]))]
        for row, a in zip(mat, piv):
            y[a] = -row[j] % r
        yield tuple(y)


@lru_cache(None)
def flows(w, p, r):
    return tuple(nullspace([[int(w[i] == a)-int(w[6+p[i]] == a)
                             for i in I] for a in range(3)], r))


def residual(w, ps, i, r):
    p = ps[i]
    fs = flows(w, p, r)
    return tuple(tuple((f[j]-f[p.index(q[j])]) % r for f in fs)
                 for q in ps if q != p for j in I)


def sparse(cols, r):
    # A pair difference lies in the row space iff the two coordinates
    # agree on a basis of the right kernel.
    for offset in (0, 6):
        group = cols[offset:offset+6]
        ker = list(nullspace(list(zip(*group)), r))
        coords = list(zip(*ker))
        for j, k in combinations(I, 2):
            if coords[j] == coords[k]:
                return (offset+j, offset+k)
    return None


def projection(cols, pair, r):
    u = list(nullspace([cols[j] for j in pair], r))
    if len(u) != 2:
        return {}
    counts = {}
    for j, x in enumerate(cols):
        a, b = (sum(v*y for v, y in zip(x, f)) % r for f in u)
        if a or b:
            direction = b*pow(a, -1, r) % r if a else r
            counts.setdefault(direction, [[], []])[j//6].append(j)
    return counts


def bases(directions):
    # Units consist of two actual columns, one of each colour. Find two
    # bases of the plane using disjoint occurrences. Repeated directions
    # across bases are allowed.
    units = [(d, x, y) for d, (a, b) in directions.items() for x, y in zip(a, b)]
    for first in combinations(units, 2):
        if first[0][0] == first[1][0]:
            continue
        for second in combinations([u for u in units if u not in first], 2):
            if second[0][0] != second[1][0]:
                return tuple((x, y) for _, x, y in first+second)


def screen(w, ps, r):
    for i in range(3):
        if pair := sparse(residual(w, ps, i, r), r):
            return 'sparse', i, pair, ()
    for i in range(3):
        cols = residual(w, ps, i, r)
        for pair in combinations(range(12), 2):
            if units := bases(projection(cols, pair, r)):
                return 'double', i, pair, units
    raise AssertionError((w, ps))


def records():
    for w, ps in templates():
        yield w, ps, screen(w, ps, 1009)


def main():
    print('words', len(list(words())))
    digest = sha256()
    methods = Counter()
    for w, ps, cert in records():
        digest.update(repr((w, ps, cert)).encode())
        methods[cert[0]] += 1
        if cert[0] == 'double':
            print(''.join(map(str, w)), *(''.join(map(str, p)) for p in ps[1:]), cert[1:])
    print('templates', sum(methods.values()), 'methods', sorted(methods.items()))
    print('all witnesses sha256', digest.hexdigest())
    assert methods == {'sparse': 36410, 'double': 36}


if __name__ == '__main__':
    main()
