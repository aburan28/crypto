"""Check merged multiset counts, conditional splits and finite exponents."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations_with_replacement, combinations
from math import comb, factorial, prod
from weighted import rank, merged, symmetry


def multiset(n, k):
    # Draw from a Pólya urn. Validate the uniform unordered law independently.
    obs = Counter()
    for seq in product(range(n), repeat=k):
        prob = F(1)
        counts = [0]*n
        for i, x in enumerate(seq):
            prob *= F(1+counts[x], n+i)
            counts[x] += 1
        obs[tuple(sorted(seq))] += prob
    all_words = list(combinations_with_replacement(range(n), k))
    assert set(obs) == set(all_words)
    assert set(obs.values()) == {F(1, comb(n+k-1, k))}
    return all_words


def law(n, w, r):
    weights = sorted(x % r for x in w)
    sizes = Counter(weights)
    groups = [multiset(n, k) for k in sizes.values()]
    words = list(product(*groups))
    rows = [merged(sum(seq, ()), weights, n, r) for seq in words]
    M = prod(comb(n+k-1, k) for k in sizes.values())
    assert M == len(rows) and M*symmetry(w, r) >= n**len(w)
    # Given pivot counts, unpaired counts and pair totals per type,
    # every combination of feasible splits occurs once, even when
    # two formal words give the same vector modulo r.
    checked = 0
    for a in range(min(3, n)):
        for piv in combinations(range(n), a):
            tail = [j for j in range(n) if j not in piv]
            pairs = list(zip(tail[::2], tail[1::2]))
            single = list(piv)+(tail[-1:] if len(tail) % 2 else [])
            cells = defaultdict(set)
            for seq in words:
                pinned = tuple(x.count(j) for x in seq for j in single)
                totals = tuple(x.count(i)+x.count(j) for x in seq for i, j in pairs)
                splits = tuple(x.count(i) for x in seq for i, _ in pairs)
                cells[pinned, totals].add(splits)
            for (_, totals), values in cells.items():
                assert values == set(product(*(range(t+1) for t in totals)))
                checked += 1
    print('n weights formal merged zero split_cells', n, w, M, len(set(rows)),
          rows.count((0,)*n), checked)
    return rows


def circuits(w, r=7):
    n = 3
    rows = law(n, w, r)
    # The same dictionary is fixed across all independent target draws.
    X = (0, 2, 3)
    sums = [sum(a*b for a, b in zip(v, X)) % r for v in rows]
    fibers = [[v for v, y in zip(rows, sums) if y == x] for x in range(r)]
    masses = Counter()
    masks = set()
    for q in (1, 2, 3):
        for ids in product(range(len(rows)), repeat=q):
            A = [rows[i] for i in ids]
            if rank(A, r) != q-1 or any(rank(A[:j]+A[j+1:], r) < q-1 for j in range(q)):
                continue
            masses[q] += 1
            # A column supported on exactly one row is impossible.
            hits = [sum(bool(v[j]) for v in A) for j in range(n)]
            assert 1 not in hits
            for where in combinations(range(3), q):
                goals = dict(zip(where, (sums[i] for i in ids)))
                masks.update(product(*([goals[j]] if j in goals else range(r) for j in range(3))))
    selected = set()
    for seq in product(range(r), repeat=3):
        choices = [fibers[x] for x in seq if fibers[x]]
        if any(rank(A, r) < len(A) for A in product(*choices)):
            selected.add(seq)
    assert selected == masks
    expected = sum(F(comb(3, q)*count, r**q) for q, count in masses.items())
    assert F(len(selected), r**3) <= expected
    print('circuit counts', sorted(masses.items()), 'offline streams', len(selected),
          'of', r**3, 'mean circuit count', expected)


def check_constants():
    # Logarithmic estimate via 2 < e < 3 and exact powers.
    assert F(3, 4)**4 < F(1, 3)
    # 2 + ln(4096) < 2 + 12, and 14/4096 < 1/256.
    assert F(14, 4096) < F(1, 256)
    for m in range(2, 513):
        assert F(m, 2**(m-2)) <= 2
        n = max(32, 4*m)
        assert F(n, 1)-F(n, 4096)-1-F(n, 16) >= F(n+m, 2)
    # A large-circuit interior term. Occupied-pair bound includes all
    # class splits, regardless of dependence among the pivot entries.
    n = 65536
    q = n//4096
    tau = n//8192
    upper = F(comb(n, q-1)*tau**q, factorial(q))*F(3, 4)**(n//32)
    assert upper < F(1, 3)**(n//256)
    print('constant checks through m=512 and interior term n q', n, q, 'passed')


if __name__ == '__main__':
    for w in ((1, 1, 1), (1, 1, 2), (1, 2, 4), (1, -1)):
        circuits(w)
    for w in ((1, 1, 1, 1), (1, 1, -1, -1), (1, 2, 3)):
        law(6, w, 13)
    check_constants()
