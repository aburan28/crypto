"""Exact unsigned ten-row census and independent rank / pivot checks."""
from collections import Counter
from itertools import combinations, permutations, product
from pathlib import Path
from math import factorial
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'g15'))
from fibers import rank, netrank

I = tuple(range(5))
perms = list(permutations(I))
inverse = {p: tuple(p.index(i) for i in I) for p in perms}
pairs = list(combinations(range(3), 2))


def conjugate(g, p):
    return tuple(g[p[i]] for i in inverse[g])


def templates():
    # First slot identifies plus positions with minus positions.
    done = set()
    for p, q in product(perms, repeat=2):
        if (p, q) in done:
            continue
        orbit = {(conjugate(g, p), conjugate(g, q)) for g in perms}
        done.update(orbit)
        seen = {0}
        for _ in I:
            seen |= {a[j] for a in (p, q) for j in seen}
        if len(seen) == 5:
            yield (I, p, q), len(orbit)
    assert len(done) == factorial(5)**2


def classes(p, q):
    seen = set()
    for i in I:
        if i in seen:
            continue
        c = []
        while i not in seen:
            seen.add(i)
            c.append(i)
            i = inverse[p][q[i]]
        yield tuple(c), tuple(5+p[j] for j in c)


def tags():
    for t in product(range(3), repeat=9):
        w = (0,)+t
        if len(set(w)) != 3 or w.index(2) < w.index(1):
            continue
        u = tuple(w[:5].count(i)-w[5:].count(i) for i in range(3))
        yield w, u


def A_matrix(ps):
    return [tuple(int(j == (i if i < 5 else inverse[p][i-5])) for p in ps for j in I)
            for i in range(10)]


def delta(A, w):
    return [tuple(x-y for x, y in zip(A[i], A[w.index(j)]))
            for i, j in enumerate(w) if i != w.index(j)]


def mixed(B, slots, r):
    # Find a dual functional killing the first block and all but one pivot.
    # Produce the actual row in reduced echelon form.
    seq = [j for i in slots for j in range(5*i, 5*i+5)]
    M = [[row[j] % r for j in seq] for row in B]
    pivots = []
    for col in range(15):
        h = len(pivots)
        pick = next((i for i in range(h, len(B)) if M[i][col]), None)
        if pick is None:
            continue
        M[h], M[pick] = M[pick], M[h]
        a = pow(M[h][col], -1, r)
        M[h] = [x*a % r for x in M[h]]
        for i in range(len(B)):
            if i != h and (b := M[i][col]):
                M[i] = [(x-b*y) % r for x, y in zip(M[i], M[h])]
        pivots.append(col)
    assert len(pivots) == 7
    for i, p in enumerate(pivots):
        if p in range(5, 10) and any(M[i][10:]):
            assert not any(M[i][:5])
            assert all(sum(M[i][j:j+5]) % r == 0 for j in (5, 10))
            return M[i][5:]
    return None


def cycle_rank(parts, w, u, r):
    # Pair incidence loses one rank per component. Add tag columns by
    # restricting to the left kernel, then subtract the three tag dimensions.
    assert any(x % r for x in u)
    two = False
    for pos, neg in parts:
        x = sum((w[a] == 0)-(w[b] == 0) for a, b in zip(pos, neg))
        y = sum((w[a] == 1)-(w[b] == 1) for a, b in zip(pos, neg))
        two |= bool((x*u[1]-y*u[0]) % r)
    return 10-len(parts)+1+two-3


def direct(ps, w, u, rr, r):
    A = A_matrix(ps)
    B = delta(A, w)
    assert rank(A, r) == 9 and netrank(A, w, 3, r) == 1
    assert all(rank([row[5*i:5*i+5] for row in B], r) == 4 for i in range(3))
    assert tuple(rank([row[i*5:i*5+5]+row[j*5:j*5+5] for row in B], r)
                 for i, j in pairs) == rr
    widths = []
    for i in range(3):
        row = mixed(B, [i]+[j for j in range(3) if i != j], r)
        expect = sum(rr[a] for a, pair in enumerate(pairs) if i in pair) > 11
        assert (row is not None) == expect
        if row:
            widths.append(sum(bool(x) for x in row))
    return min(widths)


def main():
    all_tags = list(tags())
    print('all three-tag partitions', len(all_tags))
    for r in (3, 5, 7, 101):
        hist = Counter(sum(x % r != 0 for x in u) for _, u in all_tags)
        print('support mod', r, sorted(hist.items()))
    valid = [(w, u) for w, u in all_tags if all(u)]
    assert len(valid) == 3630
    census, checks, widths = Counter(), set(), Counter()
    count = raw = screens = 0
    witness = None
    for ps, mult in templates():
        count += 1
        raw += mult
        cyc = [tuple(classes(ps[a], ps[b])) for a, b in pairs]
        assert rank(A_matrix(ps), 101) == 9
        for index, (w, u) in enumerate(valid):
            rr = tuple(cycle_rank(c, w, u, 101) for c in cyc)
            gains = tuple(sum(rr[a] for a, pair in enumerate(pairs) if i in pair)-11
                          for i in range(3))
            assert min(gains) >= 0 and max(gains) > 0
            census[sum(x > 0 for x in gains)] += mult
            # Audit the preliminary symmetric pair-rank screen that missed
            # the positive dimension of BOTH residual images' intersection.
            screened = (rr == (6, 6, 6) and
                        all(w[j] != w[5+p[j]] for p in ps for j in I))
            screens += screened
            if (ps, rr) not in checks or screened or index % 239 == 0:
                widths[direct(ps, w, u, rr, 101)] += 1
                checks.add((ps, rr))
                if screened:
                    assert gains == (1, 1, 1)
                    witness = ps, w, u
    # Independent count of transitive ordered pairs of permutations using
    # the size of the orbit of zero. Both permutations preserve the complement.
    from math import comb
    tr = [0]
    for n in range(1, 6):
        tr.append(factorial(n)**2-sum(comb(n-1, k-1)*tr[k]*factorial(n-k)**2
                                      for k in range(1, n)))
    assert raw == tr[5] and sum(census.values()) == raw*len(valid)
    print('connected conjugacy representatives', count, 'labelled after first matching fixed', raw)
    print('representative x partition cases', count*len(valid))
    print('weighted cases by number of mixed eliminations', sorted(census.items()))
    print('direct checks by smallest returned row support', sorted(widths.items()))
    print('preliminary screen cases', screens, 'example', witness)
    assert screens == 6 and witness
    # Separate independent composite of field, rank and support checks.
    ps = witness[0]
    for r in (3, 5, 7):
        done = 0
        for w, u in all_tags:
            assert netrank(A_matrix(ps), w, 3, r) == int(any(x % r for x in u))
            if all(x % r for x in u):
                rr = tuple(cycle_rank(tuple(classes(ps[a], ps[b])), w, u, r)
                           for a, b in pairs)
                if done % 37 == 0:
                    direct(ps, w, u, rr, r)
                done += 1
        print('field', r, 'one-template tag ranks', len(all_tags), 'full support', done)


if __name__ == '__main__':
    main()
