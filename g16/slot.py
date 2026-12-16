"""Direct enumeration of small systems and independent graph / rank checks."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import ceil
from six import enc, h, r, seeds, N, rank, fields, partitions


def classify(B, c, k):
    # A spanning forest gives each variable as a signed affine function.
    # Intersect root constraints by enumerating the five root values.
    edges = [[] for _ in range(k)]
    pins = [[] for _ in range(k)]
    for row, d in zip(B, c):
        nz = [j for j, a in enumerate(row) if a]
        i = nz[0]
        if len(nz) == 1:
            pins[i].append(d*pow(row[i], -1, r) % r)
        else:
            j = nz[1]
            for a, b in ((i, j), (j, i)):
                edges[a].append((b, -row[a]*row[b], d*row[b]))
    remaining = set(range(k))
    free = 0
    fixed = []
    while remaining:
        root = min(remaining)
        valid = []
        for value in range(r):
            x, stack = {root: value}, [root]
            ok = True
            while stack:
                i = stack.pop()
                ok &= all(a == x[i] for a in pins[i])
                for j, s, t in edges[i]:
                    y = (s*x[i]+t) % r
                    if j in x:
                        ok &= x[j] == y
                    else:
                        x[j] = y
                        stack.append(j)
            if ok:
                valid.append(value)
        remaining -= x.keys()
        if not valid:
            return 'inconsistent', 0
        if len(valid) == 1:
            fixed.append(root)
        else:
            assert len(valid) == r
            free += 1
    return ('pin' if fixed else 'pair'), free


def test(k):
    # Every nonzero signed difference up to scaling the equation by -1.
    rows = [tuple(2*int(i == a) for i in range(k)) for a in range(k)]
    rows += [tuple(int(i == a)+s*int(i == b) for i in range(k))
             for a, b in combinations(range(k), 2) for s in (1, -1)]
    weights = {}
    for w in (3, 7, 12):
        base = seeds(w)
        for n in sorted({max(map(len, base)), max(k, ceil(F(w*r, h)))}):
            mass = Counter()
            for xs, count in base.items():
                if len(xs) <= n:
                    for x in permutations(xs, k):
                        mass[x] += count
            weights[w, n] = mass
    stats, peak = Counter(), Counter()
    for length in range(1, 4):
        for B in combinations(rows, length):
            a = rank(B, r)
            brute = Counter()
            counts = {key: Counter() for key in weights}
            for x in product(range(r), repeat=k):
                c = tuple(sum(i*j for i, j in zip(row, x)) % r for row in B)
                brute[c] += 1
                for key, mass in weights.items():
                    counts[key][c] += mass[x]
            for c in product(range(r), repeat=length):
                case, f = classify(B, c, k)
                stats[case] += 1
                if case == 'inconsistent':
                    assert brute[c] == 0
                    continue
                assert brute[c] == r**f and f == k-a
                for (w, n), obs in counts.items():
                    ratio = F(obs[c], N)/(F(w, h)*n**f)
                    assert ratio <= 1
                    peak[case] = max(peak[case], ratio)
    print('variables', k, 'caps', sorted(weights), 'systems', sorted(stats.items()),
          'peak ratio', sorted((s, str(z)) for s, z in peak.items()))


def matchings(indices):
    if not indices:
        yield ()
        return
    i = indices[0]
    for j in indices[1:]:
        for rest in matchings(tuple(v for v in indices[1:] if v != j)):
            yield ((i, j),)+rest


def check_matching():
    # Each column connects two rows. A null vector alternates along edges.
    counts = Counter()
    for slots in product(matchings(tuple(range(6))), repeat=3):
        edges = sum(slots, ())
        A = [tuple(int(i in e) for e in edges) for i in range(6)]
        colors = {0: 1}
        for _ in range(6):
            for i, j in edges:
                if i in colors:
                    colors.setdefault(j, -colors[i])
                if j in colors:
                    colors.setdefault(i, -colors[j])
        bip = len(colors) == 6 and all(colors[i] == -colors[j] for i, j in edges)
        for field in (3, 5):
            circuit = (rank(A, field) == 5 and
                       all(rank(A[:j]+A[j+1:], field) == 5 for j in range(6)))
            assert circuit == bip
        counts['circuit' if bip else 'other'] += 1
    print('all 3-slot perfect matchings', sorted(counts.items()))
    z = fields(3)
    for field in (3, 5):
        active = Counter()
        for p in partitions(6):
            s = sum(sum((-1)**i for i, a in enumerate(p) if a == j) % field != 0
                    for j in set(p))
            active[s] += 1
            if field == 5:
                assert z[p][1] == s
        print('projected support over', field, sorted(active.items()))


def caution():
    # Slot tests use only a pair, even with many independent equations.
    x = max(combinations(range(r), 3),
            key=lambda x: sum(v for s, v in seeds(3).items() if set(x) <= set(s)))
    prob = F(sum(v for s, v in seeds(3).items() if set(x) <= set(s)), N)
    assert prob > F(3, h)**3
    print('three pinned classes', x, 'codes', tuple(enc[i] for i in x),
          'pin probability', prob, 'product', F(3, h)**3)


if __name__ == '__main__':
    for k in range(1, 5):
        test(k)
    check_matching()
    caution()
