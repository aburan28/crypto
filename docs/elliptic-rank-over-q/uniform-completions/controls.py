"""Check the binary incidence proof using full orbits of alternating matrices."""
from itertools import combinations
from random import Random


def pair(i, j, n):
    return (1 << (n*i+j)) | (1 << (n*j+i))


def span(basis):
    out = [0]
    for b in basis:
        out += [x ^ b for x in out]
    return out


def row(M, x, n, mask):
    out = 0
    while x:
        i = (x & -x).bit_length()-1
        out ^= M >> (n*i)
        x &= x-1
    return out & mask


def run(m):
    n, q = 2*m, 1 << m
    mask = q*q-1
    coords = list(combinations(range(m), 2))
    blocks = [pair(i, m+i, n) for i in range(m)]
    both = [pair(i, j+m, n) ^ pair(j, i+m, n) for i, j in coords]
    changes = span(blocks+both)
    reps = [pair(i, j, n) for i, j in coords]
    reps += [pair(i+m, j+m, n) for i, j in coords]
    reps += [pair(i, j+m, n) for i, j in coords]
    if m <= 3:
        seeds = span(reps)
    else:
        rng = Random(41)
        seeds = [0]+[sum(b for b in reps if rng.getrandbits(1)) for _ in range(7)]
    planes = [[a*v for a in range(q)] for v in (1, q, q+1)]
    axes = [[p[1 << i] for i in range(m)] for p in planes]
    # For a binary a, the update has cross block a times its transpose.
    shifts = [sum(pair(i, j+m, n) for i in range(m) for j in range(m)
                  if a >> i & 1 and a >> j & 1) for a in range(q)]
    assert set(shifts) <= set(changes)
    # The mixed update at a=e1+e2 cannot be obtained by diagonal changes alone.
    if m >= 2:
        assert shifts[3] not in span(blocks)
    orth = [sum(all(not (row(M, x, n, mask) & y).bit_count() % 2 for M in shifts)
                for y in range(q*q)) for x in range(q*q)]
    assert orth[0] == q*q
    assert all(orth[x] == (q if any(x in p for p in planes) else 2)
               for x in range(1, q*q))
    worst = len(changes)
    bad_weight = 0
    for seed in seeds:
        allowed = [[x for x in p if all(not (row(seed, x, n, mask) & y).bit_count() % 2
                                         for y in basis)]
                   for p, basis in zip(planes, axes)]
        b = sum(len(v) < q for v in allowed)
        weight = [1]*(q*q)
        for p, v in zip(planes, allowed):
            for x in p[1:]:
                weight[x] = (5 if b >= 2 or len(v) < q else 1) if x in v else 0
        budget = sum(w*h for w, h in zip(weight, orth))
        assert 2*budget <= 21*q*q
        good, visible, total = set(), [], 0
        for D in changes:
            M = seed ^ D
            radical = [x for x in range(q*q) if not row(M, x, n, mask)]
            assert all(weight[x] for x in radical)
            cost = sum(weight[x] for x in radical)
            total += cost
            if len(radical) == 1:
                good.add(M)
            elif len(radical) == 4 and any(
                    (row(S, radical[1], n, mask) & radical[2]).bit_count() % 2 for S in shifts):
                visible.append(M)
            else:
                assert cost >= 16
                bad_weight += len(radical) == 4
        for M in visible:
            assert 4*sum((M ^ S) in good for S in shifts) >= q
        assert len(visible) <= 4*len(good)
        assert total*q*q <= budget*len(changes)
        assert 126*len(good) >= 11*len(changes)
        worst = min(worst, len(good))
    if m >= 2:
        assert bad_weight > 0  # Unit weights would give only four here.
    print(n, "dimensions,", len(seeds), "orbits, minimum good", worst, "of", len(changes),
          "invisible planes", bad_weight)


for dimension in (1, 2, 3, 4):
    run(dimension)
