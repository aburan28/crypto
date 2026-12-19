"""Compare sequential insertion to GP's closed formula and PARI nullities."""
from ast import literal_eval
from itertools import permutations, combinations, product
from pathlib import Path
from sys import argv


def matrix(line):
    return [literal_eval("[" + row + "]") for row in line.strip("[]").split(";")]


lines = Path(argv[1]).read_text().splitlines()
A = literal_eval(lines[0])
B, C, D, *T = map(matrix, lines[1:9])
bounds = {int(s.split()[1]): int(s.split()[-1]) for s in lines if s.startswith("mask ")}
assert len(bounds) == 31


def kernel(c, z):
    k = len(z)
    rows = [c[i]+z[i] for i in range(k)]
    rows += [[z[j][i] for j in range(k)] + [z[i][j]^z[j][i] for j in range(k)]
             for i in range(k)]
    masks = [sum(x << i for i, x in enumerate(row)) for row in rows]
    return sum(all((x & r).bit_count() % 2 == 0 for r in masks) for x in range(4**k))


def insert(order):
    z = {}
    old = []
    for q in order:
        for i in old:
            u = 0
            for j in old:
                m = D[i][q] if i == j else T[q][i][j]
                z[i, j] ^= m
                u ^= m
            z[i, q] = u
            z[q, i] = B[i][q]^u
        z[q, q] = A[q] ^ (sum(z[q, i] for i in old) % 2)
        old.append(q)
    for i in old:
        assert sum(z[i, j] for j in old) % 2 == A[i]
        for j in old:
            assert z[i, j]^z[j, i] == B[i][j]
    return z


orders = 0
for k in range(1, 6):
    for indices in combinations(range(5), k):
        ref = insert(indices)
        for order in permutations(indices):
            assert insert(order) == ref
            orders += 1
        z = [[ref[i, j] for j in indices] for i in indices]
        c = [[C[i][j] for j in indices] for i in indices]
        assert kernel(c, z) == 2**bounds[sum(1 << i for i in indices)]
print(orders, "insertion orders and 31 enumerated kernels passed")

for k in range(1, 4):
    edges = list(combinations(range(k), 2))
    total = good = size = 0
    for bits in product((0, 1), repeat=k*k+len(edges)):
        z = [list(bits[i*k:(i+1)*k]) for i in range(k)]
        c = [[0]*k for _ in range(k)]
        for (i, j), bit in zip(edges, bits[k*k:], strict=True):
            c[i][j] = c[j][i] = bit
        r = kernel(c, z)
        total += 1
        good += r == 1
        size += r
    assert size*4**k == total*(3*4**k-2) and 3*good >= total
    print(k, "prime slots,", good, "nonsingular of", total, "total radical size", size)
