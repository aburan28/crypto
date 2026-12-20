"""Independent transpose and permutation tests over the binary field."""
from itertools import product


def apply(rows, x):
    return sum(((r & x).bit_count() % 2) << i for i, r in enumerate(rows))


def transpose(rows):
    return [sum(((r >> j) & 1) << i for i, r in enumerate(rows))
            for j in range(len(rows))]


def kernel(rows):
    return sum(apply(rows, x) == 0 for x in range(1 << len(rows)))


for m in range(1, 5):
    # A row mask has m bits. Use separate input and output enumerations.
    size = 1 << m
    counts = {}
    for rows in product(range(size), repeat=m):
        left = kernel(transpose(rows))
        right = kernel(rows)
        assert left == right
        counts[left] = counts.get(left, 0) + 1
    assert sum(counts.values()) == 2**(m*m)
    print(m, "by", m, "transpose counts", sorted(counts.items()))

# Replacing the transpose by a different block can leave an invisible plane.
assert kernel([0, 0]) == 4 and kernel([1, 2]) == 1

# D_S has off-diagonal blocks S and zero diagonal blocks.
# With only coordinate changes on four pairs, S ranges over diagonal matrices.
d = 4
diag = {tuple(b << i for i, b in enumerate(bits))
        for bits in product(range(2), repeat=d)}


def change(rows, a):
    return tuple(r ^ (a if (a >> i) & 1 else 0) for i, r in enumerate(rows))


for i in range(d):
    assert {change(S, 1 << i) for S in diag} == diag
assert {change(S, 3) for S in diag}.isdisjoint(diag)
good = sum(kernel(S) == 1 for S in diag)
assert good == 1 and 126*good < 11*len(diag)
print("Diagonal changes alone violate 11/126 with", good, "good form in", len(diag))

# Restore all symmetric shifts and count by exact enumeration.
pairs = [(i, j) for i in range(d) for j in range(i, d)]
symmetric = set()
for mask in range(1 << len(pairs)):
    rows = [0]*d
    for k, (i, j) in enumerate(pairs):
        if (mask >> k) & 1:
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    symmetric.add(tuple(rows))
for a in range(1 << d):
    assert {change(S, a) for S in symmetric} == symmetric
good = sum(kernel(S) == 1 for S in symmetric)
assert 126*good >= 11*len(symmetric)
print("Full shifts restored,", good, "good forms in", len(symmetric))
