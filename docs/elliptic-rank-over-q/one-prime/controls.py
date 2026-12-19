"""Exhaust all alternating matrices through dimension six."""
from itertools import combinations, product


def nonsingular(rows):
    rows = rows.copy()
    for i in range(len(rows)):
        pivot = next((j for j in range(i, len(rows)) if rows[j] >> i & 1), None)
        if pivot is None:
            return False
        rows[i], rows[pivot] = rows[pivot], rows[i]
        for j in range(i+1, len(rows)):
            if rows[j] >> i & 1:
                rows[j] ^= rows[i]
    return True


def shifts(rows):
    for bits in product(range(2), repeat=len(rows)//2):
        yield [r ^ (bits[j//2] << (j ^ 1)) for j, r in enumerate(rows)]


for k in range(1, 4):
    edges = [(a, b) for a, b in combinations(range(2*k), 2) if a//2 != b//2]
    total = 0
    for mask in range(1 << len(edges)):
        rows = [0]*(2*k)
        for i, (a, b) in enumerate(edges):
            if mask >> i & 1:
                rows[a] |= 1 << b
                rows[b] |= 1 << a
        good = sum(map(nonsingular, shifts(rows)))
        assert good >= 1
        if mask == 0:
            assert good == 1
            assert not any(nonsingular(r) for r in shifts(rows) if not r[0])
        total += good
    print(f"{2*k} dimensions, {1 << len(edges)} orbits, {total} nonsingular matrices")
assert not any(map(nonsingular, shifts([2, 0])))
print("Omitted block and asymmetric entry controls passed")
