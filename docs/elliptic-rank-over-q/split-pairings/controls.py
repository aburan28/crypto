"""Check affine corrections across subsets and the independent square translations."""
from itertools import product, combinations

tests = failures = 0
for k in range(1, 6):
    for owner, base, target, delta, slope in product(range(k), range(2), range(2),
                                                    range(1 << k), range(1 << k)):
        correction = delta ^ slope ^ ((base ^ target) << owner)
        for mask in range(1 << k):
            if not (mask >> owner & 1):
                continue
            before = base ^ ((delta & mask).bit_count() % 2)
            after = before ^ ((correction & mask).bit_count() % 2)
            goal = target ^ ((slope & mask).bit_count() % 2)
            tests += 1
            if after != goal:
                raise ValueError("affine correction")
            failures += (before ^ (((correction & ~(1 << owner)) & mask).bit_count() % 2)) != goal
if not failures:
    raise ValueError("missing owner control")
for n in range(2, 11):
    pairs = list(combinations(range(n), 2))
    for a, b in pairs:
        vectors = [(int(i == a), int(i == b)) for i in range(n)]
        changed = [(i,j) for i,j in pairs if
                   (vectors[i][0]*vectors[j][1] - vectors[i][1]*vectors[j][0]) % 2]
        if changed != [(a,b)]:
            raise ValueError("square action")
print(tests, "affine checks,", failures, "missing-owner failures, independent toggles through dimension ten")
