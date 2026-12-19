"""Recheck prime labels, all switch outcomes and transverse binary planes."""
from itertools import product
from math import isqrt
from pathlib import Path


def sign(a, p):
    return pow(a, (p-1)//2, p) == 1


def prime(p, roots):
    if p%8 != 1 or not sign(p, 257) or any(p%i == 0 for i in range(2, isqrt(p)+1)):
        raise ValueError(p)
    if sum((x**3+x+9)%p == 0 for x in range(p)) != roots:
        raise ValueError("roots", p)


def det(x, y):
    return ((x & 1)*(y >> 1) + (x >> 1)*(y & 1)) % 2


planes = []
for a, b in product(range(4), repeat=2):
    image = [0, a, b, a ^ b]
    if not any(det(i, v) for i, v in enumerate(image)):
        planes.append(image)
if planes != [[0]*4, list(range(4))]:
    raise ValueError(planes)
expected = []
for ps, q in [([2137, 99529], 17), ([47417, 55697, 73009], 433)]:
    prime(q, 0)
    for i, p in enumerate(ps):
        prime(p, 3)
        if sign(q, p) or not all(sign(r, p) for r in ps[:i]):
            raise ValueError(p)
    for mask in range(1 << len(ps)):
        if len(ps) == 2:
            for bits in range(4):
                active = sum((mask >> j & 1)*all(
                    not (bits >> k & 1) or sign(u, p) for k, u in enumerate([401, 89]))
                    for j, p in enumerate(ps))
                expected.append(f"{mask} {bits} {2*active} {2*(mask.bit_count()-active)}")
        else:
            expected.append(f"triple {mask} 0 {2*mask.bit_count()}")
for u in (401, 89):
    prime(u, 0)
prime(2713, 3)
if not sign(2137, 2713) or sign(17, 2713):
    raise ValueError("control labels")
expected.append("control 2713 gives two instead of four")
if Path("gp").read_text().splitlines() != expected:
    raise ValueError("GP comparison failed")
print("Two local planes, both finite families and the interaction control passed")
