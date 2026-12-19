"""Enumerate maps from generator images, testing both compositions elementwise."""
from itertools import product


def group(moduli):
    return list(product(*(range(m) for m in moduli)))


def scale(x, k, moduli):
    return tuple(k*a % m for a, m in zip(x, moduli))


def homs(a, b):
    choices = [[y for y in group(b) if not any(scale(y, n, b))] for n in a]
    for images in product(*choices):
        yield {x: tuple(sum(c*y[i] for c, y in zip(x, images)) % n
                        for i, n in enumerate(b)) for x in group(a)}


def layer(a, i):
    return {scale(x, 2**i, a) for x in group(a)
            if not any(scale(x, 2**(i+1), a))}


groups = [(), (2,), (4,), (8,), (2, 2), (2, 4)]
tested = strict = reverse = 0
for a, b in product(groups, repeat=2):
    da = {x: scale(x, 2, a) for x in group(a)}
    db = {x: scale(x, 2, b) for x in group(b)}
    la, lb = [[len(layer(c, i)) for i in range(4)] for c in (a, b)]
    for f, g in product(homs(a, b), homs(b, a)):
        if any(g[f[x]] != y for x, y in da.items()):
            continue
        tested += 1
        if any(la[i+1] > lb[i] for i in range(3)):
            raise ValueError((a, b, f, g))
        if any(f[g[x]] != y for x, y in db.items()):
            continue
        reverse += 1
        strict += int(any(x > y for x, y in zip(la, lb)))
        if any(lb[i+1] > la[i] for i in range(3)):
            raise ValueError((b, a, g, f))
if not strict or not tested > reverse > strict:
    raise ValueError("missing negative controls")
if len(layer((8,), 2)) <= len(layer((2,), 1)):
    raise ValueError("degree-four quotient should defeat the one-step claim")
print(tested, "one composition,", reverse, "both,", strict, "same-level failures")
