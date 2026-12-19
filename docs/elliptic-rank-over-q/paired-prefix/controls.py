"""Compute character images on restricted symplectic planes by enumeration."""
from itertools import combinations_with_replacement, product


def counts(elements, modulus, k):
    sizes = [len({(u*2**i % modulus, v*2**i % modulus) for u, v in elements})
             for i in range(k+1)]
    if sizes[-1] != 1 or any(s & (s-1) for s in sizes):
        raise ValueError(sizes)
    return [a.bit_length()-b.bit_length() for a, b in zip(sizes, sizes[1:])]


def plane(k, a):
    modulus = 2**a
    killed = [x for x in range(modulus) if (x*2**k) % modulus == 0]
    gen = killed[1]
    points = list(product(killed, repeat=2))
    chars = {(u*gen % modulus, -v*gen % modulus) for u, v in points}
    return counts(points, modulus, k), counts(chars, modulus, k)


cases = 0
for k in range(1, 6):
    data = {a: plane(k, a) for a in range(1, 2*k+2)}
    if data[2*k-1] == data[2*k] or data[2*k] != data[2*k+1]:
        raise ValueError("incorrect boundary")
    for length in range(4):
        for blocks in combinations_with_replacement(data, length):
            for lines in range(4):
                group = [lines+sum(data[a][0][i] for a in blocks) for i in range(k)]
                image = [sum(data[a][1][i] for a in blocks) for i in range(k)]
                profile = group + [x-y for x, y in zip(group, image)][::-1]
                exact = [lines+2*sum(a > i for a in blocks) for i in range(2*k)]
                if profile != exact:
                    raise ValueError((k, blocks, lines, profile, exact))
                # Replace each pair of divisible lines by one finite plane.
                if any(data[2*k][1]) or data[2*k][0] != [2]*k:
                    raise ValueError("finite replacement detected")
                cases += 1
print(cases, "paired profiles passed, with strict boundary controls at k=1 through 5")
