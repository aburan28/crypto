"""Frozen exact EC order and multiplicative pairing embedding-degree screen."""

from math import isqrt


ROWS = (
    (43, 1, 0, 44, 11),
    (10007, 3, 6, 10039, 10039),
    (40009, 1, 12, 39901, 39901),
)


def factors(n):
    result = []
    for q in range(2, isqrt(n) + 1):
        if n % q == 0:
            result.append(q)
            while n % q == 0:
                n //= q
    if n > 1:
        result.append(n)
    return result


def prime(n):
    return n >= 2 and factors(n) == [n]


def curve_order(p, a, b):
    count = 1
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            count += 1
        else:
            legendre = pow(rhs, (p - 1) // 2, p)
            assert legendre in (1, p - 1)
            count += 2 if legendre == 1 else 0
    return count


for p, a, b, n, r in ROWS:
    assert prime(p) and prime(r)
    assert curve_order(p, a, b) == n and n % r == 0
    assert p % r != 0
    k = r - 1
    for q in factors(r - 1):
        while k % q == 0 and pow(p, k // q, r) == 1:
            k //= q
    assert pow(p, k, r) == 1
    assert all(pow(p, k // q, r) != 1 for q in factors(k))
    bits = pow(p, k).bit_length()
    print(f"p={p} a={a} b={b} curve_order={n} r={r} k={k} k_factors={factors(k)} field_bits={bits} sqrt_r_ceiling={isqrt(r - 1) + 1} exact=true")

print("EMBEDDING_BOUNDARY_OK=1")
