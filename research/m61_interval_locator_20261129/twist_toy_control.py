"""Independent small-field positive control for nonsquare Semaev leaves.

Run ``python3 twist_toy_control.py`` from any directory.  The point arithmetic
below is independent of the selected-field C++ pair formula.
"""

from itertools import product


P = 131071
BOUND = 128


def sqrt_mod(value):
    value %= P
    root = pow(value, (P + 1) // 4, P)
    return root if root * root % P == value else None


def neg(point):
    return None if point is None else (point[0], -point[1] % P)


def add(left, right):
    """Group law for either y²=x³−3x±40; b never enters the formula."""
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y + v) % P == 0:
        return None
    if left == right:
        slope = (3 * x * x - 3) * pow(2 * y, -1, P) % P
    else:
        slope = (v - y) * pow(u - x, -1, P) % P
    z = (slope * slope - x - u) % P
    return z, (slope * (x - z) - y) % P


def cmul(a, b):
    """Product in Fp[i], i²=-1."""
    return ((a[0] * b[0] - a[1] * b[1]) % P,
            (a[0] * b[1] + a[1] * b[0]) % P)


def cadd(a, b):
    return ((a[0] + b[0]) % P, (a[1] + b[1]) % P)


def cneg(a):
    return (-a[0] % P, -a[1] % P)


def csub(a, b):
    return cadd(a, cneg(b))


def cinv(a):
    denominator = (a[0] * a[0] + a[1] * a[1]) % P
    inverse = pow(denominator, -1, P)
    return (a[0] * inverse % P, -a[1] * inverse % P)


def eadd(left, right):
    """E(Fp²) addition for y²=x³−3x+40."""
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and cadd(y, v) == (0, 0):
        return None
    if left == right:
        slope = cmul(csub(cmul((3, 0), cmul(x, x)), (3, 0)),
                     cinv(cmul((2, 0), y)))
    else:
        slope = cmul(csub(v, y), cinv(csub(u, x)))
    z = csub(csub(cmul(slope, slope), x), u)
    return z, csub(cmul(slope, csub(x, z)), y)


def main():
    assert P % 4 == 3
    twist = {}
    for x in range(BOUND):
        f = (x**3 - 3 * x + 40) % P
        root = sqrt_mod(-f)
        if f and root is not None:
            point = (-x % P, root)
            assert (point[1] ** 2 - (point[0] ** 3 - 3 * point[0] - 40)) % P == 0
            assert sqrt_mod(f) is None
            twist[x] = point

    triple = (8, 70, 127)
    assert all(x in twist for x in triple)
    signs = next(
        choices for choices in product((-1, 1), repeat=3)
        if add(add(*(twist[x] if s == 1 else neg(twist[x])
                     for x, s in zip(triple[:2], choices[:2]))),
               twist[triple[2]] if choices[2] == 1 else neg(twist[triple[2]])) is None
    )

    leaves = sorted(twist)
    by_x = {point[0]: index for index, point in enumerate(twist[x] for x in leaves)}
    seen = {}
    triple_hits = quadruple_collisions = 0
    for i, xi in enumerate(leaves):
        for j in range(i + 1, len(leaves)):
            xj = leaves[j]
            for second in (twist[xj], neg(twist[xj])):
                pair = add(twist[xi], second)
                assert pair is not None
                k = by_x.get(pair[0])
                if k is not None and k not in (i, j):
                    triple_hits += 1
                for old_i, old_j in seen.get(pair[0], ()):
                    if len({i, j, old_i, old_j}) == 4:
                        quadruple_collisions += 1
                seen.setdefault(pair[0], []).append((i, j))
    assert triple_hits > 0 and quadruple_collisions > 0

    rational = [(x, sqrt_mod(x**3 - 3 * x + 40)) for x in (0, 3)]
    assert all(y is not None for _, y in rational)
    target = add(rational[0], rational[1])
    assert target is not None
    total = None
    for x, sign in zip(triple, signs):
        z = twist[x][1]
        point = ((x, 0), (0, sign * z % P))
        total = eadd(total, point)
    assert total is None
    for x, y in rational:
        total = eadd(total, ((x, 0), (y, 0)))
    assert total == ((target[0], 0), (target[1], 0))

    print("toy_p", P, "bound", BOUND, "nonsquare_x", len(leaves))
    print("known_twist_zero_triple", triple, "signs", signs)
    print("toy_pair_x_triple_hits", triple_hits,
          "disjoint_quadruple_collisions", quadruple_collisions)
    print("five_x_false_lift_target", target,
          "x_inputs", triple + (0, 3), "fp2_sum_checked", True)


if __name__ == "__main__":
    main()
