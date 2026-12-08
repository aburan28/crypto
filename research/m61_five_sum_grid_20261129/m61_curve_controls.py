"""Small stdlib-only E40 arithmetic shared by the finite controls."""

from collections import defaultdict


def sqrt_mod(value, p):
    value %= p
    if value == 0:
        return 0
    root = pow(value, (p + 1) // 4, p)
    return root if root * root % p == value else None


def neg(point, p):
    return None if point is None else (point[0], -point[1] % p)


def add(left, right, p):
    if left is None:
        return right
    if right is None:
        return left
    x, y = left
    u, v = right
    if x == u and (y + v) % p == 0:
        return None
    if left == right:
        slope = (3 * x * x - 3) * pow(2 * y, -1, p) % p
    else:
        slope = (v - y) * pow(u - x, -1, p) % p
    z = (slope * slope - x - u) % p
    return z, (slope * (x - z) - y) % p


def interval_points(p, bound):
    points = []
    for x in range(bound):
        y = sqrt_mod(x * x * x - 3 * x + 40, p)
        if y is not None:
            points.append((x, y))
            if y:
                points.append((x, -y % p))
    return points


def multiple(point, n, p):
    if n < 0:
        return neg(multiple(point, -n, p), p)
    value = None
    for _ in range(n):
        value = add(value, point, p)
    return value


def direct_dp(columns, degree, p):
    """Signed distinct-column group-ring coefficients e_0,...,e_degree."""
    states = [{None: 1}] + [{} for _ in range(degree)]
    operations = 0
    for point in columns:
        for k in range(degree, 0, -1):
            if not states[k - 1]:
                continue
            updated = defaultdict(int, states[k])
            for earlier, count in states[k - 1].items():
                updated[add(earlier, point, p)] += count
                updated[add(earlier, neg(point, p), p)] += count
                operations += 2
            states[k] = {at: count for at, count in updated.items() if count}
    return states, operations


def inverse_chord_two(target, p, bound):
    """Find unordered P1+P2=target with integer x in [0,bound)."""
    if target is None:
        raise ValueError("This control excludes the infinity target")
    u, v = target
    found = set()
    slope_roots = 0
    for x_sum in range(2 * bound - 1):
        root = sqrt_mod(u + x_sum, p)
        if root is None:
            continue
        for slope in {root, -root % p}:
            slope_roots += 1
            intercept = (-v - slope * u) % p
            product = (-3 - 2 * slope * intercept - x_sum * u) % p
            root_d = sqrt_mod(x_sum * x_sum - 4 * product, p)
            if root_d is None:
                continue
            x1 = ((x_sum + root_d) * ((p + 1) // 2)) % p
            x2 = ((x_sum - root_d) * ((p + 1) // 2)) % p
            if not (x1 < bound and x2 < bound):
                continue
            p1 = (x1, (slope * x1 + intercept) % p)
            p2 = (x2, (slope * x2 + intercept) % p)
            if (
                p1[1] * p1[1] - p1[0] ** 3 + 3 * p1[0] - 40
            ) % p == 0 and (
                p2[1] * p2[1] - p2[0] ** 3 + 3 * p2[0] - 40
            ) % p == 0 and add(p1, p2, p) == target:
                found.add(tuple(sorted((p1, p2))))
    return found, slope_roots


def random_curve_point(p, rng):
    while True:
        x = rng.randrange(p)
        y = sqrt_mod(x * x * x - 3 * x + 40, p)
        if y is not None:
            return (x, y if rng.randrange(2) else -y % p)
