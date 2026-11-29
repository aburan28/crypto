"""Small exact E40 affine helpers used by the interval controls."""


def sqrt_mod(value, p):
    value %= p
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


def mul(point, n, p):
    result = None
    while n:
        if n & 1:
            result = add(result, point, p)
        point = add(point, point, p)
        n >>= 1
    return result


def interval_points(p, bound):
    points = []
    for x in range(bound):
        y = sqrt_mod(x * x * x - 3 * x + 40, p)
        if y is not None:
            points.append((x, y))
            if y:
                points.append((x, -y % p))
    return points
