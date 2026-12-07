"""Independent signed group equation replay of the recorded S59 fixture."""
import json
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys

def lift(x, p, a, b):
    value = (x**3 + a*x + b) % p
    if value == 0:
        return ((x, 0),)
    if pow(value, (p-1)//2, p) != 1:
        return ()
    q = p - 1
    n = 0
    while q % 2 == 0:
        q //= 2
        n += 1
    z = next(t for t in range(2, p) if pow(t, (p-1)//2, p) == p-1)
    c, t, y = pow(z, q, p), pow(value, q, p), pow(value, (q+1)//2, p)
    while t != 1:
        i = next(k for k in range(1, n) if pow(t, 1 << k, p) == 1)
        h = pow(c, 1 << (n-i-1), p)
        c, t, y, n = h*h%p, t*h*h%p, y*h%p, i
    assert y*y%p == value
    return ((x,y), (x,(-y)%p))

def add(left, right, p, a):
    x, y = left
    u, v = right
    if x == u:
        if (y+v)%p == 0:
            return None
        m = (3*x*x+a) * pow(2*y, -1, p) % p
    else:
        m = (v-y)*pow(u-x, -1, p) % p
    w = (m*m-x-u)%p
    return w, (m*(x-w)-y)%p

def main():
    for line in Path(sys.argv[1]).read_text().splitlines():
        row = json.loads(line)
        if "target" not in row:
            continue
        p = int(row["p"])
        a, b = int(row["curve"]["a"]), int(row["curve"]["b"])
        g, zeta = int(row["tower"]["g"]), int(row["tower"]["zeta"])
        points = [
            lift(g * pow(zeta, i, p) % p, p, a, b)
            for i in range(1 << row["t"])
        ]
        sums = {}
        for xs, zs in combinations_with_replacement(points, 2):
            for left, right in product(xs, zs):
                total = add(left, right, p, a)
                if total is not None:
                    sums.setdefault(total, set()).add(tuple(sorted((left, right))))
        targets = lift(int(row["x_r"]), p, a, b)
        assert targets
        print(json.dumps({
            "target": row["target"], "p": p, "a": a, "b": b,
            "factor_base_points_up_to_sign": [xs[0] for xs in points if xs],
            "signed_targets": [
                {"point": target, "verified_relations": sorted(sums.get(target, ()))}
                for target in targets
            ],
        }))


if __name__ == "__main__":
    main()
