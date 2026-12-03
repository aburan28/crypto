#!/usr/bin/env python3
"""Screen low-order power residues of the compact kernel derivative.

Run: PYTHONDONTWRITEBYTECODE=1 sage -python higher_residue_derivative_screen.py
The evaluator accepts coordinates only. Scalars label verification marks.
"""

import argparse
import json
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from sage.all import EllipticCurve, GF, ZZ, kronecker


P192 = 6277101735386680763835789423207666416083908700390324961279
R192 = 6277101735386680763835789423176059013767194773182842284081
B192 = int("64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1", 16)
GX = int("188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012", 16)
GY = int("07192B95FFC8DA78631011ED6B24CDD573F977A11E794811", 16)
RESIDUE_ORDERS = (2, 59, 118)


def derivative(curve, point, order):
    """T'(x(P)) = psi_(n+1)(P)/(psi_2(P) psi_n(P))."""
    x, two_y = point[0], 2 * point[1]
    field = x.parent()
    seed = {0: field(0), 1: field(1), 2: two_y,
            3: curve.division_polynomial(3)(x),
            4: curve.division_polynomial(4)(x) / two_y}

    @lru_cache(None)
    def psi(j):
        if j in seed:
            return seed[j]
        q = j // 2
        if j & 1:
            return psi(q + 2) * psi(q)**3 - psi(q - 1) * psi(q + 1)**3
        return psi(q) * (psi(q + 2) * psi(q - 1)**2
                         - psi(q - 2) * psi(q + 1)**2) / two_y

    n = (order - 1) // 2
    value = psi(n + 1) / (psi(2) * psi(n))
    assert value != 0
    return value


def residue_signature(curve, point, order, base_derivative):
    prime = int(curve.base_field().order())
    ratio = derivative(curve, point, order) / base_derivative
    return tuple(int(ratio**((prime - 1) // m)) for m in RESIDUE_ORDERS)


def panel(prime, a, b, base_xy, order, direct_product):
    field = GF(prime)
    curve = EllipticCurve(field, [a, b])
    generator = curve(*base_xy)
    assert curve.cardinality() == order and order * generator == curve(0)
    assert all((prime - 1) % m == 0 for m in RESIDUE_ORDERS)
    base = derivative(curve, generator, order)
    roots = None
    if direct_product:
        roots = sorted({int((j * generator)[0]) for j in range(1, (order + 1) // 2)})
        assert len(roots) == (order - 1) // 2
    seen = {m: {} for m in RESIDUE_ORDERS}
    buckets = {m: defaultdict(set) for m in RESIDUE_ORDERS}
    first_collision = {m: None for m in RESIDUE_ORDERS}
    rows = []
    limit = order - 1 if direct_product else 20
    for d in range(1, limit + 1):
        point = d * generator
        if roots is not None and d <= (order - 1) // 2:
            product = field(1)
            for root in roots:
                if root != int(point[0]):
                    product *= point[0] - root
            assert product == derivative(curve, point, order)
        signature = residue_signature(curve, point, order, base)
        expected = int(kronecker(ZZ(d), ZZ(order)))
        row = {"d": d, "x": int(point[0]), "y": int(point[1]),
               "expected": expected,
               "residues": list(signature)}
        if not direct_product:
            rows.append(row)
        for m, z in zip(RESIDUE_ORDERS, signature):
            buckets[m][z].add(expected)
            prior = seen[m].get(z)
            if prior is not None and prior["expected"] != expected \
                    and first_collision[m] is None:
                first_collision[m] = {"first": prior, "second": row}
            seen[m].setdefault(z, row)
    assert all(first_collision[m] is not None for m in RESIDUE_ORDERS)
    return {"prime": prime, "order": order, "base": list(base_xy),
            "markings": limit, "direct_derivative_checks": len(roots) if roots else 0,
            "observed_buckets": {str(m): len(buckets[m]) for m in RESIDUE_ORDERS},
            "mixed_sign_buckets": {str(m): sum(len(s) == 2 for s in buckets[m].values())
                                   for m in RESIDUE_ORDERS},
            "first_opposite_sign_collision": {str(m): first_collision[m]
                                              for m in RESIDUE_ORDERS},
            **({"rows": rows} if not direct_product else {})}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p192-x", type=int)
    parser.add_argument("--p192-y", type=int)
    args = parser.parse_args()
    if (args.p192_x is None) != (args.p192_y is None):
        parser.error("provide both P-192 coordinates")
    if args.p192_x is not None:
        curve = EllipticCurve(GF(P192), [-3, B192])
        point = curve(args.p192_x, args.p192_y)
        base = derivative(curve, curve(GX, GY), R192)
        print(json.dumps({"x": args.p192_x, "y": args.p192_y,
                          "residues": residue_signature(curve, point, R192, base)},
                         sort_keys=True))
        return
    control = panel(1063, 1, 38, (64, 278), 1009, True)
    target = panel(P192, -3, B192, (GX, GY), R192, False)
    assert control["direct_derivative_checks"] == 504
    assert control["mixed_sign_buckets"] == {"2": 2, "59": 56, "118": 91}
    assert [(target["first_opposite_sign_collision"][str(m)]["first"]["d"],
             target["first_opposite_sign_collision"][str(m)]["second"]["d"])
            for m in RESIDUE_ORDERS] == [(1, 3), (1, 6), (6, 11)]
    result = {"feature": "normalized T-prime power residue",
              "orders": RESIDUE_ORDERS, "control": control, "p192": target}
    path = Path(__file__).with_name("HIGHER_RESIDUE_DERIVATIVE_RESULTS.json")
    path.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"result": str(path), "control_marks": control["markings"],
                      "p192_marks": target["markings"]}, sort_keys=True))


if __name__ == "__main__":
    main()
