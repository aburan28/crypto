#!/usr/bin/env python3
"""Replay the shifted rational-kernel character from coordinate input.

Run: PYTHONDONTWRITEBYTECODE=1 sage -python shifted_kernel_trace_screen.py
Only the verification panel uses marking scalars. The evaluator uses x(Q).
"""

import argparse
import json
import time
from pathlib import Path

from sage.all import EllipticCurve, GF, ZZ, kronecker


P192 = 6277101735386680763835789423207666416083908700390324961279
R192 = 6277101735386680763835789423176059013767194773182842284081
B192 = int("64210519E59C80E70FA7E9AB72243049FEB8DEECC146B9B1", 16)
GX = int("188DA80EB03090F67CBF20EB43A18800F4FF0AFD82FF1012", 16)
GY = int("07192B95FFC8DA78631011ED6B24CDD573F977A11E794811", 16)
SHIFT_NAMES = ("0", "+1", "-1", "+s", "-s")


def chi(value, prime):
    return int(kronecker(ZZ(value), ZZ(prime)))


class ShiftedKernelCharacter:
    """A point-dependent five-bit coordinate feature, without DLP input."""

    def __init__(self, prime, a, b, order, base_x):
        self.prime = prime
        self.field = GF(prime)
        self.a = self.field(a)
        self.b = self.field(b)
        self.order = order
        self.base_x = self.field(base_x)
        trace = prime + 1 - order
        s = (self.field(1) - self.field(trace)).sqrt()
        self.shifts = (self.field(0), self.field(1), self.field(-1), s, -s)
        self.counts = {}
        self.base = tuple(self.character(self.base_x + delta)
                          for delta in self.shifts)

    def f(self, x):
        return x**3 + self.a * x + self.b

    def character(self, c):
        """Legendre of T(c), or T'(c) at a kernel root."""
        c = self.field(c)
        if c not in self.counts:
            f_c = self.f(c)
            assert f_c != 0
            companion = EllipticCurve(
                self.field, [0, 3 * c**2 + self.a, 0, 3 * c * f_c, f_c**2]
            )
            self.counts[c] = int(companion.cardinality())
        root = chi(self.f(c), self.prime) == 1
        count = self.counts[c]
        numerator = self.order - (self.prime + 1 - count) - (4 if root else 2)
        assert numerator % 4 == 0
        parity = 1 if (numerator // 4) % 2 == 0 else -1
        return -chi(-1, self.prime) * parity if root else parity

    def signature(self, x):
        x = self.field(x)
        if chi(self.f(x), self.prime) != 1:
            raise ValueError("x is not the coordinate of a rational curve point")
        return tuple(self.character(x + delta) * baseline
                     for delta, baseline in zip(self.shifts, self.base))


def direct_kernel_character(prime, roots, c):
    product = 1
    for root in roots:
        if root != c:
            product = product * (c - root) % prime
    return chi(product, prime)


def direct_companion_count(prime, a, b, c):
    chars = [chi(i, prime) for i in range(prime)]
    return prime + 2 + sum(
        chars[u] * chars[((c + u)**3 + a * (c + u) + b) % prime]
        for u in range(prime)
    )


def panel(prime, a, b, generator_xy, order, full_field):
    field = GF(prime)
    curve = EllipticCurve(field, [a, b])
    generator = curve(*generator_xy)
    assert curve.cardinality() == order
    assert order * generator == curve(0)
    assert order % 4 == 1
    evaluator = ShiftedKernelCharacter(prime, a, b, order, generator_xy[0])
    roots = sorted({int((d * generator)[0]) for d in range(1, order)}) if full_field else None
    if roots is not None:
        assert len(roots) == (order - 1) // 2
        for c in range(prime):
            assert evaluator.character(c) == direct_kernel_character(prime, roots, c)
        for c in (0, 1, 2, generator_xy[0]):
            assert evaluator.counts[field(c)] == direct_companion_count(prime, a, b, c)
    agreement = {name: 0 for name in SHIFT_NAMES}
    first_failure = {name: None for name in SHIFT_NAMES}
    rows = []
    seen = {}
    collision = None
    end = order - 1 if full_field else 64
    for d in range(1, end + 1):
        x = int((d * generator)[0])
        signature = evaluator.signature(x)
        expected = chi(d, order)
        if d <= (order - 1 if full_field else 16):
            for name, observed in zip(SHIFT_NAMES, signature):
                agreement[name] += observed == expected
                if observed != expected and first_failure[name] is None:
                    first_failure[name] = d
        key = tuple(signature)
        if not full_field:
            rows.append({"d": d, "x": x, "expected": expected,
                         "signature": list(signature)})
            prior = seen.get(key)
            if prior is not None and prior["expected"] != expected:
                collision = {"first": prior, "second": rows[-1]}
                break
            seen.setdefault(key, rows[-1])
    assert full_field or collision is not None
    return {
        "prime": prime, "order": order, "all_field_values_checked": prime if full_field else 0,
        "markings_screened": order - 1 if full_field else 16,
        "agreements": agreement, "first_failure_d": first_failure,
        "companion_counts": len(evaluator.counts),
        **({"rows_until_collision": rows, "first_opposite_sign_collision": collision}
           if not full_field else {}),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--p192-x", type=int, help="evaluate a rational P-192 x coordinate")
    args = parser.parse_args()
    if args.p192_x is not None:
        evaluator = ShiftedKernelCharacter(P192, -3, B192, R192, GX)
        print(json.dumps({"x": args.p192_x,
                          "signature": list(evaluator.signature(args.p192_x)),
                          "companion_counts": len(evaluator.counts)}, sort_keys=True))
        return
    start = time.perf_counter()
    controls = [panel(79, 1, 6, (19, 66), 97, True),
                panel(1009, 1, 24, (553, 748), 997, True)]
    target = panel(P192, -3, B192, (GX, GY), R192, False)
    assert [item["agreements"] for item in controls] == [
        {"0": 52, "+1": 62, "-1": 52, "+s": 64, "-s": 44},
        {"0": 494, "+1": 520, "-1": 476, "+s": 544, "-s": 504},
    ]
    assert target["agreements"] == {
        "0": 7, "+1": 10, "-1": 6, "+s": 8, "-s": 8,
    }
    collision = target["first_opposite_sign_collision"]
    assert (collision["first"]["d"], collision["second"]["d"]) == (17, 20)
    result = {"construction": "split-cover shifted rational-kernel character",
              "shift_names": SHIFT_NAMES, "controls": controls, "p192": target}
    path = Path(__file__).with_name("SHIFTED_KERNEL_TRACE_RESULTS.json")
    path.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"result": str(path), "seconds": round(time.perf_counter() - start, 3),
                      "p192_companion_counts": target["companion_counts"]}, sort_keys=True))


if __name__ == "__main__":
    main()
