"""Freeze split-domain Semaev ideals with deterministic local inputs."""

import hashlib
import json
import random
from pathlib import Path

from sage.all import EllipticCurve, GF, PolynomialRing, prod


def encode(poly):
    return [[list(exponents), int(coefficient)]
            for exponents, coefficient in sorted(poly.dict().items())]


def decode(ring, terms):
    return ring({tuple(exponents): coefficient for exponents, coefficient in terms})


def fingerprint(obj):
    payload = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def s3(x, y, z, a, b):
    return ((x - y)**2 * z**2 - 2 * ((x + y) * (x * y + a) + 2 * b) * z
            + (x * y - a)**2 - 4 * b * (x + y))


def summation(order, prime, a, b, target):
    field = GF(prime)
    names = [f"x{i}" for i in range(1, order)]
    extended = PolynomialRing(field, names + ["z", "w"], order="lex")
    *xs, z, w = extended.gens()
    if order == 3:
        result = s3(*xs, target, a, b)
    elif order == 4:
        x1, x2, x3 = xs
        result = s3(x1, x2, z, a, b).resultant(s3(x3, target, z, a, b), z)
    elif order == 5:
        x1, x2, x3, x4 = xs
        tail = s3(x3, x4, w, a, b).resultant(s3(target, z, w, a, b), w)
        result = s3(x1, x2, z, a, b).resultant(tail, z)
    else:
        raise ValueError(f"unsupported summation polynomial S{order}")
    ring = PolynomialRing(field, names, order="lex")
    return ring(result)


def fixture(spec):
    split, seed, order, prime, a, b, sizes, planted = spec
    rng = random.Random(seed)
    field = GF(prime)
    curve = EllipticCurve(field, [a, b])
    points = {}
    for x in range(prime):
        y2 = field(x)**3 + a * field(x) + b
        if y2.is_square():
            y = y2.sqrt()
            points[x] = curve(field(x), min(int(y), int(-y)))
    abscissae = sorted(points)
    roots = [sorted(rng.sample(abscissae, size)) for size in sizes]
    if seed in {10004, 10007, 10009, 20001, 20003, 20005, 20009, 20011, 20012, 20014, 20016}:
        assert len(set(sizes)) == 1
        roots = [roots[0]] * len(sizes)
    witness = None
    if planted:
        while True:
            proposed = [rng.choice(domain) for domain in roots]
            total = sum((points[x] for x in proposed), curve(0))
            if total:
                target, witness = int(total[0]), proposed
                break
    else:
        target = rng.choice(abscissae)
    poly = summation(order, prime, a, b, target)
    if planted and poly(*witness) != 0:
        raise RuntimeError(f"plant failed for seed {seed}")
    domains = [prod(x - root for root in domain)
               for x, domain in zip(poly.parent().gens(), roots, strict=True)]
    data = {"split": split, "seed": seed, "order": order, "prime": prime,
            "a": a, "b": b, "roots": roots, "target": target, "witness": witness,
            "generators": [encode(poly), *map(encode, domains)]}
    return {**data, "sha256": fingerprint(data)}


if __name__ == "__main__":
    cases = [fixture(spec) for spec in json.loads(Path("plan.json").read_text())["cases"]]
    Path("fixtures.json").write_text(json.dumps(cases, separators=(",", ":")) + "\n")
    for case in cases:
        print(case["seed"], case["order"], len(case["generators"][0]), case["sha256"])
