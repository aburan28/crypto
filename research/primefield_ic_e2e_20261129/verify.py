#!/usr/bin/env python3
"""Independent affine replay and sparse modular rank for primefield_ic_e2e."""

import hashlib
import json
import sys
from pathlib import Path


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d <= n // d:
        if n % d == 0:
            return False
        d += 2
    return True


class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a, b

    def on_curve(self, point):
        if point is None:
            return True
        x, y = point
        return 0 <= x < self.p and 0 <= y < self.p and (
            y * y - x * x * x - self.a * x - self.b
        ) % self.p == 0

    def neg(self, point):
        return None if point is None else (point[0], (-point[1]) % self.p)

    def add(self, left, right):
        if left is None:
            return right
        if right is None:
            return left
        x1, y1 = left
        x2, y2 = right
        if x1 == x2 and (y1 + y2) % self.p == 0:
            return None
        if x1 == x2:
            slope = (3 * x1 * x1 + self.a) * pow(2 * y1, -1, self.p)
        else:
            slope = (y2 - y1) * pow(x2 - x1, -1, self.p)
        slope %= self.p
        x3 = (slope * slope - x1 - x2) % self.p
        y3 = (slope * (x1 - x3) - y1) % self.p
        return x3, y3

    def mul(self, scalar, point):
        result = None
        while scalar:
            if scalar & 1:
                result = self.add(result, point)
            point = self.add(point, point)
            scalar >>= 1
        return result


class SparseRank:
    def __init__(self, fb, lp, order):
        self.fb, self.lp, self.n = fb, lp, order
        self.target = fb + lp
        self.rhs = self.target + 1
        self.pivots = {}
        self.lp_rank = 0
        self.fb_rank = 0

    def add(self, row):
        for col in list(range(self.fb, self.target)) + list(range(self.fb)) + [self.target]:
            coefficient = row.get(col, 0)
            if coefficient == 0:
                continue
            pivot = self.pivots.get(col)
            if pivot is None:
                inverse = pow(coefficient, -1, self.n)
                self.pivots[col] = {
                    key: value * inverse % self.n for key, value in row.items() if value
                }
                if col < self.fb or col == self.target:
                    self.fb_rank += 1
                else:
                    self.lp_rank += 1
                return True
            for key, value in pivot.items():
                updated = (row.get(key, 0) - coefficient * value) % self.n
                if updated:
                    row[key] = updated
                else:
                    row.pop(key, None)
        assert not row.get(self.rhs, 0), "contradictory replayed row"
        return False

    def target_log(self):
        pivot = self.pivots.get(self.target)
        return None if pivot is None else pivot.get(self.rhs, 0)


def next_word(seed):
    mask = (1 << 64) - 1
    seed = (seed + 0x9E3779B97F4A7C15) & mask
    z = seed
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & mask
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & mask
    return seed, z ^ (z >> 31)


def verify(fixture_path, transcript_path, result_path):
    fixture_path = Path(fixture_path)
    fixture = json.loads(fixture_path.read_text())
    result = json.loads(Path(result_path).read_text())
    assert fixture["schema"] == "primefield-ic-e2e/v1"
    assert result["schema"] == "primefield-ic-e2e/result-v1"
    assert result["fixture_sha256"] == sha256(fixture_path)
    assert result["transcript_sha256"] == sha256(transcript_path)
    p, n = fixture["p"], fixture["order"]
    assert prime(p) and prime(n) and p <= (1 << 32) - 1
    curve = Curve(p, fixture["a"], fixture["b"])
    assert (4 * pow(curve.a, 3, p) + 27 * pow(curve.b, 2, p)) % p
    g, q = tuple(fixture["generator"]), tuple(fixture["target"])
    assert curve.on_curve(g) and curve.on_curve(q)
    assert curve.mul(n, g) is None and curve.mul(n, q) is None
    points_path = fixture_path.parent / fixture["points_csv"]
    assert result["points_sha256"] == sha256(points_path)
    points, roles = [], []
    for line in points_path.read_text().splitlines():
        if not line.strip():
            continue
        x, y, role = line.split(",")
        point = int(x), int(y)
        assert curve.on_curve(point) and curve.mul(n, point) is None
        assert role in {"fb", "lp"}
        points.append(point)
        roles.append(role)
    assert len({point[0] for point in points}) == len(points)
    fb = roles.count("fb")
    lp = roles.count("lp")
    assert (fb, lp) == (result["factor_base"], result["large_primes"])
    columns = []
    fb_col, lp_col = 0, fb
    for role in roles:
        if role == "fb":
            columns.append(fb_col)
            fb_col += 1
        else:
            columns.append(lp_col)
            lp_col += 1
    rank = SparseRank(fb, lp, n)
    seen = set()
    seed = int(fixture["query_seed_hex"].removeprefix("0x"), 16)
    query_index = 0
    current = None
    rows = 0
    useful = 0
    with open(transcript_path, encoding="utf-8") as stream:
        for line in stream:
            record = json.loads(line)
            requested = record["query_index"]
            assert query_index <= requested <= result["queries"]
            while query_index < requested:
                seed, word = next_word(seed)
                a = word % n
                seed, word = next_word(seed)
                b = word % n
                current = a, b, curve.add(curve.mul(a, g), curve.mul(b, q))
                query_index += 1
            a, b, r = current
            assert (a, b, r) == (
                record["a"],
                record["b"],
                tuple(record["r"]),
            )
            terms = tuple((int(i), int(c)) for i, c in record["terms"])
            assert terms and all(0 <= i < len(points) and c for i, c in terms)
            assert tuple(sorted(terms)) == terms
            assert len({i for i, _ in terms}) == len(terms)
            assert sum(roles[i] == "fb" for i, _ in terms) >= 2
            key = a, b, terms
            assert key not in seen
            seen.add(key)
            total = None
            for i, coefficient in terms:
                point = points[i] if coefficient > 0 else curve.neg(points[i])
                for _ in range(abs(coefficient)):
                    total = curve.add(total, point)
            assert total == r
            row = {}
            for i, coefficient in terms:
                row[columns[i]] = coefficient % n
            row[rank.target] = (-b) % n
            row[rank.rhs] = a
            raised = rank.add(row)
            assert raised == record["raised_rank"]
            useful += raised
            rows += 1
    assert rows == result["admitted_relations"]
    assert useful == result["useful_rows"]
    assert (rank.lp_rank, rank.fb_rank) == (result["lp_rank"], result["fb_rank"])
    recovered = rank.target_log()
    assert recovered == result["recovered_scalar"]
    if recovered is not None:
        assert curve.mul(recovered, g) == q
    return {"status": "pass", "rows": rows, "lp_rank": rank.lp_rank,
            "fb_rank": rank.fb_rank, "recovered_scalar": recovered}


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("usage: verify.py fixture.json transcript.jsonl result.json")
    print(json.dumps(verify(*sys.argv[1:]), sort_keys=True))
