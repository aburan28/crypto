"""Toy, coordinate-input m=6 relation recovery, with full lookup cost charged.

The witness oracle is an exhaustive six-sum table. It is deliberately much
slower than the desired O(B²) algorithm; this tests the row/rank logic only.
No discrete-log table is used by the attack.
"""

from itertools import combinations, product
from math import isqrt
from random import Random
from statistics import median

P = 131071
R = 3541
COFACTOR = 37
ORDER = R * COFACTOR
BOUND = 18


class Curve:
    def __init__(self):
        self.adds = 0

    def add(self, a, b):
        if a is None:
            return b
        if b is None:
            return a
        self.adds += 1
        x, y = a
        u, v = b
        if x == u and (y + v) % P == 0:
            return None
        if a == b:
            if y == 0:
                return None
            slope = (3 * x * x - 3) * pow(2 * y, -1, P) % P
        else:
            slope = (v - y) * pow(u - x, -1, P) % P
        z = (slope * slope - x - u) % P
        return z, (slope * (x - z) - y) % P

    def mul(self, a, k):
        out = None
        while k:
            if k & 1:
                out = self.add(out, a)
            a = self.add(a, a)
            k >>= 1
        return out


def neg(a):
    return None if a is None else (a[0], -a[1] % P)


def lift(x):
    v = (x * x * x - 3 * x + 40) % P
    y = pow(v, (P + 1) // 4, P)
    return (x, min(y, P - y)) if y * y % P == v else None


def insert_row(basis, row, rhs):
    vec = [x % R for x in row]
    rhs %= R
    for pivot, (old, old_rhs) in sorted(basis.items()):
        if vec[pivot]:
            factor = vec[pivot]
            vec = [(x - factor * y) % R for x, y in zip(vec, old)]
            rhs = (rhs - factor * old_rhs) % R
    pivot = next((i for i, x in enumerate(vec) if x), None)
    if pivot is None:
        assert rhs == 0
        return False
    inverse = pow(vec[pivot], -1, R)
    basis[pivot] = ([x * inverse % R for x in vec], rhs * inverse % R)
    return True


def solve_basis(basis, count):
    assert len(basis) == count and set(basis) == set(range(count))
    solution = [0] * count
    for pivot in range(count - 1, -1, -1):
        row, rhs = basis[pivot]
        solution[pivot] = (rhs - sum(row[j] * solution[j] for j in range(pivot + 1, count))) % R
    return solution


def build_table(curve, base):
    table = {}
    tuples = 0
    for indexes in combinations(range(len(base)), 6):
        for signs in product((-1, 1), repeat=6):
            witness = tuple(zip(indexes, signs))
            total = None
            for index, sign in witness:
                total = curve.add(total, base[index] if sign == 1 else neg(base[index]))
            table.setdefault(total, witness)
            tuples += 1
    return table, tuples


def setup_oracle():
    curve = Curve()
    raw = [point for x in range(BOUND) if (point := lift(x)) is not None]
    base = [curve.mul(point, COFACTOR) for point in raw]
    assert len(base) == 9 and all(point is not None for point in base)
    assert len(set(base + [neg(point) for point in base])) == 2 * len(base)
    projection_adds = curve.adds
    table, tuples = build_table(curve, base)
    return base, table, tuples, projection_adds, curve.adds


def attack(g, q, base, table):
    """Input is G and coordinates of Q only; no target scalar enters here."""
    curve = Curve()
    rng = Random(20261129)
    basis = {}
    queries = hits = independent = 0
    seen_targets = set()
    while len(basis) < len(base) + 1 and queries < 10000:
        a, b = rng.randrange(R), rng.randrange(1, R)
        target = curve.add(curve.mul(g, a), curve.mul(q, b))
        queries += 1
        seen_targets.add(target)
        witness = table.get(target)
        if witness is None:
            continue
        hits += 1
        row = [0] * len(base) + [-b]
        check = None
        for index, sign in witness:
            row[index] = sign
            check = curve.add(check, base[index] if sign == 1 else neg(base[index]))
        assert check == target
        independent += insert_row(basis, row, a)
    assert len(basis) == len(base) + 1
    recovered = solve_basis(basis, len(base) + 1)
    charged_adds = curve.adds
    assert curve.mul(g, recovered[-1]) == q
    assert all(curve.mul(g, log) == point for log, point in zip(recovered, base))
    return {
        "queries": queries, "distinct_queries": len(seen_targets),
        "hits": hits, "independent": independent,
        "query_adds": charged_adds, "validation_adds": curve.adds - charged_adds,
        "recovered_d": recovered[-1],
    }


def rho(g, q):
    """Matched-target Floyd rho, counting curve additions including doubling."""
    curve = Curve()

    def step(state):
        point, a, b = state
        bucket = 0 if point is None else point[0] % 3
        if bucket == 0:
            return curve.add(point, g), (a + 1) % R, b
        if bucket == 1:
            return curve.add(point, q), a, (b + 1) % R
        return curve.add(point, point), 2 * a % R, 2 * b % R

    for restart in range(16):
        a0, b0 = 1 + restart, 2 + restart
        seed = curve.add(curve.mul(g, a0), curve.mul(q, b0))
        tortoise = hare = (seed, a0, b0)
        for iteration in range(1, 2 * R + 1):
            tortoise = step(tortoise)
            hare = step(step(hare))
            if tortoise[0] == hare[0]:
                denominator = (hare[2] - tortoise[2]) % R
                if denominator:
                    log = (tortoise[1] - hare[1]) * pow(denominator, -1, R) % R
                    assert curve.mul(g, log) == q
                    return curve.adds, iteration, restart
                break
    raise AssertionError("rho failed across deterministic restarts")


def main():
    assert all(R % divisor for divisor in range(2, isqrt(R) + 1))
    exact_order = 1
    for x in range(P):
        rhs = (x * x * x - 3 * x + 40) % P
        exact_order += 1 if rhs == 0 else 2 if pow(rhs, (P - 1) // 2, P) == 1 else 0
    assert exact_order == ORDER
    curve = Curve()
    g = next(
        candidate
        for x in range(1, 100)
        if (point := lift(x)) is not None
        and (candidate := curve.mul(point, COFACTOR)) is not None
    )
    assert g is not None and curve.mul(g, R) is None
    chosen_d = 2026
    q = curve.mul(g, chosen_d)
    base, table, tuples, projection_adds, setup_adds = setup_oracle()
    result = attack(g, q, base, table)
    rho_adds, rho_iters, restarts = rho(g, q)
    assert result["recovered_d"] == chosen_d
    print("toy_p", P, "group_order", ORDER, "prime_subgroup", R, "bound", BOUND)
    print("base_columns", len(base), "six_signed_tuples", tuples,
          "lookup_targets", len(table), "B_squared", len(base) ** 2)
    print("coordinate_queries", result["queries"], "distinct_targets", result["distinct_queries"],
          "witness_hits", result["hits"], "rank", result["independent"],
          "recovered_target_log", result["recovered_d"])
    print("lookup_setup_adds", setup_adds,
          "base_projection_adds", projection_adds,
          "target_query_adds", result["query_adds"],
          "target_total_adds", setup_adds + result["query_adds"],
          "excluded_validation_adds", result["validation_adds"])
    print("matched_rho_adds", rho_adds, "rho_iterations", rho_iters, "rho_restarts", restarts)

    # Complete toy subgroup screen. The caller knows d only to construct and
    # verify Q; attack sees only its coordinates and the target-independent table.
    queries = []
    charged = []
    challenge = None
    for d in range(1, R):
        challenge = curve.add(challenge, g)
        result = attack(g, challenge, base, table)
        assert result["recovered_d"] == d
        queries.append(result["queries"])
        charged.append(result["query_adds"])
    assert curve.add(challenge, g) is None
    print("full_subgroup_controls", len(queries), "all_logs_recovered", True,
          "min_queries", min(queries), "median_queries", median(queries),
          "max_queries", max(queries), "total_queries", sum(queries))
    print("all_controls_shared_setup_adds", setup_adds,
          "all_controls_query_adds", sum(charged))


if __name__ == "__main__":
    main()
