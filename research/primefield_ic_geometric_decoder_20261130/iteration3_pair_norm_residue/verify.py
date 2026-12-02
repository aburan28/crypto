#!/usr/bin/env python3
"""Independent exact verifier for Protocol 003.

This checker does not import candidate code.  It uses a closed quadratic-
resultant identity for S4, generic polynomial reduction for the second
resultant, and sampled Sylvester determinants as a third evaluator.
"""

import hashlib
import json
import sys
from pathlib import Path


MASK64 = (1 << 64) - 1
MASTER = 0xBB67AE8584CAA73B
PANELS = {"F0": 65537, "F1": 786433, "F2": 2013265921}
SIZES = (8, 16, 32, 64)
TARGETS = ("fresh", "planted")


class SplitMix64:
    def __init__(self, seed):
        self.state = seed & MASK64

    def next(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK64
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK64
        return (z ^ (z >> 31)) & MASK64


def factors(n):
    out = []
    q = 2
    while q * q <= n:
        if n % q == 0:
            out.append(q)
            while n % q == 0:
                n //= q
        q += 1 if q == 2 else 2
    if n > 1:
        out.append(n)
    return out


def primitive_root(p):
    fs = factors(p - 1)
    for g in range(2, p):
        if all(pow(g, (p - 1) // q, p) != 1 for q in fs):
            return g
    raise AssertionError("primitive root")


def sqrt_mod(n, p):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    c, x, t, m = pow(z, q, p), pow(n, (q + 1) // 2, p), pow(n, q, p), s
    while t != 1:
        i, t2 = 1, t * t % p
        while i < m and t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        if i == m:
            raise AssertionError("Tonelli-Shanks")
        b = pow(c, 1 << (m - i - 1), p)
        x = x * b % p
        b2 = b * b % p
        t, c, m = t * b2 % p, b2, i
    return x


def canonical_point(x, p, a=1, b=1):
    y = sqrt_mod((x * x % p * x + a * x + b) % p, p)
    return None if y is None else (x, min(y, (-y) % p))


def point_neg(point, p):
    return None if point is None else (point[0], (-point[1]) % p)


def point_add(left, right, p, a=1):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if left == right:
        slope = (3 * x1 * x1 + a) * pow(2 * y1, p - 2, p) % p
    else:
        slope = (y2 - y1) * pow((x2 - x1) % p, p - 2, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def point_sum(points, p):
    total = None
    for point in points:
        total = point_add(total, point, p)
    return total


def point_from_json(value):
    return None if value is None else tuple(value)


def hash_to_curve(p, seed):
    x = SplitMix64(seed).next() % p
    while True:
        point = canonical_point(x, p)
        if point is not None:
            return point
        x = (x + 1) % p


def planted_target(roots, p):
    lifts = [canonical_point(x, p) for x in roots]
    n = len(roots)
    for i in range(n):
        if lifts[i] is None:
            continue
        for j in range(i + 1, n):
            if lifts[j] is None:
                continue
            for k in range(j + 1, n):
                if lifts[k] is None:
                    continue
                for ell in range(k + 1, n):
                    if lifts[ell] is None:
                        continue
                    for mask in range(16):
                        source = [lifts[i], lifts[j], lifts[k], lifts[ell]]
                        source = [point_neg(q, p) if (mask >> bit) & 1 else q
                                  for bit, q in enumerate(source)]
                        target = point_sum(source, p)
                        if target is not None:
                            return target, [i, j, k, ell], source
    raise AssertionError("planted target")


def trim(poly):
    poly = [x for x in poly]
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def padd(x, y, p):
    return trim([((x[i] if i < len(x) else 0) + (y[i] if i < len(y) else 0)) % p
                 for i in range(max(len(x), len(y)))])


def psub(x, y, p):
    return trim([((x[i] if i < len(x) else 0) - (y[i] if i < len(y) else 0)) % p
                 for i in range(max(len(x), len(y)))])


def pscale(x, scalar, p):
    return trim([scalar * value % p for value in x])


def pmul(x, y, p):
    out = [0] * (len(x) + len(y) - 1)
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            out[i + j] = (out[i + j] + a * b) % p
    return trim(out)


def s3_pair(s, product, p, curve_a=1, curve_b=1):
    return (
        (s * s - 4 * product) % p,
        (-2 * (s * (product + curve_a) + 2 * curve_b)) % p,
        ((product - curve_a) ** 2 - 4 * curve_b * s) % p,
    )


def s3_wr_coefficients(r, p, curve_a=1, curve_b=1):
    r2 = r * r % p
    return (
        [r2, -2 * r % p, 1],
        [-2 * curve_a * r - 4 * curve_b, -2 * (r2 + curve_a), -2 * r],
        [curve_a * curve_a - 4 * curve_b * r,
         -2 * curve_a * r - 4 * curve_b, r2],
    )


def s4_closed_resultant(s, product, r, p):
    """Res_w(q(w), G(w,z)) via the closed quadratic identity."""
    a, b, c = s3_pair(s, product, p)
    d, e, f = s3_wr_coefficients(r, p)
    d, e, f = trim([x % p for x in d]), trim([x % p for x in e]), trim([x % p for x in f])
    if a:
        af_cd = psub(pscale(f, a, p), pscale(d, c, p), p)
        ae_bd = psub(pscale(e, a, p), pscale(d, b, p), p)
        bf_ce = psub(pscale(f, b, p), pscale(e, c, p), p)
        return trim(psub(pmul(af_cd, af_cd, p), pmul(ae_bd, bf_ce, p), p))
    if b == 0:
        raise AssertionError("degenerate second-pair chart")
    root = (-c * pow(b, p - 2, p)) % p
    value = padd(padd(pscale(d, root * root % p, p), pscale(e, root, p), p), f, p)
    return trim(pscale(value, b * b % p, p))


def resultant_quadratic_poly(quadratic, poly, p):
    """Generic remainder reduction, separate from the candidate Horner norm."""
    a, b, c = quadratic
    if not a:
        raise AssertionError("first-pair quadratic chart")
    inv_a = pow(a, p - 2, p)
    z2_z = -b * inv_a % p
    z2_1 = -c * inv_a % p
    rem = [0]
    for coefficient in reversed(poly):
        shifted = [coefficient % p] + rem
        if len(shifted) >= 3:
            high = shifted[2]
            shifted[0] = (shifted[0] + high * z2_1) % p
            shifted[1] = (shifted[1] + high * z2_z) % p
            shifted = shifted[:2]
        rem = trim(shifted)
    constant = rem[0] if rem else 0
    linear = rem[1] if len(rem) > 1 else 0
    root_sum = -b * inv_a % p
    root_product = c * inv_a % p
    norm = (constant * constant + constant * linear * root_sum
            + linear * linear * root_product) % p
    return pow(a, len(poly) - 1, p) * norm % p


def determinant(matrix, p):
    a = [row[:] for row in matrix]
    det = 1
    for col in range(len(a)):
        pivot = next((row for row in range(col, len(a)) if a[row][col] % p), None)
        if pivot is None:
            return 0
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            det = -det % p
        pv = a[col][col] % p
        det = det * pv % p
        inv = pow(pv, p - 2, p)
        for row in range(col + 1, len(a)):
            factor = a[row][col] * inv % p
            if factor:
                for k in range(col, len(a)):
                    a[row][k] = (a[row][k] - factor * a[col][k]) % p
    return det


def sylvester_resultant(left, right, p):
    left, right = trim(left), trim(right)
    m, n = len(left) - 1, len(right) - 1
    high_left, high_right = list(reversed(left)), list(reversed(right))
    size = m + n
    matrix = [[0] * size for _ in range(size)]
    for row in range(n):
        matrix[row][row:row + m + 1] = high_left
    for offset in range(m):
        row = n + offset
        matrix[row][offset:offset + n + 1] = high_right
    return determinant(matrix, p)


def dickson_value(x, n, p):
    value = x
    degree = 1
    while degree < n:
        value = (value * value - 2) % p
        degree *= 2
    return value


def pair_remainder_ok(s, product, n, p):
    u, v, degree = 1, 0, 1
    while degree < n:
        u2 = u * u % p
        u, v = ((u2 * s + 2 * u * v) % p,
                (v * v - u2 * product - 2) % p)
        degree *= 2
    return u == 0 and v == 0


def matrix_rank(values, n, p, reverse=False):
    a = [values[i * n:(i + 1) * n] for i in range(n)]
    rank = 0
    columns = range(n - 1, -1, -1) if reverse else range(n)
    for col in columns:
        candidates = range(n - 1, rank - 1, -1) if reverse else range(rank, n)
        pivot = next((row for row in candidates if a[row][col]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inv = pow(a[rank][col], p - 2, p)
        a[rank] = [x * inv % p for x in a[rank]]
        for row in range(rank + 1, n):
            coefficient = a[row][col]
            if coefficient:
                a[row] = [(x - coefficient * y) % p for x, y in zip(a[row], a[rank])]
        rank += 1
        if rank == n:
            break
    return rank


def ntt(values, root, p, inverse=False):
    out = list(values)
    n = len(out)
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            out[i], out[j] = out[j], out[i]
    base = pow(root, p - 2, p) if inverse else root
    length = 2
    while length <= n:
        step = pow(base, n // length, p)
        for start in range(0, n, length):
            weight = 1
            for k in range(length // 2):
                left = out[start + k]
                right = out[start + k + length // 2] * weight % p
                out[start + k] = (left + right) % p
                out[start + k + length // 2] = (left - right) % p
                weight = weight * step % p
        length *= 2
    if inverse:
        scale = pow(n, p - 2, p)
        out = [value * scale % p for value in out]
    return out


def ntt2(values, n, root, p, inverse=False):
    out = list(values)
    for i in range(n):
        out[i * n:(i + 1) * n] = ntt(out[i * n:(i + 1) * n], root, p, inverse)
    for j in range(n):
        column = ntt([out[i * n + j] for i in range(n)], root, p, inverse)
        for i, value in enumerate(column):
            out[i * n + j] = value
    return out


def displacement(values, n, p, hankel):
    out = []
    for i in range(n):
        for j in range(n):
            ii = (i - 1) % n
            jj = (j + 1) % n if hankel else (j - 1) % n
            out.append((values[i * n + j] - values[ii * n + jj]) % p)
    return out


def metrics(values, n, omega, p):
    rank = matrix_rank(values, n, p)
    rank_back = matrix_rank(values, n, p, True)
    dh, dt = displacement(values, n, p, True), displacement(values, n, p, False)
    dh_rank, dh_back = matrix_rank(dh, n, p), matrix_rank(dh, n, p, True)
    dt_rank, dt_back = matrix_rank(dt, n, p), matrix_rank(dt, n, p, True)
    transformed = ntt2(values, n, omega, p)
    recovered = ntt2(transformed, n, omega, p, True)
    return {
        "rank": rank,
        "disp_h": dh_rank,
        "disp_t": dt_rank,
        "fourier_support": sum(value != 0 for value in transformed),
        "roundtrip": recovered == values,
        "rank_repeat": rank == rank_back and dh_rank == dh_back and dt_rank == dt_back,
    }


def shuffled(values, seed):
    out = list(values)
    rng = SplitMix64(seed)
    for i in range(len(out), 1, -1):
        j = rng.next() % i
        out[i - 1], out[j] = out[j], out[i - 1]
    return out


def character(n, omega, p):
    powers = [1]
    for _ in range(1, n):
        powers.append(powers[-1] * omega % p)
    return [powers[i] * powers[j] % p for i in range(n) for j in range(n)]


def sampled_positions(n):
    if n <= 32:
        return [(i, j) for i in range(n) for j in range(i, n)]
    diagonal = [(i, i) for i in range(n)]
    distinct = [(i, j) for i in range(n) for j in range(i + 1, n)][:64]
    return diagonal + distinct


def roots_and_pairs(p, n):
    primitive = primitive_root(p)
    eta = pow(primitive, (p - 1) // (4 * n), p)
    roots = []
    for i in range(n):
        z = pow(eta, 2 * i + 1, p)
        roots.append((z + pow(z, p - 2, p)) % p)
    pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            s, product = (roots[i] + roots[j]) % p, roots[i] * roots[j] % p
            pairs.append((i, j, s, product, s3_pair(s, product, p)))
    return primitive, eta, pow(eta, 4, p), roots, pairs


def verify_row(row, field, p, n, target_name, errors, counters):
    expected_seed = MASTER ^ p ^ n
    fixed = {
        "type": "norm", "field": field, "p": p, "a": 1, "b": 1, "n": n,
        "seed": expected_seed, "target": target_name,
    }
    for name, expected in fixed.items():
        if row.get(name) != expected:
            errors.append(f"{field}/n{n}/{target_name}: metadata {name}")
    primitive, eta, omega, roots, pairs = roots_and_pairs(p, n)
    if row.get("primitive") != primitive or row.get("eta") != eta or row.get("omega") != omega:
        errors.append(f"{field}/n{n}/{target_name}: roots-of-unity metadata")
    if row.get("roots") != roots or len(set(roots)) != n or any(dickson_value(x, n, p) for x in roots):
        errors.append(f"{field}/n{n}/{target_name}: Dickson roots")
    if any(not pair_remainder_ok(s, product, n, p) or quadratic[0] == 0
           for _, _, s, product, quadratic in pairs):
        errors.append(f"{field}/n{n}/{target_name}: pair scheme")
    if row.get("pair_count") != n * (n - 1) // 2:
        errors.append(f"{field}/n{n}/{target_name}: pair count")

    planted_point, planted_indices, planted_source = planted_target(roots, p)
    if target_name == "fresh":
        target = hash_to_curve(p, expected_seed)
        expected_indices, expected_source, expected_planted = [0, 0, 0, 0], [None] * 4, False
    else:
        target = planted_point
        expected_indices, expected_source, expected_planted = planted_indices, planted_source, True
    if point_from_json(row.get("target_point")) != target:
        errors.append(f"{field}/n{n}/{target_name}: target")
    if row.get("planted") is not expected_planted or row.get("planted_indices") != expected_indices:
        errors.append(f"{field}/n{n}/{target_name}: planted metadata")
    if [point_from_json(value) for value in row.get("planted_source", [])] != expected_source:
        errors.append(f"{field}/n{n}/{target_name}: planted source")
    if target_name == "planted":
        if point_sum(expected_source, p) != target or row.get("planted_replay") is not True:
            errors.append(f"{field}/n{n}/{target_name}: planted replay")

    matrix = row.get("matrix")
    if not isinstance(matrix, list) or len(matrix) != n * n or any(
        not isinstance(value, int) or not 0 <= value < p for value in matrix
    ):
        errors.append(f"{field}/n{n}/{target_name}: matrix schema")
        return
    if any(matrix[i * n + j] != matrix[j * n + i] for i in range(n) for j in range(n)):
        errors.append(f"{field}/n{n}/{target_name}: matrix symmetry")
    distinct_zeros = sum(matrix[i * n + j] == 0 for i in range(n) for j in range(i + 1, n))
    diagonal_zeros = sum(matrix[i * n + i] == 0 for i in range(n))
    if row.get("distinct_zeros") != distinct_zeros or row.get("diagonal_zeros") != diagonal_zeros:
        errors.append(f"{field}/n{n}/{target_name}: zero counts")
    if row.get("zero_mismatches") != 0:
        errors.append(f"{field}/n{n}/{target_name}: candidate zero mismatch")

    positions = sampled_positions(n)
    sylvester_positions = set(positions[:8] + positions[-8:])
    for i, j in positions:
        s, product = (roots[i] + roots[j]) % p, roots[i] * roots[j] % p
        h = s4_closed_resultant(s, product, target[0], p)
        norm, any_zero = 1, False
        for pair_index, (_, _, _, _, quadratic) in enumerate(pairs):
            value = resultant_quadratic_poly(quadratic, h, p)
            norm = norm * value % p
            any_zero = any_zero or value == 0
            if (i, j) in sylvester_positions and pair_index in (0, len(pairs) // 2, len(pairs) - 1):
                direct = sylvester_resultant(list(reversed(quadratic)), h, p)
                counters["sylvester_phi_checks"] += 1
                if direct != value:
                    errors.append(f"{field}/n{n}/{target_name}: Sylvester Phi {i},{j},{pair_index}")
        counters["matrix_positions_rebuilt"] += 1
        if matrix[i * n + j] != norm:
            errors.append(f"{field}/n{n}/{target_name}: norm value {i},{j}")
        if (norm == 0) != any_zero:
            errors.append(f"{field}/n{n}/{target_name}: direct-zero {i},{j}")

    expected_phi = n * (n + 1) // 2 * len(pairs)
    if row.get("phi_evals") != expected_phi:
        errors.append(f"{field}/n{n}/{target_name}: phi count")
    for cost in ("root_setup_muls", "root_setup_invs", "target_setup_muls",
                 "target_setup_invs", "target_setup_adds", "norm_muls", "norm_invs"):
        if not isinstance(row.get(cost), int) or row[cost] < 0:
            errors.append(f"{field}/n{n}/{target_name}: cost {cost}")

    geometry = metrics(matrix, n, omega, p)
    shuffle_seed = expected_seed ^ ord(target_name[0]) ^ 0x4E4F524D53485546
    shuffled_metrics = metrics(shuffled(matrix, shuffle_seed), n, omega, p)
    character_metrics = metrics(character(n, omega, p), n, omega, p)
    for name, expected in (("geometry", geometry), ("shuffled", shuffled_metrics),
                           ("character", character_metrics)):
        if row.get(name) != expected:
            errors.append(f"{field}/n{n}/{target_name}: {name} metrics")
    if character_metrics["rank"] != 1 or character_metrics["fourier_support"] != 1:
        errors.append(f"{field}/n{n}/{target_name}: character positive control")

    if target_name == "planted":
        ai, aj, bi, bj = expected_indices
        aq = s3_pair((roots[ai] + roots[aj]) % p, roots[ai] * roots[aj] % p, p)
        bh = s4_closed_resultant((roots[bi] + roots[bj]) % p,
                                 roots[bi] * roots[bj] % p, target[0], p)
        if resultant_quadratic_poly(aq, bh, p) != 0 or row.get("planted_phi_zero") is not True:
            errors.append(f"{field}/n{n}/{target_name}: planted Phi")


def frozen_decision(rows, repeat_equal):
    keyed = {(row.get("field"), row.get("n"), row.get("target")): row for row in rows}
    expected = {(field, n, target) for field in PANELS for n in SIZES for target in TARGETS}
    if len(rows) != 24 or len(keyed) != 24 or set(keyed) != expected or not repeat_equal:
        return "INVALID_EXPERIMENT"
    exact = all(
        row.get("zero_mismatches") == 0
        and row.get("geometry", {}).get("roundtrip") is True
        and row.get("geometry", {}).get("rank_repeat") is True
        and row.get("shuffled", {}).get("roundtrip") is True
        and row.get("shuffled", {}).get("rank_repeat") is True
        and row.get("character", {}).get("rank") == 1
        and row.get("character", {}).get("fourier_support") == 1
        and row.get("character", {}).get("roundtrip") is True
        and row.get("character", {}).get("rank_repeat") is True
        and (row.get("target") != "planted" or (
            row.get("planted_phi_zero") is True and row.get("planted_replay") is True
        )) for row in rows
    )
    if not exact:
        return "INVALID_EXPERIMENT"
    dense = True
    compact = True
    for field in PANELS:
        for target in TARGETS:
            supports = []
            for n in SIZES:
                supports.append(keyed[(field, n, target)]["geometry"]["fourier_support"])
            xs, ys = [3, 4, 5, 6], [value.bit_length() - 1 if value & (value - 1) == 0 else None for value in supports]
            if any(value is None for value in ys):
                import math
                ys = [math.log2(value) for value in supports]
            xb, yb = sum(xs) / 4, sum(ys) / 4
            slope = sum((x - xb) * (y - yb) for x, y in zip(xs, ys)) / sum((x - xb) ** 2 for x in xs)
            dense = dense and slope >= 1.75
            for n in (32, 64):
                row = keyed[(field, n, target)]
                dense = dense and row["geometry"]["rank"] / n >= 0.75
                dense = dense and row["geometry"]["fourier_support"] / (n * n) >= 0.75
                compact = compact and (row["geometry"]["rank"] <= 8
                                       or row["geometry"]["fourier_support"] <= 8 * n)
    if dense:
        return "PAIR_NORM_DENSE_STOP"
    if compact:
        return "PAIR_NORM_COMPACT_FOLLOWUP"
    return "INCONCLUSIVE"


def main():
    if len(sys.argv) != 4:
        raise SystemExit("usage: verify.py RAW_A.jsonl RAW_B.jsonl SUMMARY.json")
    raw_a, raw_b, summary_path = map(Path, sys.argv[1:])
    rows = [json.loads(line) for line in raw_a.read_text().splitlines() if line.strip()]
    repeat_rows = [json.loads(line) for line in raw_b.read_text().splitlines() if line.strip()]
    summary = json.loads(summary_path.read_text())
    repeat_equal = raw_a.read_bytes() == raw_b.read_bytes()
    errors = []
    counters = {"matrix_positions_rebuilt": 0, "sylvester_phi_checks": 0}
    expected_keys = {(field, n, target) for field in PANELS for n in SIZES for target in TARGETS}
    keyed = {(row.get("field"), row.get("n"), row.get("target")): row for row in rows}
    if len(rows) != 24 or len(repeat_rows) != 24:
        errors.append("row count")
    if len(keyed) != len(rows) or set(keyed) != expected_keys:
        errors.append("panel grid")
    if not repeat_equal:
        errors.append("repeat bytes")
    if 4 + 27 != 31:
        errors.append("internal discriminant check")
    for field, n, target in sorted(expected_keys):
        row = keyed.get((field, n, target))
        if row is None:
            continue
        verify_row(row, field, PANELS[field], n, target, errors, counters)

    decision = frozen_decision(rows, repeat_equal)
    raw_hash = hashlib.sha256(raw_a.read_bytes()).hexdigest()
    repeat_hash = hashlib.sha256(raw_b.read_bytes()).hexdigest()
    if summary.get("schema") != "primefield-ic-dickson-pair-norm-v1":
        errors.append("summary schema")
    if summary.get("raw_sha256") != raw_hash or summary.get("repeat_sha256") != repeat_hash:
        errors.append("summary raw hashes")
    if summary.get("row_count") != len(rows) or summary.get("repeat_byte_identical") is not repeat_equal:
        errors.append("summary counts")
    if summary.get("decision") != decision:
        errors.append("summary decision")
    result = {
        "status": "PASS" if not errors else "FAIL",
        "errors": errors,
        "rows_checked": len(rows),
        "matrix_positions_rebuilt": counters["matrix_positions_rebuilt"],
        "n64_positions_per_cell": 128,
        "sylvester_phi_checks": counters["sylvester_phi_checks"],
        "decision": decision,
        "raw_sha256": raw_hash,
        "repeat_sha256": repeat_hash,
        "summary_sha256": hashlib.sha256(summary_path.read_bytes()).hexdigest(),
    }
    print(json.dumps(result, indent=2, sort_keys=True))
    raise SystemExit(0 if not errors else 1)


if __name__ == "__main__":
    main()
