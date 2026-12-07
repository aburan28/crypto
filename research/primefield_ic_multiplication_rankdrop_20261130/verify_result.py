#!/usr/bin/env python3
"""Independent standard-library verifier for Protocol 016 cell outputs."""

import argparse
import copy
import hashlib
import hmac
import itertools
import json
import struct
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-MULTIPLICATION-RANKDROP-QUOTIENT-016"
SCHEMA = "primefield-ic-multiplication-rankdrop/v2"
MASTER016 = bytes.fromhex("83e159d617d648d085428512f394e4cdb9a3d4287e9cda9ee5dc7f2dfb01209a")
MASTER004 = bytes.fromhex("cdc27cba94a574af70eeaf4effdb2dab1efccf9eef907db1159fd7806bbf85cc")
MASK = (1 << 64) - 1
FIXTURES = {31: (5, 10), 61: (6, 29), 101: (8, 15)}
ROOT = Path(__file__).resolve().parents[1]


class Reject(Exception):
    pass


def require(value, message):
    if not value:
        raise Reject(message)


class SplitMix64:
    def __init__(self, seed):
        self.state = seed

    def next(self):
        self.state = (self.state + 0x9E3779B97F4A7C15) & MASK
        value = self.state
        value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & MASK
        return value ^ (value >> 31)


def target_seed(p, n, arm):
    payload = (b"elliptic-normal-section/target/v1\0" + MASTER004
               + struct.pack(">QQ", p, n) + arm.encode())
    return int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")


def rhs(x, p, a, b):
    return (x**3 + a * x + b) % p


def factor_base(p, a, b, n):
    points, roots = [], []
    for x in range(1, p):
        if pow(x, n, p) != 1:
            continue
        ys = [y for y in range(p) if y * y % p == rhs(x, p, a, b)]
        if ys:
            roots.append(x)
            points.extend((x, y) for y in ys)
    return sorted(points), roots


INF = None


def add(left, right, p, a):
    if left is INF:
        return right
    if right is INF:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return INF
    if left == right:
        if y1 == 0:
            return INF
        slope = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def point_sum(points, ids, p, a):
    total = INF
    for index in ids:
        total = add(total, points[index], p, a)
    return total


def derive_target(p, a, b, n, arm, base):
    seed = target_seed(p, n, arm)
    rng = SplitMix64(seed)
    if arm == "fresh":
        for _ in range(1_000_000):
            x = rng.next() % p
            if x and pow(x, n, p) == 1:
                continue
            ys = [y for y in range(p) if y * y % p == rhs(x, p, a, b)]
            if not ys:
                continue
            y = ys[0]
            if y and (rng.next() & 1):
                y = -y % p
            return (x, y), [], seed
    else:
        for _ in range(1_000_000):
            ids, xs = [], set()
            while len(ids) < 4:
                index = rng.next() % len(base)
                if base[index][0] not in xs:
                    ids.append(index)
                    xs.add(base[index][0])
            target = point_sum(base, ids, p, a)
            if target is INF or (target[0] and pow(target[0], n, p) == 1):
                continue
            return target, sorted(ids), seed
    raise Reject("target derivation")


def generic_witnesses(base, target, p, a):
    pairs = {}
    for i, j in itertools.combinations(range(len(base)), 2):
        if base[i][0] != base[j][0]:
            pairs.setdefault(add(base[i], base[j], p, a), []).append((i, j))
    found = set()
    for value, lefts in pairs.items():
        negative = INF if value is INF else (value[0], -value[1] % p)
        needed = add(target, negative, p, a)
        for i, j in lefts:
            for k, ell in pairs.get(needed, []):
                ids = tuple(sorted((i, j, k, ell)))
                if len({base[index][0] for index in ids}) == 4:
                    found.add(ids)
    return sorted(found)


def solution_hash(rows):
    encoded = sorted(",".join(map(str, sorted(row))) + "," for row in set(rows))
    return hashlib.sha256("".join(row + "\n" for row in encoded).encode()).hexdigest()


def poly_mul(left, right, p):
    out = [0] * (len(left) + len(right) - 1)
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            out[i + j] = (out[i + j] + u * v) % p
    return out


def norm_quartic(p, a, b, target, triple):
    a1, a2, b0 = triple
    r, s = target
    a0 = (s * (r + b0) - a1 * r - a2 * r * r) % p
    aa = poly_mul([a0, a1, a2], [a0, a1, a2], p) + [0]
    fbb = poly_mul([b, a, 0, 1], poly_mul([b0, 1], [b0, 1], p), p)
    negative = [-(aa[i] - fbb[i]) % p for i in range(6)]
    q = [0] * 5
    q[4] = 1
    for index in range(3, -1, -1):
        q[index] = (negative[index + 1] + target[0] * q[index + 1]) % p
    require((negative[0] + target[0] * q[0]) % p == 0, "target factor")
    return q, [a0, a1, a2, b0]


def verify_quotient(q, h, n, p):
    require(len(q) == 5 and q[-1] == 1, "quartic")
    require(len(h) == n - 3 and h[-1] == 1, "quotient")
    product = poly_mul(q, h, p)
    expected = [0] * (n + 1)
    expected[0], expected[n] = -1 % p, 1
    require(product == expected, "quotient product")


def factor_base_modulus(roots, p):
    modulus = [1]
    for x in roots:
        out = [0] * (len(modulus) + 1)
        for i, value in enumerate(modulus):
            out[i] = (out[i] - x * value) % p
            out[i + 1] = (out[i + 1] + value) % p
        modulus = out
    return modulus


def reduce_modulus(values, modulus, p):
    degree = len(modulus) - 1
    work = [value % p for value in values]
    while len(work) > degree:
        leading = work[-1] % p
        shift = len(work) - len(modulus)
        if leading:
            for j, value in enumerate(modulus):
                work[shift + j] = (work[shift + j] - leading * value) % p
        work.pop()
    return work + [0] * (degree - len(work))


def multiplication_block(values, modulus, p):
    degree = len(modulus) - 1
    matrix = [[0] * degree for _ in range(degree)]
    for column in range(degree):
        image = reduce_modulus([0] * column + list(values), modulus, p)
        for row, value in enumerate(image):
            matrix[row][column] = value
    return matrix


def multiplication_matrix(p, a, b, roots, target, triple):
    q, coefficients = norm_quartic(p, a, b, target, triple)
    a0, a1, a2, b0 = coefficients
    modulus = factor_base_modulus(roots, p)
    degree = len(roots)
    ma = multiplication_block([a0, a1, a2], modulus, p)
    mb = multiplication_block([b0, 1], modulus, p)
    mbf = multiplication_block(poly_mul([b0, 1], [b, a, 0, 1], p), modulus, p)
    matrix = [ma[row] + mbf[row] for row in range(degree)]
    matrix += [mb[row] + ma[row] for row in range(degree)]
    return matrix, coefficients, q, modulus


def matrix_rank(matrix, p):
    work = [[value % p for value in row] for row in matrix]
    row = 0
    additions = multiplications = inversions = 0
    for column in range(len(work[0])):
        pivot = next((i for i in range(row, len(work)) if work[i][column]), None)
        if pivot is None:
            continue
        work[row], work[pivot] = work[pivot], work[row]
        inverse = pow(work[row][column], -1, p)
        inversions += 1
        for j in range(column, len(work[row])):
            work[row][j] = work[row][j] * inverse % p
            multiplications += 1
        for i in range(len(work)):
            if i == row or not work[i][column]:
                continue
            factor = work[i][column]
            for j in range(column, len(work[i])):
                work[i][j] = (work[i][j] - factor * work[row][j]) % p
                additions += 1
                multiplications += 1
        row += 1
        if row == len(work):
            break
    return row, {"additions": additions, "multiplications": multiplications, "inversions": inversions}


def section_value(point, coefficients, p):
    x, y = point
    a0, a1, a2, b0 = coefficients
    return (a0 + a1 * x + a2 * x * x + (x + b0) * y) % p


def dft_block_nullity(p, a, b, roots, coefficients):
    a0, a1, a2, b0 = coefficients
    total = blocks = 0
    for x in roots:
        av = (a0 + a1 * x + a2 * x * x) % p
        bv = (b0 + x) % p
        block = [[av, bv * rhs(x, p, a, b) % p], [bv, av]]
        rank, _ = matrix_rank(block, p)
        total += 2 - rank
        blocks += 1
    return blocks, total


def verify_receipt(receipt, p, a, b, n, target, base, roots):
    triple = tuple(receipt["parameters"])
    matrix, coefficients, _, modulus = multiplication_matrix(p, a, b, roots, target, triple)
    rank, operations = matrix_rank(matrix, p)
    zeros = [i for i, point in enumerate(base) if section_value(point, coefficients, p) == 0]
    blocks, block_nullity = dft_block_nullity(p, a, b, roots, coefficients)
    require(receipt["coefficients"] == coefficients, "receipt coefficients")
    require(receipt["factor_base_modulus"] == modulus, "factor-base modulus")
    require(receipt["matrix"] == matrix, "multiplication matrix")
    require(receipt["matrix_dimension"] == 2 * len(roots), "matrix dimension")
    require(receipt["matrix_nonzeros"] == sum(v != 0 for row in matrix for v in row), "matrix nonzeros")
    require(receipt["rank"] == rank and receipt["nullity"] == 2 * len(roots) - rank, "rank receipt")
    require(receipt["zero_ids"] == zeros, "zero IDs")
    require(receipt["dft_blocks"] == blocks and receipt["dft_block_nullity"] == block_nullity,
            "DFT receipt")
    require(receipt["rank_operations"] == operations, "rank operations")
    require(2 * len(roots) - rank == len(zeros) == block_nullity, "nullity bridge")


def stream_value(p, n, arm, stream, index):
    message = f"primefield-ic-multiplication-rankdrop/v1\0{p}/{n}/{arm}/{stream}/{index}".encode()
    return int.from_bytes(hmac.new(MASTER016, message, hashlib.sha256).digest(), "big") % p


def dense_coefficients(p, n, arm):
    return [[stream_value(p, n, arm, "dense_random_quartic", 10 * output + term)
             for term in range(10)] for output in range(4)]


def dense_q(coefficients, triple, p):
    a1, a2, b0 = triple
    terms = [1, a1, a2, b0, a1*a1, a1*a2, a1*b0, a2*a2, a2*b0, b0*b0]
    return [sum(c * value for c, value in zip(row, terms)) % p for row in coefficients] + [1]


def verify_document(document):
    require(document["schema"] == SCHEMA and document["protocol_id"] == PROTOCOL, "identity")
    cell = document["cell"]
    p, a, b, n, arm = cell["p"], cell["a"], cell["b"], cell["n"], cell["arm"]
    require(p in FIXTURES and (a, b) == FIXTURES[p] and n in (5, 10), "cell")
    base, roots = factor_base(p, a, b, n)
    require(len(roots) >= 4 and len(base) == 2 * len(roots), "separable factor base")
    require(all(len({point[1] for point in base if point[0] == x}) == 2 for x in roots),
            "separable fibers")
    target, planted, seed = derive_target(p, a, b, n, arm, base)
    require(document["target"] == list(target) and document["target_seed"] == seed, "target")
    require(document["planted_ids"] == planted, "plant")
    generic = generic_witnesses(base, target, p, a)
    require(document["generic_witness_count"] == len(generic), "generic count")
    require(document["generic_witness_hash"] == solution_hash(generic), "generic hash")

    candidate_items = document["candidate"]["triples"]
    receipts = document["candidate_sections"]
    require(len(candidate_items) == len(receipts), "candidate receipt count")
    item_map = {tuple(item["parameters"]): item for item in candidate_items}
    require(len(item_map) == len(candidate_items), "duplicate parameters")
    for receipt in receipts:
        verify_receipt(receipt, p, a, b, n, target, base, roots)
        triple = tuple(receipt["parameters"])
        item = item_map[triple]
        q, _ = norm_quartic(p, a, b, target, triple)
        require(item["q"] == q, "candidate quartic")
        verify_quotient(q, item["h"], n, p)

    recovered = []
    for certificate in document["certificates"]:
        ids = tuple(certificate["ids"])
        require(ids == tuple(sorted(ids)) and len(ids) == 4, "certificate IDs")
        require(len({base[i][0] for i in ids}) == 4, "certificate x")
        require(point_sum(base, ids, p, a) == target, "certificate replay")
        triple = tuple(certificate["parameters"])
        q, _ = norm_quartic(p, a, b, target, triple)
        require(certificate["q"] == q, "certificate q")
        verify_quotient(q, certificate["h"], n, p)
        verify_receipt(certificate["matrix"], p, a, b, n, target, base, roots)
        require(tuple(certificate["matrix"]["zero_ids"]) == ids, "certificate zeros")
        recovered.append(ids)
    recovered = sorted(set(recovered))
    require(document["candidate_witness_count"] == len(recovered), "candidate count")
    require(document["candidate_witness_hash"] == solution_hash(recovered), "candidate hash")
    require(document["exact_match"] == (recovered == generic), "exact flag")

    random_receipts = document["random_projective_sections"]
    require(len(random_receipts) == 32, "random count")
    for index, receipt in enumerate(random_receipts):
        expected = [stream_value(p, n, arm, "random_projective_section", 3 * index + j)
                    for j in range(3)]
        require(receipt["parameters"] == expected, "random stream")
        verify_receipt(receipt, p, a, b, n, target, base, roots)
    require(document["random_nullity_bridge_pass"] is True, "random bridge flag")

    coefficients = dense_coefficients(p, n, arm)
    require(document["dense_random_quartic_coefficients"] == coefficients, "dense coefficients")
    random_solver = document["dense_random_solver"]
    if random_solver is not None:
        for item in random_solver["triples"]:
            q = dense_q(coefficients, tuple(item["parameters"]), p)
            require(item["q"] == q, "random q")
            verify_quotient(q, item["h"], n, p)

    source_digest = hashlib.sha256(
        (ROOT / "primefield_ic_elliptic_normal_remainder_ideal_20261130/remainder_solver.py").read_bytes()
    ).hexdigest()
    bindings = document["bindings"]
    require(bindings["protocol006_source_sha256"] == source_digest, "Protocol 006 binding")
    require(bindings["protocol015_result_sha256"] ==
            "e2657f261895fae04fc854b02fd16fdb995e0f5c51fc77e0f09ab26a07e54208",
            "Protocol 015 binding")
    require(bindings["protocol015_direct_charged_field_operations"] == 504122,
            "Protocol 015 cost")
    return {"status": "pass", "cell": f"p{p}-n{n}-{arm}", "witnesses": len(recovered)}


def mutation_suite(document):
    mutations = []

    def reject(name, mutate):
        trial = copy.deepcopy(document)
        mutate(trial)
        try:
            verify_document(trial)
        except Exception:
            mutations.append(name)
            return
        raise Reject("accepted mutation: " + name)

    reject("curve", lambda d: d["cell"].__setitem__("a", d["cell"]["a"] + 1))
    reject("target_sign", lambda d: d["target"].__setitem__(1, -d["target"][1] % d["cell"]["p"]))
    reject("operation", lambda d: d["random_projective_sections"][0]["rank_operations"].__setitem__(
        "additions", d["random_projective_sections"][0]["rank_operations"]["additions"] + 1))
    reject("matrix_entry", lambda d: d["random_projective_sections"][0]["matrix"][0].__setitem__(
        0, (d["random_projective_sections"][0]["matrix"][0][0] + 1) % d["cell"]["p"]))
    reject("random_coefficient", lambda d: d["dense_random_quartic_coefficients"][0].__setitem__(
        0, (d["dense_random_quartic_coefficients"][0][0] + 1) % d["cell"]["p"]))
    reject("predecessor", lambda d: d["bindings"].__setitem__("protocol015_result_sha256", "0" * 64))
    if document["candidate"]["triples"]:
        reject("quotient", lambda d: d["candidate"]["triples"][0]["h"].__setitem__(0,
            (d["candidate"]["triples"][0]["h"][0] + 1) % d["cell"]["p"]))
        reject("quartic", lambda d: d["candidate"]["triples"][0]["q"].__setitem__(0,
            (d["candidate"]["triples"][0]["q"][0] + 1) % d["cell"]["p"]))
    if document["certificates"]:
        reject("witness_hash", lambda d: d.__setitem__("candidate_witness_hash", "0" * 64))
        reject("matrix_rank", lambda d: d["certificates"][0]["matrix"].__setitem__(
            "rank", d["certificates"][0]["matrix"]["rank"] + 1))
    return mutations


def selftest():
    base, roots = factor_base(31, 5, 10, 5)
    require(len(base) == 10 and len(roots) == 5, "base")
    target, _, _ = derive_target(31, 5, 10, 5, "fresh", base)
    matrix, coefficients, _, _ = multiplication_matrix(31, 5, 10, roots, target, (1, 2, 3))
    rank, _ = matrix_rank(matrix, 31)
    zeros = [point for point in base if section_value(point, coefficients, 31) == 0]
    require(10 - rank == len(zeros), "nullity")
    print("independent rankdrop verifier selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("result", nargs="?")
    parser.add_argument("--selftest", action="store_true")
    parser.add_argument("--mutations", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    if not args.result:
        parser.error("result is required")
    document = json.loads(Path(args.result).read_text())
    receipt = verify_document(document)
    if args.mutations:
        receipt["mutations_rejected"] = mutation_suite(document)
    print(json.dumps(receipt, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
