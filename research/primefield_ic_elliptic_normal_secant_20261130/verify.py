#!/usr/bin/env python3
"""Independent exact verifier for protocol PRIMEFIELD-IC-ELLIPTIC-NORMAL-SECTION-004."""

import argparse
import copy
import hashlib
import itertools
import json
import struct
import sys

MASTER = bytes.fromhex("cdc27cba94a574af70eeaf4effdb2dab1efccf9eef907db1159fd7806bbf85cc")
PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-SECTION-004"
MASK = (1 << 64) - 1


class Reject(Exception):
    pass


def require(ok, message):
    if not ok:
        raise Reject(message)


def child_seed(domain, p, n, arm):
    b = domain.encode() + b"\0" + MASTER + struct.pack(">QQ", p, n) + arm.encode()
    return int.from_bytes(hashlib.sha256(b).digest()[:8], "big")


class SplitMix64:
    def __init__(self, seed):
        self.x = seed

    def next(self):
        self.x = (self.x + 0x9E3779B97F4A7C15) & MASK
        z = self.x
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
        return z ^ (z >> 31)


INF = None


def rhs(point_x, p, a, b):
    return (point_x**3 + a * point_x + b) % p


def add_points(left, right, p, a):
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
    for i in ids:
        total = add_points(total, points[i], p, a)
    return total


def factor_base(p, a, b, n):
    points = []
    valid_x = []
    for x in range(1, p):
        if pow(x, n, p) != 1:
            continue
        ys = [y for y in range(p) if y * y % p == rhs(x, p, a, b)]
        if ys:
            valid_x.append(x)
            points.extend((x, y) for y in ys)
    return sorted(points), valid_x


def select_fixture(p):
    best = None
    for a in range(1, p):
        for b in range(1, p):
            if (4 * a**3 + 27 * b**2) % p == 0:
                continue
            c5 = len(factor_base(p, a, b, 5)[1])
            c10 = len(factor_base(p, a, b, 10)[1])
            score = (min(c5, 4) + min(c10, 6), c5 + c10, -a, -b, c5, c10)
            if best is None or score > best:
                best = score
    return -best[2], -best[3], (best[4], best[5])


def derive_target(p, a, b, n, arm, base):
    seed = child_seed("elliptic-normal-section/target/v1", p, n, arm)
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
                y = (-y) % p
            return (x, y), [], seed
    else:
        for _ in range(1_000_000):
            ids, xs = [], set()
            while len(ids) < 4:
                i = rng.next() % len(base)
                if base[i][0] not in xs:
                    ids.append(i)
                    xs.add(base[i][0])
            target = point_sum(base, ids, p, a)
            if target is INF or (target[0] and pow(target[0], n, p) == 1):
                continue
            return target, sorted(ids), seed
    raise Reject("target derivation exhausted")


def canonical(v, p):
    for x in v:
        if x % p:
            z = pow(x, -1, p)
            return tuple(y * z % p for y in v)
    raise Reject("zero projective vector")


def solution_hash(id_rows):
    rows = sorted(set(",".join(map(str, sorted(row))) + "," for row in id_rows))
    return hashlib.sha256("".join(row + "\n" for row in rows).encode()).hexdigest()


def norm_quartic(p, a, b, target, coeff):
    r, s = target
    a1, a2, b0, b1 = coeff
    a0 = (s * b0 - a1 * r - a2 * r * r + b1 * r * s) % p
    aa = [0] * 5
    for i, u in enumerate((a0, a1, a2)):
        for j, v in enumerate((a0, a1, a2)):
            aa[i + j] = (aa[i + j] + u * v) % p
    bb = [0] * 3
    for i, u in enumerate((b0, b1)):
        for j, v in enumerate((b0, b1)):
            bb[i + j] = (bb[i + j] + u * v) % p
    h = aa + [0]
    for i, u in enumerate(bb):
        for j, v in enumerate((b, a, 0, 1)):
            h[i + j] = (h[i + j] - u * v) % p
    q = [0] * 5
    q[4] = h[5]
    for k in range(3, -1, -1):
        q[k] = (h[k + 1] + r * q[k + 1]) % p
    require((h[0] + r * q[0]) % p == 0 and q[4], "bad target factor or degree")
    inv = pow(q[4], -1, p)
    return [x * inv % p for x in q], a0


def poly_mod_mul(left, right, q, p):
    t = [0] * 7
    for i, u in enumerate(left):
        for j, v in enumerate(right):
            t[i + j] = (t[i + j] + u * v) % p
    for d in range(6, 3, -1):
        for j in range(4):
            t[d - 4 + j] = (t[d - 4 + j] - t[d] * q[j]) % p
    return t[:4]


def xn_mod_q(n, q, p):
    acc, x, exponent = [1, 0, 0, 0], [0, 1, 0, 0], n
    while exponent:
        if exponent & 1:
            acc = poly_mod_mul(acc, x, q, p)
        exponent >>= 1
        if exponent:
            x = poly_mod_mul(x, x, q, p)
    return acc


def generic_witnesses(base, target, p, a):
    pairs = {}
    for i, j in itertools.combinations(range(len(base)), 2):
        if base[i][0] != base[j][0]:
            pairs.setdefault(add_points(base[i], base[j], p, a), []).append((i, j))
    found = set()
    for value, lefts in pairs.items():
        neg = INF if value is INF else (value[0], (-value[1]) % p)
        need = add_points(target, neg, p, a)
        for i, j in lefts:
            for k, ell in pairs.get(need, []):
                ids = tuple(sorted((i, j, k, ell)))
                if len({base[u][0] for u in ids}) == 4:
                    found.add(ids)
    return sorted(found)


def rref_kernel(rows, p):
    matrix = [[x % p for x in row] for row in rows]
    pivots, row = [], 0
    for col in range(4):
        pivot = next((i for i in range(row, len(matrix)) if matrix[i][col]), None)
        if pivot is None:
            continue
        matrix[row], matrix[pivot] = matrix[pivot], matrix[row]
        z = pow(matrix[row][col], -1, p)
        matrix[row] = [x * z % p for x in matrix[row]]
        for i in range(len(matrix)):
            if i != row and matrix[i][col]:
                z = matrix[i][col]
                matrix[i] = [(x - z * y) % p for x, y in zip(matrix[i], matrix[row])]
        pivots.append(col)
        row += 1
    if len(pivots) != 3:
        return None
    free = next(c for c in range(4) if c not in pivots)
    vec = [0] * 4
    vec[free] = 1
    for i in range(2, -1, -1):
        pc = pivots[i]
        vec[pc] = -sum(matrix[i][j] * vec[j] for j in range(pc + 1, 4)) % p
    return canonical(vec, p)


def random_rows(p, n, arm, row_count):
    seed = child_seed("elliptic-normal-section/random-linear/v1", p, n, arm)
    rng, rows, star = SplitMix64(seed), [], (1, 0, 0, 0)
    if arm == "planted":
        trial = [rng.next() % p for _ in range(4)]
        if not any(trial):
            trial[0] = 1
        star = canonical(trial, p)
        pivot = next(i for i, x in enumerate(star) if x)
        while len(rows) < 4:
            row = [rng.next() % p for _ in range(4)]
            dot = sum(row[j] * star[j] for j in range(4) if j != pivot) % p
            row[pivot] = -dot * pow(star[pivot], -1, p) % p
            if any(row):
                rows.append(tuple(row))
    while len(rows) < row_count:
        row = tuple(rng.next() % p for _ in range(4))
        if not any(row):
            continue
        if arm == "planted" and sum(x * y for x, y in zip(row, star)) % p == 0:
            continue
        rows.append(row)
    return rows, star, seed


def random_solutions(rows, p):
    found = {}
    for ids in itertools.combinations(range(len(rows)), 4):
        vector = rref_kernel([rows[i] for i in ids], p)
        if vector is None:
            continue
        zeros = tuple(i for i, row in enumerate(rows)
                      if sum(x * y for x, y in zip(row, vector)) % p == 0)
        if len(zeros) == 4:
            found[vector] = zeros
    keys = sorted(",".join(map(str, ids)) + "," for ids in found.values())
    digest = hashlib.sha256("".join(key + "\n" for key in keys).encode()).hexdigest()
    return found, digest


def verify_document(document):
    require(document.get("schema") == "primefield-ic-elliptic-normal-section/v1", "schema")
    require(document.get("protocol_id") == PROTOCOL, "protocol")
    require(document.get("master_seed") == MASTER.hex(), "master seed")
    require(len(document.get("cells", [])) == 12, "cell count")
    seen = set()
    fixtures = {p: select_fixture(p) for p in (31, 61, 101)}
    for cell in document["cells"]:
        p, n, arm = cell["p"], cell["n"], cell["arm"]
        require((p, n, arm) not in seen and p in fixtures and n in (5, 10)
                and arm in ("fresh", "planted"), "cell identity")
        seen.add((p, n, arm))
        a, b, counts = fixtures[p]
        require([a, b] == [cell["a"], cell["b"]], "fixture mutation")
        base, valid_x = factor_base(p, a, b, n)
        require(cell["base_points"] == len(base) and cell["base_x"] == len(valid_x)
                and len(valid_x) == counts[n == 10], "base counts")
        target, planted, seed = derive_target(p, a, b, n, arm, base)
        require(cell["target"] == list(target) and cell["planted_ids"] == planted
                and cell["target_seed"] == seed, "target custody")
        section_count = p**3 + p**2 + p + 1
        require(cell["projective_sections"] == section_count, "projective count")
        for key in ("candidate_ops", "scan_ops", "basis_ops"):
            require(cell[key]["sections"] == section_count, key + " completeness")
        generic = generic_witnesses(base, target, p, a)
        digest = solution_hash(generic)
        for prefix in ("candidate", "scan", "basis", "generic"):
            require(cell[prefix + "_count"] == len(generic), prefix + " count")
            require(cell[prefix + "_hash"] == digest, prefix + " hash")
        cert_ids = []
        for certificate in cell["certificates"]:
            ids = certificate["ids"]
            require(ids == sorted(ids) and len(ids) == 4 and len(set(ids)) == 4
                    and all(0 <= i < len(base) for i in ids), "witness point mutation")
            require(len({base[i][0] for i in ids}) == 4, "witness abscissas")
            coeff = certificate["coeff"]
            require(list(canonical(coeff, p)) == coeff, "coefficient normalization")
            quartic, a0 = norm_quartic(p, a, b, target, coeff)
            require(quartic == certificate["quartic"] and xn_mod_q(n, quartic, p) == [1, 0, 0, 0],
                    "quartic certificate")
            roots = []
            for i, (x, y) in enumerate(base):
                qx = sum(quartic[j] * pow(x, j, p) for j in range(5)) % p
                value = (a0 + coeff[0] * x + coeff[1] * x * x
                         + (coeff[2] + coeff[3] * x) * y) % p
                if qx == 0 and value == 0:
                    roots.append(i)
            require(roots == ids and point_sum(base, ids, p, a) == target, "certificate recovery")
            cert_ids.append(tuple(ids))
        require(sorted(cert_ids) == generic, "certificate completeness")
        rows, star, random_seed = random_rows(p, n, arm, len(base))
        random_found, random_hash = random_solutions(rows, p)
        require(cell["random_seed"] == random_seed and cell["random_count"] == len(random_found)
                and cell["random_hash"] == random_hash, "random control summary")
        require(cell["random_planted_coeff"] == list(star), "random planted coefficient")
        recovered = arm == "planted" and star in random_found
        require(cell["random_planted_recovered"] == recovered, "random planted recovery")
    require(len(seen) == 12, "cell coverage")
    require(document.get("all_witness_sets_equal") is True, "witness decision gate")
    require(document.get("all_random_plants_recovered") is True, "random decision gate")
    require(document.get("all_projective_spaces_complete") is True, "enumeration decision gate")
    advance = all(c["candidate_ops"]["mul"] < c["scan_ops"]["mul"]
                  for c in document["cells"] if c["n"] == 10)
    expected = ("QUOTIENT_SECTION_ADVANCE+SECTION_ENUMERATION_STOP"
                if advance else "SECTION_ENUMERATION_STOP")
    require(document.get("decision") == expected, "final decision")
    return {"cells": 12, "decision": expected, "status": "VERIFIED"}


def mutation_suite(document):
    mutations = []
    def add(name, edit):
        trial = copy.deepcopy(document)
        edit(trial)
        mutations.append((name, trial))
    add("field", lambda d: d["cells"][0].__setitem__("a", d["cells"][0]["a"] + 1))
    add("target", lambda d: d["cells"][0]["target"].__setitem__(0, d["cells"][0]["target"][0] + 1))
    add("projective_count", lambda d: d["cells"][0].__setitem__("projective_sections", 0))
    def witness(d):
        cell = next(c for c in d["cells"] if c["certificates"])
        cell["certificates"][0]["ids"][0] = len(cell["certificates"][0]["ids"])
    add("witness_point", witness)
    add("candidate_hash", lambda d: d["cells"][0].__setitem__("candidate_hash", "0" * 64))
    planted_index = next(i for i, c in enumerate(document["cells"]) if c["arm"] == "planted")
    add("random_recovery", lambda d: d["cells"][planted_index].__setitem__("random_planted_recovered", False))
    add("decision", lambda d: d.__setitem__("decision", "INVALID"))
    rejected = []
    for name, trial in mutations:
        try:
            verify_document(trial)
        except Reject:
            rejected.append(name)
        else:
            raise Reject("mutation accepted: " + name)
    return rejected


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("result")
    parser.add_argument("--mutations", action="store_true")
    args = parser.parse_args()
    with open(args.result, "r", encoding="utf-8") as handle:
        document = json.load(handle)
    report = verify_document(document)
    if args.mutations:
        report["mutations_rejected"] = mutation_suite(document)
    print(json.dumps(report, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    try:
        main()
    except (Reject, KeyError, IndexError, TypeError, ValueError) as error:
        print("verification rejected: " + str(error), file=sys.stderr)
        sys.exit(1)
