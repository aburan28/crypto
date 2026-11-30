#!/usr/bin/env python3
"""Producer for PRIMEFIELD-IC-ELLIPTIC-NORMAL-TRIANGULAR-005."""

import argparse
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path

PROTOCOL = "PRIMEFIELD-IC-ELLIPTIC-NORMAL-TRIANGULAR-005"
MASTER = "8b1f13d64c6d44db2fba5a1e07516e51172ba0f54fdb713155815b49f3a4d5a4"


def load_geometry():
    path = Path(__file__).parents[1] / "primefield_ic_elliptic_normal_secant_20261130" / "verify.py"
    spec = importlib.util.spec_from_file_location("section004", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


G = load_geometry()


def mul_poly(left, right, p):
    out = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i + j] = (out[i + j] + x * y) % p
    return out


def root_quartic(roots, p):
    q = [1]
    for root in roots:
        q = mul_poly(q, [(-root) % p, 1], p)
    return q


def k_from_q(q, r, p):
    product = mul_poly([(-r) % p, 1], q, p)
    return [(-x) % p for x in product]


def norm_coeffs(p, a, b, coeff):
    a0, a1, a2, b0 = coeff
    aa = mul_poly([a0, a1, a2], [a0, a1, a2], p)
    bb = mul_poly([b0, 1], [b0, 1], p)
    fbb = mul_poly([b, a, 0, 1], bb, p)
    aa += [0] * (6 - len(aa))
    fbb += [0] * (6 - len(fbb))
    return [(x - y) % p for x, y in zip(aa, fbb)]


def inverse_quartic(p, a, b, target, q):
    """Return all normalized (a0,a1,a2,b0) with norm = -(x-r)q."""
    r, s = target
    k = k_from_q(q, r, p)
    inv2 = pow(2, -1, p)
    found = set()
    trials = 0
    for a2 in range(p):
        trials += 1
        b0 = (a2 * a2 - k[4]) * inv2 % p
        if a2:
            a1 = (k[3] + b0 * b0 + a) * pow(2 * a2, -1, p) % p
            a0 = (k[2] - a1 * a1 + 2 * a * b0 + b) * pow(2 * a2, -1, p) % p
            candidates = [(a0, a1, a2, b0)]
        else:
            if k[3] != (-(b0 * b0 + a)) % p:
                continue
            rhs_a1 = (k[2] + 2 * a * b0 + b) % p
            a1s = [x for x in range(p) if x * x % p == rhs_a1]
            candidates = []
            for a1 in a1s:
                if a1:
                    a0 = (k[1] + a * b0 * b0 + 2 * b * b0) * pow(2 * a1, -1, p) % p
                    candidates.append((a0, a1, 0, b0))
                else:
                    rhs_a0 = (k[0] + b * b0 * b0) % p
                    candidates.extend((a0, 0, 0, b0) for a0 in range(p)
                                      if a0 * a0 % p == rhs_a0)
        for coeff in candidates:
            a0, a1, a2c, b0c = coeff
            if norm_coeffs(p, a, b, coeff) != k:
                continue
            if (a0 + a1 * r + a2c * r * r - s * (r + b0c)) % p:
                continue
            found.add(coeff)
    return sorted(found), trials


def recover_witness(p, a, b, target, base, roots, coeff):
    a0, a1, a2, b0 = coeff
    ids = []
    for root in roots:
        matches = []
        for i, (x, y) in enumerate(base):
            if x == root and (a0 + a1*x + a2*x*x + (x+b0)*y) % p == 0:
                matches.append(i)
        if len(matches) != 1:
            return None
        ids.append(matches[0])
    ids.sort()
    if len({base[i][0] for i in ids}) != 4:
        return None
    if G.point_sum(base, ids, p, a) != target:
        return None
    return tuple(ids)


def random_quartics(p, n, arm, count):
    seed = hashlib.sha256(bytes.fromhex(MASTER) + f"/{p}/{n}/{arm}".encode()).digest()
    rng = G.SplitMix64(int.from_bytes(seed[:8], "big"))
    return [[rng.next() % p for _ in range(4)] + [1] for _ in range(count)]


def solve_cell(p, a, b, n, arm):
    base, valid_x = G.factor_base(p, a, b, n)
    target, planted, target_seed = G.derive_target(p, a, b, n, arm, base)
    mu = [x for x in range(1, p) if pow(x, n, p) == 1]
    witnesses = {}
    certs = []
    inverse_trials = representation_hits = 0
    quartics = list(itertools.combinations(mu, 4))
    for roots in quartics:
        q = root_quartic(roots, p)
        sections, trials = inverse_quartic(p, a, b, target, q)
        inverse_trials += trials
        representation_hits += bool(sections)
        for coeff in sections:
            ids = recover_witness(p, a, b, target, base, roots, coeff)
            if ids is not None and ids not in witnesses:
                witnesses[ids] = coeff
                certs.append({"roots": list(roots), "quartic": q, "coeff": list(coeff), "ids": list(ids)})
    generic = G.generic_witnesses(base, target, p, a)
    random_hits = random_trials = 0
    random_digest_rows = []
    for index, q in enumerate(random_quartics(p, n, arm, len(quartics))):
        sections, trials = inverse_quartic(p, a, b, target, q)
        random_trials += trials
        if sections:
            random_hits += 1
            random_digest_rows.append(f"{index}:" + ";".join(",".join(map(str, c)) for c in sections))
    random_hash = hashlib.sha256(("\n".join(random_digest_rows) + ("\n" if random_digest_rows else "")).encode()).hexdigest()
    ids = sorted(witnesses)
    return {
        "p": p, "a": a, "b": b, "n": n, "arm": arm,
        "target": list(target), "target_seed": target_seed, "planted_ids": planted,
        "base_points": len(base), "base_x": len(valid_x), "mu_size": len(mu),
        "quartics": len(quartics), "inverse_trials": inverse_trials,
        "projective_sections_control": p**3 + p**2 + p + 1,
        "representation_hits": representation_hits,
        "candidate_count": len(ids), "candidate_hash": G.solution_hash(ids),
        "generic_count": len(generic), "generic_hash": G.solution_hash(generic),
        "random_quartics": len(quartics), "random_inverse_trials": random_trials,
        "random_representation_hits": random_hits, "random_hash": random_hash,
        "certificates": sorted(certs, key=lambda row: row["ids"]),
    }


def selftest():
    p, a, b, target = 31, 5, 10, (5, 6)
    a1, a2, b0 = 7, 9, 4
    a0 = (target[1] * (target[0] + b0) - a1*target[0] - a2*target[0]**2) % p
    coeff = (a0, a1, a2, b0)
    norm = norm_coeffs(p, a, b, coeff)
    q = [0] * 5
    q[4] = -norm[5] % p
    for k in range(3, -1, -1):
        q[k] = (-norm[k+1] + target[0] * q[k+1]) % p
    assert coeff in inverse_quartic(p, a, b, target, q)[0]
    print("triangular inversion selftest: pass")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--selftest", action="store_true")
    args = parser.parse_args()
    if args.selftest:
        selftest()
        return
    cells = [solve_cell(p, a, b, n, arm)
             for p, a, b in ((31,5,10),(61,6,29),(101,8,15))
             for n in (5,10) for arm in ("fresh","planted")]
    exact = all(c["candidate_hash"] == c["generic_hash"] for c in cells)
    advance = all(c["inverse_trials"] < c["projective_sections_control"] for c in cells)
    decision = ("TRIANGULAR_INVERSION_ADVANCE+QUARTIC_ENUMERATION_STOP" if exact and advance
                else "QUARTIC_ENUMERATION_STOP" if exact else "INVALID")
    print(json.dumps({"schema":"primefield-ic-elliptic-normal-triangular/v1",
                      "protocol_id":PROTOCOL,"master_seed":MASTER,"cells":cells,
                      "all_witness_sets_equal":exact,"decision":decision},
                     sort_keys=True,separators=(",",":")))


if __name__ == "__main__":
    main()
