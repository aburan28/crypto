"""Orbit-normalized signed triple locator, complete toy subgroup control."""
from collections import defaultdict
from itertools import combinations, product
from math import comb, isqrt


class ec:
    P = 131071
    R = 3541
    COFACTOR = 37

    @staticmethod
    def neg(a):
        return None if a is None else (a[0], -a[1] % ec.P)

    @staticmethod
    def lift(x):
        v = (x*x*x - 3*x + 40) % ec.P
        y = pow(v, (ec.P+1)//4, ec.P)
        return (x, min(y, ec.P-y)) if y*y % ec.P == v else None

    class Curve:
        def __init__(self):
            self.adds = 0

        def add(self, a, b):
            if a is None: return b
            if b is None: return a
            self.adds += 1
            x, y = a; u, v = b
            if x == u and (y+v) % ec.P == 0: return None
            if a == b:
                if y == 0: return None
                slope = (3*x*x-3) * pow(2*y, -1, ec.P) % ec.P
            else:
                slope = (v-y) * pow(u-x, -1, ec.P) % ec.P
            z = (slope*slope-x-u) % ec.P
            return z, (slope*(x-z)-y) % ec.P

        def mul(self, a, k):
            out = None
            while k:
                if k & 1: out = self.add(out, a)
                a = self.add(a, a)
                k >>= 1
            return out


def orbit_base(size):
    curve = ec.Curve()
    seed = curve.mul(ec.lift(0), ec.COFACTOR)
    seed_adds = curve.adds
    verify = ec.Curve()
    assert seed is not None and verify.mul(seed, ec.R) is None
    base = [seed]
    while len(base) < size:
        base.append(curve.add(base[-1], base[-1]))
    assert len(set(base + [ec.neg(q) for q in base])) == 2*size
    return base, seed_adds, curve.adds-seed_adds, verify.adds


def tag(q):
    return 256 if q is None else q[0] & 255


def build_gap_table(base):
    curve = ec.Curve()
    buckets = defaultdict(list)
    entries = 0
    for d, e in combinations(range(1, len(base)), 2):
        for signs in product((-1, 1), repeat=3):
            q = base[0] if signs[0] == 1 else ec.neg(base[0])
            q = curve.add(q, base[d] if signs[1] == 1 else ec.neg(base[d]))
            q = curve.add(q, base[e] if signs[2] == 1 else ec.neg(base[e]))
            buckets[tag(q)].append((q, d, e, signs))
            entries += 1
    assert entries == 8*comb(len(base)-1, 2)
    return buckets, entries, curve.adds


def brute_support(base):
    curve = ec.Curve()
    support = set()
    for ids in combinations(range(len(base)), 3):
        for signs in product((-1, 1), repeat=3):
            q = None
            for i, s in zip(ids, signs):
                q = curve.add(q, base[i] if s == 1 else ec.neg(base[i]))
            support.add(q)
    return support, curve.adds


def locate(q, base, buckets):
    """Only q's coordinates enter; never a target scalar or log table."""
    curve = ec.Curve()
    current = q
    half = (ec.R+1)//2
    candidates = wrong_point = bad_bound = 0
    for shift in range(len(base)-2):
        for point, d, e, signs in buckets.get(tag(current), ()):
            candidates += 1
            if point != current:
                wrong_point += 1
                continue
            if shift+e >= len(base):
                bad_bound += 1
                continue
            witness = tuple((shift+i, s) for i, s in zip((0, d, e), signs))
            check = None
            for i, s in witness:
                check = curve.add(check, base[i] if s == 1 else ec.neg(base[i]))
            assert check == q
            return witness, curve.adds, candidates, wrong_point, bad_bound
        if shift+1 < len(base)-2:
            current = curve.mul(current, half)
    return None, curve.adds, candidates, wrong_point, bad_bound


def main():
    assert all(ec.P % d for d in range(2, isqrt(ec.P)+1))
    assert all(ec.R % d for d in range(2, isqrt(ec.R)+1))
    order = 1 + sum(
        1 if (v := (x*x*x-3*x+40) % ec.P) == 0
        else 2 if pow(v, (ec.P-1)//2, ec.P) == 1 else 0
        for x in range(ec.P)
    )
    assert order == ec.COFACTOR * ec.R == 131017
    gcurve = ec.Curve()
    g = gcurve.mul(ec.lift(3), ec.COFACTOR)
    assert g is not None and gcurve.mul(g, ec.R) is None
    for b in (8, 10, 12):
        base, seed_adds, orbit_doubles, verify_adds = orbit_base(b)
        buckets, entries, setup_adds = build_gap_table(base)
        support, brute_adds = brute_support(base)
        curve = ec.Curve(); q = None
        hits = 0; total_query_adds = total_candidates = wrong_point = bad_bound = 0
        min_adds = 10**9; max_adds = 0
        for _ in range(ec.R):
            witness, adds, candidates, wrong, bound = locate(q, base, buckets)
            assert (witness is not None) == (q in support)
            hits += witness is not None
            total_query_adds += adds; total_candidates += candidates
            wrong_point += wrong; bad_bound += bound
            min_adds = min(min_adds, adds); max_adds = max(max_adds, adds)
            q = curve.add(q, g)
        assert q is None and hits == len(support)
        print(f"B={b} seed_projection_adds={seed_adds} orbit_doubles={orbit_doubles} "
              f"seed_order_verify_adds={verify_adds} normalized_entries={entries} "
              f"normalized_setup_adds={setup_adds} brute_triples={8*comb(b,3)} "
              f"brute_adds={brute_adds} support={len(support)}/{ec.R} "
              f"coordinate_targets_checked={ec.R} recovered_witnesses={hits} "
              f"total_query_adds={total_query_adds} query_adds_range={min_adds}..{max_adds} "
              f"hash_candidates={total_candidates} wrong_point_candidates={wrong_point} "
              f"out_of_range_gap_candidates={bad_bound}")
    B = 2447
    print(f"M61_B={B} B_squared={B*B} normalized_triple_entries={8*comb(B-1,2)} "
          f"full_triple_entries={8*comb(B,3)} normalized_six_entries={64*comb(B-1,5)} "
          f"full_six_entries={64*comb(B,6)}")


if __name__ == "__main__":
    main()
