#!/usr/bin/env python3
"""X5 — link/reduction rank lemmas (campaign NEXT.md item 5, delphi
a2-mythos-w2 L1/L2): exact rank, under natural and random balanced splits,
of

  C_x     = {(t, t') in F_p^2 : S3(t, x, t') = 0}   (the S3 link at a
            small-x factor-base point x), terminals 2b bits;
  RED     = {(z, s) : z in [0, 2^{2b}), s = z mod p}, terminals 3b bits.

Prediction (L1/L2): log2 rank >= b - 2 for every (1/3, 2/3)-balanced split.
Kill: any balanced split with log2 rank <= 0.6 b.

Method: sparse matrices over GF(q), q a random 61-bit prime; rows built
exactly (quadratic root-finding for C_x); elimination with column pivots.
"""
import json
import random
from collections import defaultdict

def isqrt_mod(a, p):
    # p = 3 mod 4
    if a % p == 0:
        return 0
    r = pow(a, (p + 1) // 4, p)
    return r if r * r % p == a % p else None

def s3_coeffs(t, x, a, b, p):
    """S3(t, x, u) = A u^2 - 2 B u + C over F_p."""
    A = (t - x) * (t - x) % p
    B = ((t + x) * ((t * x + a) % p) + 2 * b) % p
    C = ((t * x - a) * (t * x - a) - 4 * b * (t + x)) % p
    return A, B, C

def link_rows(p, a, b, x, limit):
    """{(t, t') : S3(t, x, t') = 0} as row -> [col candidates]."""
    rows = defaultdict(list)
    for t in range(min(limit, p)):
        A, B, C = s3_coeffs(t, x, a, b, p)
        if A == 0:
            # t = x: linear in u (or constant): -2Bu + C = 0
            if B % p != 0:
                u = C * pow((2 * B) % p, p - 2, p) % p
                rows[t].append(u)
            continue
        disc = (B * B - A * C) % p
        s = isqrt_mod(disc, p)
        if s is None:
            continue
        inv = pow(2 * A % p, p - 2, p)
        rows[t].append((B + s) * inv % p)
        rows[t].append((B - s) * inv % p)
    return rows

def sparse_rank(entries, q):
    """entries: dict row_key -> {col_key: value}. Exact rank over GF(q)."""
    rows = defaultdict(dict)
    for r, cols in entries.items():
        for c, v in cols.items():
            if v % q:
                rows[r][c] = v % q
    by_col = defaultdict(set)
    for r, cols in rows.items():
        for c in cols:
            by_col[c].add(r)
    pivots = {}
    order = sorted(by_col.keys())
    for c in order:
        candidates = [r for r in by_col[c] if r not in pivots and rows[r].get(c)]
        if not candidates:
            continue
        pr = candidates[0]
        pivots[pr] = c
        pv = rows[pr][c]
        inv = pow(pv, q - 2, q)
        for r in candidates[1:]:
            f = rows[r][c] * inv % q
            if not f:
                continue
            for cc, vv in rows[pr].items():
                nv = (rows[r].get(cc, 0) - f * vv) % q
                if nv:
                    rows[r][cc] = nv
                    by_col[cc].add(r)
                else:
                    rows[r].pop(cc, None)
            rows[r].pop(c, None)
    return len(pivots)

def split_key(t, t2, b, positions, total):
    """Key of the (t, t') pair's `total` bits restricted to positions."""
    bits = t | (t2 << b)
    return sum(((bits >> i) & 1) << j for j, i in enumerate(positions))

def natural_and_random_splits(n_bits, half, rng, count=30):
    splits = [list(range(half)), list(range(n_bits - half, n_bits))]
    while len(splits) < count + 2:
        s = sorted(rng.sample(range(n_bits), half))
        if s not in splits:
            splits.append(s)
    return splits

def main():
    rng = random.Random(20261204)
    q = (1 << 61) - 1
    # find curves: reuse small certified ones (p = 3 mod 4, prime order).
    # For the rank lemma the curve just needs a, b, p; order matters only
    # for interpretation. Use the pilot primes with toy curve parameters.
    def is_prime(n):
        if n < 2:
            return False
        for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if n % sp == 0:
                return n == sp
        d, s = n - 1, 0
        while d % 2 == 0:
            d //= 2; s += 1
        for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            x = pow(sp, d, n)
            if x in (1, n - 1):
                continue
            for _ in range(s - 1):
                x = x * x % n
                if x == n - 1:
                    break
            else:
                return False
        return True
    curves = []
    for bits in (8, 10, 12):
        p = (1 << bits) - 1
        while not (p % 4 == 3 and is_prime(p)):
            p -= 2
        a, b = 2, 3
        curves.append((bits, p, a, b))
    out = {"q": q, "link": [], "reduction": []}
    for bits, p, a, b in curves:
        limit = 1 << bits
        for x in (1, 2, 3, 5):
            link = link_rows(p, a, b, x, limit)
            splits = natural_and_random_splits(2 * bits, bits, rng)
            ranks = []
            for side in splits:
                other = [i for i in range(2 * bits) if i not in set(side)]
                entries = {}
                for t, ups in link.items():
                    for u in ups:
                        if u >= limit:
                            continue
                        r = split_key(t, u, bits, side, 2 * bits)
                        c = split_key(t, u, bits, other, 2 * bits)
                        # value: random-ish nonzero marker; structure fixed
                        entries.setdefault(r, {})
                        entries[r][c] = (r * 1315423911 + c * 2654435761 + 1) % q
                ranks.append(sparse_rank(entries, q))
            mn = min(ranks)
            out["link"].append({"bits": bits, "p": p, "x": x, "rows": len(link),
                                "min_rank": mn, "log2_min_rank_over_b": mn.bit_length() / bits,
                                "all_ranks": ranks})
            print(f"link b={bits} x={x}: rows={len(link)} min_rank={mn} "
                  f"rho={mn.bit_length()/bits:.3f} (pred >= {1-2/bits:.3f}, kill 0.6)")
        # reduction relation {(z, s)}: 3b bits, |A| = 3b//2
        splits = natural_and_random_splits(3 * bits, (3 * bits) // 2, rng, 10)
        ranks = []
        for side in splits:
            other = [i for i in range(3 * bits) if i not in set(side)]
            entries = {}
            if bits > 10:
                break
            for z in range(1 << (2 * bits)):
                s = z % p
                bitsall = z | (s << (2 * bits))
                r = sum(((bitsall >> i) & 1) << j for j, i in enumerate(side))
                c = sum(((bitsall >> i) & 1) << j for j, i in enumerate(other))
                entries.setdefault(r, {})
                entries[r][c] = (r * 747796405 + c * 2891336453 + 1) % q
            ranks.append(sparse_rank(entries, q))
        if ranks:
            mn = min(ranks)
            out["reduction"].append({"bits": bits, "p": p, "min_rank": mn,
                                     "log2_min_rank_over_b": mn.bit_length() / bits,
                                     "all_ranks": ranks})
            print(f"reduction b={bits}: min_rank={mn} rho={mn.bit_length()/bits:.3f} "
                  f"(pred >= {1-2/bits:.3f}, kill 0.6)")
    json.dump(out, open("rank_lemmas.json", "w"), indent=1)

if __name__ == "__main__":
    main()
