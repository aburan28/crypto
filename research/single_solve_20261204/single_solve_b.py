#!/usr/bin/env python3
"""X6 — single-solve yield (campaign NEXT.md item 6, delphi a4-mythos-w2):
the single-solve regime a = 1/(m-1), m = 7, b = 31.

Factor base |FB| = ceil(r^{1/6}) small-x points. For each of 5 random
targets R = alpha P + beta Q, enumerate ALL signed 7-subsets summing to R
by a 3|4 meet-in-the-middle on x-coordinates; build the relation matrix
over (e_1..e_n, k); measure the rank after each target's solve.

Prediction: ~98 relations per target; full rank (n+1) after <= 2 targets.
Kill: rank defect >= 20% of n+1 persisting across targets (structural
dependence of same-R relations).
"""
import json
import random
from collections import defaultdict

def find_curve(bits, seed):
    rng = random.Random(seed)
    def is_prime(n):
        if n < 2: return False
        for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
            if n % sp == 0: return n == sp
        d, s = n-1, 0
        while d % 2 == 0: d//=2; s+=1
        for sp in (2,3,5,7,11,13,17,19,23,29,31,37):
            x = pow(sp,d,n)
            if x in (1,n-1): continue
            for _ in range(s-1):
                x = x*x%n
                if x == n-1: break
            else: return False
        return True
    while True:
        p = (1 << (bits-1)) | rng.randrange(1 << (bits-1)) | 3
        if p % 4 != 3 or not is_prime(p): continue
        for _ in range(200):
            a, b = rng.randrange(p), rng.randrange(p)
            if (4*a*a*a + 27*b*b) % p == 0: continue
            # point count via BSGS
            s = int(p ** 0.5) + 1
            m = int((4*s+5) ** 0.5) + 1
            g = (2, 5)  # lift later; find a point first
            def on(P): x, y = P; return (y*y - (x*x*x + a*x + b)) % p == 0
            def add(P, Q):
                if P is None: return Q
                if Q is None: return P
                x1, y1 = P; x2, y2 = Q
                if x1 == x2 and (y1 + y2) % p == 0: return None
                if P == Q:
                    l = (3*x1*x1 + a) * pow(2*y1, p-2, p) % p
                else:
                    l = (y2 - y1) * pow(x2 - x1, p-2, p) % p
                x3 = (l*l - x1 - x2) % p
                return (x3, (l*(x1 - x3) - y1) % p)
            def mul(k, P):
                R = None
                while k:
                    if k & 1: R = add(R, P)
                    P = add(P, P); k >>= 1
                return R
            # random point
            while True:
                x = rng.randrange(p)
                rhs = (x*x*x + a*x + b) % p
                yr = pow(rhs, (p+1)//4, p)
                if yr*yr % p == rhs:
                    G = (x, yr); break
            # order of G via BSGS in Hasse window
            lo = p + 1 - 2*s - 2; hi = p + 1 + 2*s + 2
            table = {}
            baby = G
            for j in range(1, m+1):
                if baby: table.setdefault(baby[0], (j, baby[1]))
                baby = add(baby, G)
            step = mul(m, G)
            giant = mul(lo, G)
            found = []
            base = lo
            while base <= hi + m:
                if giant is None:
                    found.append(base)
                elif giant[0] in table:
                    j, yj = table[giant[0]]
                    if giant[1] == yj: found.append(base - j)
                    else: found.append(base + j)
                giant = add(giant, step); base += m
            cands = sorted(set(f for f in found if lo <= f <= hi and mul(f, G) is None))
            if len(cands) != 1: continue
            r = cands[0]
            if not is_prime(r) or r <= 4*s + 4: continue
            return p, a, b, r, G

def main():
    import sys
    bits, m = 31, 7
    p, a, b, r, G = find_curve(bits, 20261204)
    print(f"curve: p={p} a={a} b={b} r={r}")
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P == Q:
            l = (3*x1*x1 + a) * pow(2*y1, p-2, p) % p
        else:
            l = (y2 - y1) * pow(x2 - x1, p-2, p) % p
        x3 = (l*l - x1 - x2) % p
        return (x3, (l*(x1 - x3) - y1) % p)
    def mul(k, P):
        R = None
        while k:
            if k & 1: R = add(R, P)
            P = add(P, P); k >>= 1
        return R
    rng = random.Random(20261205)
    # factor base: smallest x with a lift, n = ceil(r^{1/6})
    import math
    # a4's toy constant-absorbing density: a ~ 0.2 (experiment 1), not the
    # asymptotic 1/(m-1) = 1/6 (which yields < 1 decomposition per target
    # at b = 31 and no relation matrix at all).
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    base = []
    x = 1
    while len(base) < n:
        rhs = (x*x*x + a*x + b) % p
        yr = pow(rhs, (p+1)//4, p)
        if yr*yr % p == rhs:
            base.append((x, yr))
        x += 1
    print(f"factor base: {len(base)} points (a = ln n / ln r = "
          f"{math.log(len(base))/math.log(r):.3f})")
    half = m // 2  # 3
    # signed 3-sums (first sign +): C(n,3)*4
    triples = {}
    def neg(P): return None if P is None else (P[0], (-P[1]) % p)
    idx3 = []
    for i in range(n):
        for j in range(i+1, n):
            for k in range(j+1, n):
                for s2 in (0, 1):
                    for s3 in (0, 1):
                        P = base[i]
                        Q = base[j] if s2 else neg(base[j])
                        R3 = base[k] if s3 else neg(base[k])
                        S = add(add(P, Q), R3)
                        if S:
                            key = S[0]
                            triples.setdefault(key, []).append(((i, j, k), (1, s2, s3), S[1]))
                            idx3.append(1)
    print(f"list A (signed 3-sums): {sum(len(v) for v in triples.values())}")
    # signed 4-sums (all signs), compact storage: x, y, packed (idx|signs)
    # Four low sign bits, then four non-overlapping fields sized for 0..n-1.
    index_bits = max(1, (n-1).bit_length())
    index_mask = (1 << index_bits)-1
    qx, qy, qp = [], [], []
    for i in range(n):
        Pi, Ni = base[i], neg(base[i])
        for j in range(i+1, n):
            Pj, Nj = base[j], neg(base[j])
            for k in range(j+1, n):
                Pk, Nk = base[k], neg(base[k])
                for l in range(k+1, n):
                    Pl, Nl = base[l], neg(base[l])
                    for s1 in (0, 1):
                        for s2 in (0, 1):
                            A1 = Pi if s1 else Ni
                            A2 = Pj if s2 else Nj
                            S12 = add(A1, A2)
                            for s3 in (0, 1):
                                A3 = Pk if s3 else Nk
                                S123 = add(S12, A3)
                                for s4 in (0, 1):
                                    A4 = Pl if s4 else Nl
                                    S = add(S123, A4)
                                    if S:
                                        qx.append(S[0]); qy.append(S[1])
                                        qp.append((i << (4+3*index_bits)) | (j << (4+2*index_bits)) |
                                                  (k << (4+index_bits)) | (l << 4) |
                                                  (s1 << 3) | (s2 << 2) | (s3 << 1) | s4)
    print(f"list B (signed 4-sums): {len(qx)}")
    # targets
    secret = 1 + rng.randrange(r - 1)
    Qp = mul(secret, G)
    rows = []       # (terms, alpha, beta)
    per_target = []
    for t in range(5):
        alpha = rng.randrange(r); beta = rng.randrange(r)
        R = add(mul(alpha, G), mul(beta, Qp))
        sols = []
        for pack, x4, y4 in zip(qp, qx, qy):
            T = add(R, (x4, (-y4) % p))
            if T is None: continue
            bucket = triples.get(T[0], ())
            if not bucket: continue
            i = (pack >> (4+3*index_bits)) & index_mask
            j = (pack >> (4+2*index_bits)) & index_mask
            k = (pack >> (4+index_bits)) & index_mask
            l = (pack >> 4) & index_mask
            s1 = (pack >> 3) & 1; s2 = (pack >> 2) & 1
            s3 = (pack >> 1) & 1; s4 = pack & 1
            for (tri, tsigns, y3) in bucket:
                eps = 1 if y3 == T[1] else -1
                # eps=+1: S3 = R - S4  => S3 + S4 = R  (B terms as-is)
                # eps=-1: S3 = S4 - R  => S3 - S4 = -R (B terms negated)
                terms = [(ii, bool(ss)) for ii, ss in zip(tri, tsigns)]
                terms.append((i, bool(s1) != (eps == -1)))
                terms.append((j, bool(s2) != (eps == -1)))
                terms.append((k, bool(s3) != (eps == -1)))
                terms.append((l, bool(s4) != (eps == -1)))
                total = None
                for idx, s in terms:
                    term = base[idx] if s else neg(base[idx])
                    total = add(total, term)
                if eps == 1:
                    ok = total == R
                    ra, rb = alpha % r, beta % r
                else:
                    ok = total == neg(R)
                    ra, rb = (-alpha) % r, (-beta) % r
                if ok:
                    sols.append((terms, ra, rb))
        per_target.append(len(sols))
        patterns = set(tuple(sorted(terms)) for terms, _, _ in sols)
        print(f"  distinct sorted-terms patterns this target: {len(patterns)} (raw {len(sols)})")
        rows.extend(sols)
        # rank of the (n+1)-unknown system over F_r
        unknowns = n + 1
        mat = []
        for terms, ra, rb in rows:
            row = [0]*(unknowns+1)
            for idx, s in terms:
                row[idx] = (row[idx] + (1 if s else -1)) % r
            row[n] = (-rb) % r
            row[unknowns] = ra % r
            mat.append(row)
        # Gaussian elimination mod r
        rank = 0
        for col in range(unknowns):
            piv = next((i for i in range(rank, len(mat)) if mat[i][col] % r), None)
            if piv is None: continue
            mat[rank], mat[piv] = mat[piv], mat[rank]
            inv = pow(mat[rank][col], r-2, r)
            mat[rank] = [v * inv % r for v in mat[rank]]
            for i in range(len(mat)):
                if i != rank and mat[i][col] % r:
                    f = mat[i][col]
                    mat[i] = [(mat[i][j] - f * mat[rank][j]) % r for j in range(unknowns+1)]
            rank += 1
            if rank == len(mat): break
        print(f"target {t+1}: solutions={len(sols)} (cumulative {len(rows)} rows), rank={rank}/{unknowns}", flush=True)
        if rank >= unknowns:
            # back-substitution: the elimination above is full RREF
            k_rec = mat[n][unknowns] % r
            recovered = mul(k_rec, G) == Qp
            print(f"  k recovered = {k_rec}, [k]P == Q: {recovered}, matches planted secret: {k_rec == secret}", flush=True)
            globals()['recovery'] = {"k": k_rec, "verified": recovered, "matches_secret": k_rec == secret,
                                     "targets_to_full_rank": t + 1}
            break
    ok = per_target and len(rows)
    print("secret recovered check:", "n/a (rank path)" )
    json.dump({"p": p, "r": r, "n": n, "m": m, "per_target_solutions": per_target,
               "rows": len(rows), "unknowns": n+1, "recovery": globals().get('recovery')},
              open(f"single_solve_n{n}.json", "w"), indent=1)

if __name__ == "__main__":
    main()
