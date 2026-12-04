#!/usr/bin/env python3
"""Q1 control: integer-multiplier twisted base (NO endomorphism).  Base atoms = +-a*P_j, a=1..A, one unknown log per P_j.
Same cost counting as q1_toy.py (counted group additions + 4*cols^2 LA).  A=1 is the plain signed base.  [pcc:unverified]"""
import sys, json, random, time, statistics as st
from q1_toy import EC, OPS, make_curve, solve_mod, find_prime

def run(curve, A, B0, seed, k_secret):
    E, G, r, auts, eigs = curve; p = E.p
    OPS["grp"] = 0; rng = random.Random(seed); Q = E.mul(k_secret, G)
    logs, atoms, seen, ncols = [], [], set(), B0 + 1
    while len(logs) < B0:
        g = rng.randrange(1, r); P = E.mul(g, G)
        if P[0] in seen: continue
        seen.add(P[0]); j = len(logs); logs.append(g)
        cur = None
        for a in range(1, A + 1):
            cur = E.add(cur, P)
            atoms.append((cur, j, a)); atoms.append(((cur[0], -cur[1] % p), j, -a))
    key = lambda P: min(P, (P[0], -P[1] % p))
    table = {}
    for e1 in atoms:
        if e1[2] < 0: continue
        for e2 in atoms:
            s = E.add(e1[0], e2[0])
            if s is None: continue
            k_ = key(s)
            if k_ not in table:
                table[k_] = (e1, e2, 1 if k_ == s else -1)
    build = OPS["grp"]
    s2 = []
    for k_ in table: s2.append(k_); s2.append((k_[0], -k_[1] % p))
    rows, rhs, attempts, probes, sol = [], [], 0, 0, None
    rr = random.Random(seed ^ 0xA5A5); need = ncols + 4
    def acc(row, point, sign=1):
        k_ = key(point); e1, e2, eb = table[k_]
        w = 1 if point == k_ else -1
        for (_, j, c) in (e1, e2): row[j] = (row[j] + sign * w * eb * c) % r
    while attempts < 4000:
        attempts += 1
        a_t, b_t = rr.randrange(1, r), rr.randrange(1, r)
        R = E.add(E.mul(a_t, G), E.mul(b_t, Q))
        if R is None: continue
        found = {}
        for s1 in s2:
            probes += 1
            D = E.add(R, (s1[0], -s1[1] % p))
            if D is None: continue
            k2 = key(D)
            if k2 in table and (key(s1), k2) not in found and (k2, key(s1)) not in found: found[(key(s1), k2)] = (s1, D)
        for (_, _), (s1, D) in found.items():
            row = [0] * ncols; acc(row, s1); acc(row, D)
            rows.append(row[:B0] + [(-b_t) % r]); rhs.append(a_t % r)
        if len(rows) >= need:
            sol = solve_mod(rows, rhs, ncols, r)
            if sol is not None: break
            need = len(rows) + 3
    ok = sol is not None and sol[B0] == k_secret % r and all(sol[j] == logs[j] % r for j in range(B0))
    la = 4 * ncols * ncols
    return dict(A=A, B0=B0, B=2 * A * B0, ok=ok, grp=OPS["grp"], tot_w1=OPS["grp"] + la, tot_w01=OPS["grp"] + .1 * la, attempts=attempts)

if __name__ == "__main__":
    bits_list = [int(x) for x in sys.argv[1].split(",")]; nseed = int(sys.argv[2]); t0 = time.time()
    for bits in bits_list:
        p = find_prime(bits); curve = make_curve(p, "j0", seed=bits); r = curve[2]
        best = {}
        for A in (1, 3, 6, 12, 24):
            Bp = (r / 2) ** (1 / 3)
            for f in (0.15, 0.25, 0.4, 0.65, 1.0, 1.5):
                B0 = max(3, int(Bp / (2 * A) * f * 2))
                res = [run(curve, A, B0, 7919 * (s + 1) + bits, random.Random(1000 * bits + s).randrange(2, r)) for s in range(nseed)]
                assert all(x["ok"] for x in res), res
                m = st.median(x["tot_w1"] for x in res)
                if A not in best or m < best[A][0]: best[A] = (m, B0, st.median(x["grp"] for x in res))
        print(json.dumps(dict(bits=bits, r=r, **{f"A{A}": dict(tot_w1=v[0], B0=v[1], grp=v[2]) for A, v in best.items()})), flush=True)
    print("elapsed", round(time.time() - t0, 1), file=sys.stderr)
