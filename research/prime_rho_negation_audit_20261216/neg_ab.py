"""Three-arm step-count A/B: does the negation map pay its sqrt(2)?

Host-independent: measures STEP COUNTS to a *useful* collision (one that
yields the discrete log and verifies k*G == Q), not wall time.

Arms, on identical curves / seeds / r-adding tables:
  plain      : walk on points,  dict keyed by (x,y)
  neg_escape : walk on classes {P,-P}, dict keyed by x, deterministic escape
               on a fruitless (non-useful) repeat
  neg_naive  : same walk, no escape -> a fruitless first repeat is a closed
               deterministic loop, i.e. a STALL

Reported as the ratio neg/plain, which is 1/sqrt(2) = 0.7071 if the map pays
in full. The ratio form is independent of the literature's constant
convention for "the rho expectation".
"""
import hashlib, math, statistics, sys

# ---------------------------------------------------------------- field / curve

def isprime(n):
    if n < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0: return n == p
    d, r = n-1, 0
    while d % 2 == 0: d //= 2; r += 1
    for a in (2,3,5,7,11,13,17,19,23,29,31,37):   # deterministic < 3.3e24
        x = pow(a, d, n)
        if x in (1, n-1): continue
        for _ in range(r-1):
            x = x*x % n
            if x == n-1: break
        else: return False
    return True

def largest_p(bits):
    """Repo policy: largest prime below 2^bits with p = 3 mod 4."""
    x = (1 << bits) - 1
    while True:
        if x % 4 == 3 and isprime(x): return x
        x -= 1

class Curve:
    """y^2 = x^3 + a x + b over F_p, a = -3 (repo policy)."""
    def __init__(self, p, b):
        self.p, self.a, self.b = p, (-3) % p, b % p
    def on(self, P):
        if P is None: return True
        x, y = P
        return (y*y - (x*x*x + self.a*x + self.b)) % self.p == 0
    def add(self, P, Q):
        if P is None: return Q
        if Q is None: return P
        p = self.p
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0: return None
            lam = (3*x1*x1 + self.a) * pow(2*y1, p-2, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, p-2, p) % p
        x3 = (lam*lam - x1 - x2) % p
        return (x3, (lam*(x1 - x3) - y1) % p)
    def mul(self, k, P):
        R, Q = None, P
        k %= (self.p * 4)           # plenty; caller passes reduced k
        while k > 0:
            if k & 1: R = self.add(R, Q)
            Q = self.add(Q, Q); k >>= 1
        return R
    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)
    def lift_x(self, x):
        """p = 3 mod 4 -> sqrt by exponentiation."""
        p = self.p
        rhs = (x*x*x + self.a*x + self.b) % p
        if rhs == 0: return (x, 0)
        y = pow(rhs, (p+1)//4, p)
        return (x, y) if y*y % p == rhs else None

def point_order_bsgs(C, P):
    """Find N in the Hasse interval with N*P = O, via BSGS. Returns N or None."""
    p = C.p
    lo = p + 1 - math.isqrt(4*p) - 2
    hi = p + 1 + math.isqrt(4*p) + 2
    width = hi - lo
    m = math.isqrt(width) + 1
    # baby steps: table maps (-j)P -> j, so that finding (lo+i*m)P == (-j)P
    # gives (lo + i*m + j)P = O.
    table = {}
    R = None
    negP = C.neg(P)
    for j in range(m + 1):
        table.setdefault(R, j)
        R = C.add(R, negP)
    mP = _mul_big(C, m, P)
    Q = _mul_big(C, lo, P)
    for i in range(m + 2):                       # giant steps: (lo + i*m)P
        if Q in table:
            N = lo + i*m + table[Q]
            if lo <= N <= hi and _mul_big(C, N, P) is None:
                return N
        Q = C.add(Q, mP)
    return None

def _mul_big(C, k, P):
    if k == 0 or P is None: return None
    neg = k < 0
    k = abs(k)
    R, Q = None, P
    while k > 0:
        if k & 1: R = C.add(R, Q)
        Q = C.add(Q, Q); k >>= 1
    return C.neg(R) if neg else R

def find_curve(bits):
    """Repo policy: smallest b giving prime order, smallest-x generator."""
    p = largest_p(bits)
    for b in range(1, 400):
        C = Curve(p, b)
        if (4*C.a**3 + 27*C.b*C.b) % p == 0: continue
        P = None
        for x in range(1, 200):
            P = C.lift_x(x)
            if P: break
        if not P: continue
        N = point_order_bsgs(C, P)
        if N and isprime(N) and _mul_big(C, N, P) is None:
            return C, P, N
    return None, None, None

# ---------------------------------------------------------------- the walks

R_BRANCH = 32

def _h(v, seed):
    return int.from_bytes(hashlib.blake2b(
        b"%d:%d" % (v, seed), digest_size=8).digest(), "little")

def make_table(C, G, Q, n, seed):
    T = []
    for i in range(R_BRANCH):
        a = _h(i, seed * 7919 + 1) % n
        b = _h(i, seed * 7919 + 2) % n
        T.append((_mul_big(C, a, G), a, b, _mul_big(C, b, Q)))
    return [(C.add(t[0], t[3]), t[1], t[2]) for t in T]

def _solve(C, G, Q, n, a1, b1, a2, b2):
    """Return k if these two coefficient pairs give the log and it verifies."""
    db = (b1 - b2) % n
    if db == 0: return None
    k = (a2 - a1) * pow(db, n-2, n) % n
    return k if _mul_big(C, k, G) == Q else None

def run_plain(C, G, Q, n, seed, cap):
    T = make_table(C, G, Q, n, seed)
    a = _h(0, seed*31+5) % n; b = _h(0, seed*31+6) % n
    P = C.add(_mul_big(C, a, G), _mul_big(C, b, Q))
    seen = {}
    for steps in range(1, cap+1):
        if P is None: return ("restart", steps, 0)
        key = P
        if key in seen:
            a2, b2 = seen[key]
            k = _solve(C, G, Q, n, a, b, a2, b2)
            if k is not None: return ("ok", steps, 0)
            return ("stall", steps, 1)          # deterministic closed loop
        seen[key] = (a, b)
        idx = _h(P[0], seed) % R_BRANCH
        t, ta, tb = T[idx]
        P = C.add(P, t); a = (a + ta) % n; b = (b + tb) % n
    return ("cap", cap, 0)

def run_neg2(C, G, Q, n, seed, cap):
    """Negation walk with *immediate* 2-cycle detection (compare to the class
    two steps back) and a doubling escape, recording every visited state.
    This is the standard mitigation; run_neg's bump-escape is the weak one."""
    T = make_table(C, G, Q, n, seed)
    a = _h(0, seed*31+5) % n; b = _h(0, seed*31+6) % n
    P = C.add(_mul_big(C, a, G), _mul_big(C, b, Q))
    half = (C.p - 1)//2
    seen = {}
    prev1 = prev2 = None      # prev2 = class two steps back
    cycles = 0
    for steps in range(1, cap+1):
        if P is None: return ("restart", steps, cycles)
        if P[1] > half:
            P = C.neg(P); a = (-a) % n; b = (-b) % n
        key = P[0]
        if key in seen:
            a2, b2 = seen[key]
            k = _solve(C, G, Q, n, a, b, a2, b2)
            if k is None:
                k = _solve(C, G, Q, n, (-a) % n, (-b) % n, a2, b2)
            if k is not None: return ("ok", steps, cycles)
        else:
            seen[key] = (a, b)
        if key == prev2:                       # fruitless 2-cycle -> double
            cycles += 1
            P = C.add(P, P); a = (2*a) % n; b = (2*b) % n
            prev1 = prev2 = None
            continue
        idx = _h(key, seed) % R_BRANCH
        t, ta, tb = T[idx]
        P = C.add(P, t); a = (a + ta) % n; b = (b + tb) % n
        prev2, prev1 = prev1, key
    return ("cap", cap, cycles)

def run_neg(C, G, Q, n, seed, cap, escape):
    T = make_table(C, G, Q, n, seed)
    a = _h(0, seed*31+5) % n; b = _h(0, seed*31+6) % n
    P = C.add(_mul_big(C, a, G), _mul_big(C, b, Q))
    half = (C.p - 1)//2
    seen = {}
    fruitless = 0
    for steps in range(1, cap+1):
        if P is None: return ("restart", steps, fruitless)
        # canonical class representative: |y|
        if P[1] > half:
            P = C.neg(P); a = (-a) % n; b = (-b) % n
        key = P[0]
        if key in seen:
            a2, b2 = seen[key]
            k = _solve(C, G, Q, n, a, b, a2, b2)
            if k is None:
                k = _solve(C, G, Q, n, (-a) % n, (-b) % n, a2, b2)
            if k is not None: return ("ok", steps, fruitless)
            fruitless += 1
            if not escape: return ("stall", steps, fruitless)
            bump = 1                            # deterministic escape
        else:
            seen[key] = (a, b)
            bump = 0
        idx = (_h(P[0], seed) + bump) % R_BRANCH
        t, ta, tb = T[idx]
        P = C.add(P, t); a = (a + ta) % n; b = (b + tb) % n
    return ("cap", cap, fruitless)

# ---------------------------------------------------------------- driver

def geo(v): return math.exp(sum(math.log(x) for x in v)/len(v))

def main():
    plan = [(int(b), int(s)) for b, s in
            (x.split(":") for x in sys.argv[1].split(","))]
    print(f"r-adding branches: {R_BRANCH}   metric: steps to a VERIFIED log\n")
    for bits, nseeds in plan:
        C, G, N = find_curve(bits)
        if C is None:
            print(f"{bits:>3} bits: no prime-order curve found"); continue
        n = N
        print(f"=== {bits} bits   p={C.p}  b={C.b}  n={n}  "
              f"prime={isprime(n)}  G={G} ===")
        cap = int(40 * math.isqrt(n)) + 10000
        ps, ns, cs, fr, cy, stalls_naive, stalls_esc, oks = [], [], [], [], [], 0, 0, 0
        for s in range(1, nseeds+1):
            Q = _mul_big(C, _h(s, 99) % (n-1) + 1, G)
            rp, sp, _ = run_plain(C, G, Q, n, s, cap)
            rn, sn, fn = run_neg(C, G, Q, n, s, cap, escape=True)
            rc, sc, cc = run_neg2(C, G, Q, n, s, cap)
            rv, sv, fv = run_neg(C, G, Q, n, s, cap, escape=False)
            if rv == "stall": stalls_naive += 1
            if rn == "stall": stalls_esc += 1
            if rp == "ok" and rn == "ok" and rc == "ok":
                ps.append(sp); ns.append(sn); cs.append(sc)
                fr.append(fn); cy.append(cc); oks += 1
        if oks == 0:
            print("  no paired successes\n"); continue
        rb = [a/b for a, b in zip(ns, ps)]     # weak bump-escape
        rc_ = [a/b for a, b in zip(cs, ps)]    # proper 2-cycle escape
        sq = math.isqrt(n)
        print(f"  paired successes: {oks}/{nseeds}")
        print(f"  plain        steps: median {statistics.median(ps):>12,.0f}  "
              f"geo {geo(ps):>12,.0f}   /sqrt(n) {geo(ps)/sq:.3f}")
        print(f"  neg bump-esc steps: median {statistics.median(ns):>12,.0f}  "
              f"geo {geo(ns):>12,.0f}   /sqrt(n) {geo(ns)/sq:.3f}")
        print(f"  neg 2cyc-esc steps: median {statistics.median(cs):>12,.0f}  "
              f"geo {geo(cs):>12,.0f}   /sqrt(n) {geo(cs)/sq:.3f}")
        print(f"  RATIO bump-escape : median {statistics.median(rb):>6.3f}  "
              f"geo {geo(rb):>6.3f}   (0.707 if the map pays)")
        print(f"  RATIO 2cyc-escape : median {statistics.median(rc_):>6.3f}  "
              f"geo {geo(rc_):>6.3f}   (0.707 if the map pays)")
        print(f"  fruitless (bump arm): total {sum(fr)}, med {statistics.median(fr)}"
              f"   | 2-cycles caught (2cyc arm): total {sum(cy)}, "
              f"med {statistics.median(cy)}")
        print(f"  naive-arm stalls (no escape): {stalls_naive}/{nseeds}  "
              f"| bump-arm stalls: {stalls_esc}/{nseeds}")
        print(f"  theory: plain {math.sqrt(math.pi/2):.4f}*sqrt(n), "
              f"neg {math.sqrt(math.pi/4):.4f}*sqrt(n)\n")

main()
