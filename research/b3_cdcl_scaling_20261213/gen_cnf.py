#!/usr/bin/env python3
"""
B3 CNF generator: prime-field ECDLP via direct MSB-first double-and-add,
Jacobian coordinates, bit-blasted mod-p arithmetic.

Field: p = 65537 = 2^16 + 1 (Fermat prime: 2^16 == -1 mod p). Field elements
are 17-bit signals (residues 0..p-1 need 17 bits since p-1 = 65536). Product
reduction: x = hi*2^16 + lo == lo - hi (mod p), one conditional correction
(valid because operands <= p-1 = 65536 give hi <= 65536).

Curve: y^2 = x^3 - 3x + bc (mod p), a = -3. Base point P of order N prime,
N >= 2^17, fixed per scalar bit count b. Target Q = [k]P pinned per instance
through unit clauses on free coordinates (xQ, yQ), so one CNF template per b
serves all k values.

Chain: R <- 2R (Jacobian doubling), then R <- R + P iff scalar bit k_j, from
O represented as Z = 0 (O-ness read off the Z bits). Final: projective
equality X = xQ*Z^2, Y = yQ*Z^3 (inversion-free) and Z != 0.

Ground truth (jacobian_double/jacobian_add/affine_mul) is independent Python
algebra used to build Q and to check solver outputs.
"""
import argparse
import json
import random

P = 65537
BP = 17          # field bit width
A = -3

# ---------------------------------------------------------------- CNF core

class CNF:
    def __init__(self):
        self.clauses = []
        self.nv = 0
        self._false = None
        self._true = None

    def var(self):
        self.nv += 1
        return self.nv

    def clause(self, *clauses):
        # Each argument is ONE clause: a tuple/list of literals, or a single
        # literal for a unit clause. Gate methods pass several clauses at once.
        for cl in clauses:
            if isinstance(cl, (tuple, list)):
                self.clauses.append(tuple(cl))
            else:
                self.clauses.append((cl,))

    def NOT(self, a):
        c = self.var()
        self.clause((-a, -c), (a, c))   # c <-> not a
        return c

    def AND(self, a, b):
        c = self.var()
        self.clause((-a, -b, c), (a, -c), (b, -c))
        return c

    def OR(self, a, b):
        c = self.var()
        self.clause((-c, a, b), (-a, c), (-b, c))
        return c

    def XOR(self, a, b):
        c = self.var()
        self.clause((-c, a, b), (-c, -a, -b), (-a, b, c), (a, -b, c))
        return c

    def FALSE(self):
        if self._false is None:
            f = self.var()
            self.clause(-f)
            self._false = f
        return self._false

    def TRUE(self):
        if self._true is None:
            f = self.var()
            self.clause(f)
            self._true = f
        return self._true

    def FA(self, a, b, cin):
        t = self.XOR(a, b)
        s = self.XOR(t, cin)
        u = self.AND(a, b)
        v = self.AND(t, cin)
        cout = self.OR(u, v)
        return s, cout

    def add_bits(self, xs, ys):
        """ripple add of two equal-length LSB-first signal lists -> (sum, carry)."""
        n = len(xs)
        out = []
        s = self.XOR(xs[0], ys[0])
        carry = self.AND(xs[0], ys[0])
        out.append(s)
        for i in range(1, n):
            s, carry = self.FA(xs[i], ys[i], carry)
            out.append(s)
        return out, carry

    def mux(self, s, a, b):
        na = self.AND(s, a)
        ns = self.NOT(s)
        nb = self.AND(ns, b)
        return self.OR(na, nb)

    def eq(self, a, b):
        self.clause((-a, b), (a, -b))

    def const(self, val, bits):
        return [self.TRUE() if (val >> i) & 1 else self.FALSE() for i in range(bits)]

    def write(self, path, extra=(), name="b3"):
        with open(path, "w") as f:
            f.write(f"p cnf {self.nv} {len(self.clauses) + len(extra)}\n")
            f.write(f"c {name}\n")
            for cl in self.clauses:
                f.write(" ".join(map(str, cl)))
                f.write(" 0\n")
            for cl in extra:
                f.write(" ".join(map(str, cl)))
                f.write(" 0\n")

# ------------------------------------------------------- modular arithmetic

class MersenneArith:
    """mod-p arithmetic for Mersenne primes p = 2^m - 1 (BP = m bits).

    Fold reduction: x = hi*2^m + lo == hi + lo (mod p); one conditional
    subtraction (x < 2p always for products of reduced operands).
    """

    def __init__(self, cnf: CNF, m: int):
        self.c = cnf
        self.m = m
        self.P = (1 << m) - 1
        self.BP = m

    def add(self, x, y):
        c = self.c
        m = self.m
        s, carry = c.add_bits(x, y)
        # true sum v = s + carry*2^m < 2p; v == s + carry (mod p).
        # t = s + carry <= 2^m fits in m+1 bits; one correction suffices
        # (t - p <= 2^m - p = 1 when t >= p).
        t, _ = c.add_bits(s + [c.FALSE()], [carry] + [c.FALSE()] * m)
        # t >= p  <=>  t + (2^m + 1) >= 2^{m+1}  (2^{m+1} - p = 2^m + 1)
        t2, ge = c.add_bits(t, c.const((1 << m) + 1, m + 1))
        # t - p = t + (2^m + 1) mod 2^{m+1}
        return [c.mux(ge, t2[i], t[i]) for i in range(m)]

    def neg(self, y):
        c = self.c
        m = self.m
        yors = y[0]
        for i in range(1, m):
            yors = c.OR(yors, y[i])
        zero = c.NOT(yors)
        comp = [c.NOT(b) for b in y]           # ~y = p - y (y >= 1); ~0 = p == 0
        return [c.mux(zero, c.FALSE(), comp[i]) for i in range(m)]

    def sub(self, x, y):
        return self.add(x, self.neg(y))

    def mul(self, x, y):
        c = self.c
        m = self.m
        acc = [c.FALSE()] * (2 * m)
        for j in range(m):
            bj = y[j]
            row = [c.AND(xi, bj) for xi in x]
            shifted = [c.FALSE()] * j + row
            shifted = shifted + [c.FALSE()] * (2 * m - len(shifted))
            acc, _ = c.add_bits(acc, shifted)
        lo = acc[:m]
        hi = acc[m:2 * m]
        t, _ = c.add_bits(hi + [c.FALSE()], lo + [c.FALSE()])  # t = hi + lo, m+1 bits
        # first correction: t >= p -> t - p (t - p <= 2^m)
        t2, ge1 = c.add_bits(t, c.const((1 << m) + 1, m + 1))
        r1 = [c.mux(ge1, t2[i], t[i]) for i in range(m + 1)]
        # second correction: r1 == p or r1 == 2^m -> r1 - p (in {0, 1})
        allones = r1[0]
        for i in range(1, m):
            allones = c.AND(allones, r1[i])
        ge2 = c.OR(r1[m], allones)
        t2b, _ = c.add_bits(r1, c.const((1 << m) + 1, m + 1))
        return [c.mux(ge2, t2b[i], r1[i]) for i in range(m)]

    def const_mul(self, k, x):
        if k == 0:
            return self.c.const(0, self.BP)
        if k == 1:
            return list(x)
        acc = self.c.const(0, self.BP)
        base = list(x)
        for i in range(self.BP):
            if (k >> i) & 1:
                acc = self.add(acc, base)
            base = self.add(base, base)
        return acc


class Arith:
    """mod-p arithmetic on BP-bit signal lists (LSB first), p = 65537."""

    def __init__(self, cnf: CNF):
        self.c = cnf
        self.BP = BP

    def add(self, x, y):
        # x, y < P. True sum <= 2P-2 = 131072, which can overflow 17 bits
        # (only when x = y = P-1): handle the carry explicitly.
        s, carry = self.c.add_bits(x, y)
        # ge = (x+y >= P): carry, or s >= P (s[16] and any low bit set)
        lowors = s[0]
        for i in range(1, 16):
            lowors = self.c.OR(lowors, s[i])
        ge = self.c.OR(carry, self.c.AND(s[16], lowors))
        # correction: s - P = s + (2^17 - P) = s + 65535 (mod 2^17); for
        # carry = 1 the true sum is 2^17 and 2^17 - P = 65535 is the answer.
        t, _ = self.c.add_bits(s, self.c.const(65535, BP))
        return [self.c.mux(ge, t[i], s[i]) for i in range(BP)]

    def neg(self, y):
        # -y mod P: y = 0 -> 0; else P - y = 65537 - y (no reduction needed).
        c = self.c
        yors = y[0]
        for i in range(1, BP):
            yors = c.OR(yors, y[i])
        zero = c.NOT(yors)
        ny = [c.NOT(b) for b in y]
        nyc, _ = c.add_bits(ny, c.const(1, BP))      # ~y + 1 = 2^17 - y
        t, _ = c.add_bits(c.const(P, BP), nyc)       # 65537 + (2^17 - y) mod 2^17
        return [c.mux(zero, c.FALSE(), t[i]) for i in range(BP)]

    def sub(self, x, y):
        return self.add(x, self.neg(y))

    def mul(self, x, y):
        c = self.c
        acc = [c.FALSE()] * (2 * BP)
        for j in range(BP):
            bj = y[j]
            row = [c.AND(xi, bj) for xi in x]
            shifted = [c.FALSE()] * j + row
            shifted = shifted + [c.FALSE()] * (2 * BP - len(shifted))
            acc, _ = c.add_bits(acc, shifted)
        lo = acc[:16] + [c.FALSE()]            # 17-bit, zero-extended
        hi = acc[16:16 + BP]                   # product < 2^32 -> hi <= 65536
        # borrow = (lo < hi). For hi >= 1, hi_c = 2^17 - hi and
        # carry(lo + hi_c) = (lo >= hi); for hi = 0 the two's complement
        # wraps to 0 and the carry is useless, so AND with hi != 0.
        hinonzero = hi[0]
        for i in range(1, BP):
            hinonzero = c.OR(hinonzero, hi[i])
        nhi = [c.NOT(b) for b in hi]
        hi_c, _ = c.add_bits(nhi, c.const(1, BP))   # -hi mod 2^17
        t, carry = c.add_bits(lo, hi_c)             # t = lo - hi mod 2^17
        neg = c.AND(hinonzero, c.NOT(carry))        # lo < hi
        tP, _ = c.add_bits(t, c.const(P, BP))
        return [c.mux(neg, tP[i], t[i]) for i in range(BP)]

    def const_mul(self, k, x):
        if k == 0:
            return self.c.const(0, BP)
        if k == 1:
            return list(x)
        acc = self.c.const(0, BP)
        base = list(x)
        for i in range(BP):
            if (k >> i) & 1:
                acc = self.add(acc, base)
            base = self.add(base, base)
        return acc

# ------------------------------------------------------------ curve algebra

def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    for d in range(3, int(n ** 0.5) + 1, 2):
        if n % d == 0:
            return False
    return True

def curve_points(bc, p=P, a=A):
    """all affine points + the count; y=0 counted once."""
    pts = []
    sq = {}
    for i in range(p):
        sq.setdefault(i * i % p, i)
    for x in range(p):
        y2 = (x * x * x + a * x + bc) % p
        if y2 == 0:
            pts.append((x, 0))
        elif y2 in sq:
            y = sq[y2]
            pts.append((x, y))
            pts.append((x, p - y))
    return pts  # order N = len(pts) + 1

def find_curve(seed, need_n_ge, p=P):
    rng = random.Random(seed)
    for _ in range(10000):
        bc = rng.randrange(0, p)
        pts = curve_points(bc, p=p)
        n = len(pts) + 1
        if n >= need_n_ge and is_prime(n):
            return bc, n, pts
    raise RuntimeError("no prime-order curve found")

# ------------------------------------------------------------- point algebra
# Ground truth: independent plain-Python Jacobian arithmetic (no bit-blasting).

def jdouble(pt, p=P):
    X, Y, Z = pt
    Aa = X * X % p
    Bb = Y * Y % p
    C = Bb * Bb % p
    D = 2 * ((X + Bb) * (X + Bb) - Aa - C) % p
    E = (3 * Aa + A * pow(Z, 4, p)) % p
    F = E * E % p
    X3 = (F - 2 * D) % p
    Y3 = (E * (D - X3) - 8 * C) % p
    Z3 = 2 * Y * Z % p
    return (X3, Y3, Z3)

def jadd(pt1, pt2, p=P):
    X1, Y1, Z1 = pt1
    X2, Y2, Z2 = pt2
    if Z1 == 0:
        return pt2
    if Z2 == 0:
        return pt1
    Z1s, Z1c = Z1 * Z1 % p, pow(Z1, 3, p)
    Z2s, Z2c = Z2 * Z2 % p, pow(Z2, 3, p)
    U1 = X1 * Z2s % p
    U2 = X2 * Z1s % p
    S1 = Y1 * Z2c % p
    S2 = Y2 * Z1c % p
    if U1 == U2:
        if S1 == S2:
            return jdouble(pt1, p)
        return (0, 0, 0)
    H = (U2 - U1) % p
    R = (S2 - S1) % p
    H2 = H * H % p
    X3 = (R * R - H * H2 - 2 * U1 * H2) % p
    Y3 = (R * (U1 * H2 - X3) - S1 * H * H2) % p
    Z3 = H * Z1 * Z2 % p
    return (X3, Y3, Z3)

def affine_mul(k, pt, p=P):
    """[k]P in Jacobian, MSB-first double-and-add (the chain the CNF encodes)."""
    X, Y, Z = 0, 0, 0
    for j in range(k.bit_length() - 1, -1, -1):
        X, Y, Z = jdouble((X, Y, Z), p)
        if (k >> j) & 1:
            X, Y, Z = jadd((X, Y, Z), (pt[0], pt[1], 1), p)
    return (X, Y, Z)

def j2a(pt, p=P):
    X, Y, Z = pt
    if Z == 0:
        return None
    z2, z3 = pow(Z, 2, p), pow(Z, 3, p)
    return (X * pow(z2, -1, p) % p, Y * pow(z3, -1, p) % p)

# ------------------------------------------------------------- CNF chain

def cnf_double(Ar, X, Y, Z):
    """Jacobian doubling, a = -3, mirroring jdouble."""
    Aa = Ar.mul(X, X)
    Bb = Ar.mul(Y, Y)
    C = Ar.mul(Bb, Bb)
    XB = Ar.add(X, Bb)
    D1 = Ar.mul(XB, XB)
    Dt = Ar.sub(D1, Aa)
    Dt = Ar.sub(Dt, C)
    D = Ar.const_mul(2, Dt)
    Z2 = Ar.mul(Z, Z)
    Z4 = Ar.mul(Z2, Z2)
    E = Ar.sub(Ar.const_mul(3, Aa), Ar.const_mul(3, Z4))
    F = Ar.mul(E, E)
    X3 = Ar.sub(F, Ar.const_mul(2, D))     # X3 = F - 2D, D = 4XY^2
    Y3a = Ar.mul(E, Ar.sub(D, X3))
    Y3 = Ar.sub(Y3a, Ar.const_mul(8, C))
    Z3 = Ar.const_mul(2, Ar.mul(Y, Z))
    return X3, Y3, Z3

def cnf_add_P(Ar, X1, Y1, Z1, xP, yP):
    """add the fixed point (xP, yP, 1) with O-mux (Z1 == 0 -> result P),
    mirroring jadd with Z2 = 1."""
    c = Ar.c
    zors = Z1[0]
    for i in range(1, Ar.BP):
        zors = c.OR(zors, Z1[i])
    isnz = c.NOT(zors)
    Z2_ = Ar.mul(Z1, Z1)
    U2 = Ar.const_mul(xP, Z2_)
    H = Ar.sub(U2, X1)
    Z1_3 = Ar.mul(Z2_, Z1)
    S2 = Ar.const_mul(yP, Z1_3)
    R = Ar.sub(S2, Y1)
    H2 = Ar.mul(H, H)
    R2 = Ar.mul(R, R)
    H3 = Ar.mul(H2, H)
    U1H2 = Ar.mul(X1, H2)
    X3 = Ar.sub(Ar.sub(R2, H3), Ar.const_mul(2, U1H2))
    Y3 = Ar.sub(Ar.mul(R, Ar.sub(U1H2, X3)), Ar.mul(Y1, H3))
    Z3 = Ar.mul(H, Z1)
    Px, Py, Pz = c.const(xP, Ar.BP), c.const(yP, Ar.BP), c.const(1, Ar.BP)
    X3 = [c.mux(isnz, Px[i], X3[i]) for i in range(Ar.BP)]
    Y3 = [c.mux(isnz, Py[i], Y3[i]) for i in range(Ar.BP)]
    Z3 = [c.mux(isnz, Pz[i], Z3[i]) for i in range(Ar.BP)]
    return X3, Y3, Z3

def build_template(b, xP, yP, ar_factory=None):
    """CNF template for scalar bit count b with base point (xP, yP).
    Free: the b scalar-bit variables and the target coordinates xQ, yQ
    (BP-bit signals each, to be pinned by unit clauses per instance).
    ar_factory: callable(cnf) -> Arith/MersenneArith; default p = 65537."""
    cnf = CNF()
    ar = ar_factory(cnf) if ar_factory is not None else Arith(cnf)
    kvars = [cnf.var() for _ in range(b)]
    X, Y, Z = ([cnf.FALSE()] * ar.BP, [cnf.FALSE()] * ar.BP, [cnf.FALSE()] * ar.BP)
    for j in range(b - 1, -1, -1):
        kj = kvars[j]
        Tx, Ty, Tz = cnf_double(ar, X, Y, Z)
        Ax, Ay, Az = cnf_add_P(ar, Tx, Ty, Tz, xP, yP)
        X = [cnf.mux(kj, Ax[i], Tx[i]) for i in range(ar.BP)]
        Y = [cnf.mux(kj, Ay[i], Ty[i]) for i in range(ar.BP)]
        Z = [cnf.mux(kj, Az[i], Tz[i]) for i in range(ar.BP)]
    xQ = [cnf.var() for _ in range(ar.BP)]
    yQ = [cnf.var() for _ in range(ar.BP)]
    Z2 = ar.mul(Z, Z)
    Z3 = ar.mul(Z2, Z)
    xQZ2 = ar.mul(xQ, Z2)
    yQZ3 = ar.mul(yQ, Z3)
    for i in range(ar.BP):
        cnf.eq(X[i], xQZ2[i])
        cnf.eq(Y[i], yQZ3[i])
    zors = Z[0]
    for i in range(1, ar.BP):
        zors = cnf.OR(zors, Z[i])
    cnf.clause((zors,))
    return cnf, kvars, xQ, yQ

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--b", type=int, required=True)
    ap.add_argument("--xP", type=int, required=True)
    ap.add_argument("--yP", type=int, required=True)
    ap.add_argument("--template", required=True)
    ap.add_argument("--meta", default=None)
    args = ap.parse_args()
    cnf, kvars, xQ, yQ = build_template(args.b, args.xP, args.yP)
    cnf.write(args.template, name=f"b3-template-b{args.b}")
    meta = {"b": args.b, "P": [args.xP, args.yP], "vars": cnf.nv,
            "clauses": len(cnf.clauses), "kvars": kvars, "xQ": xQ, "yQ": yQ}
    if args.meta:
        with open(args.meta, "w") as f:
            json.dump(meta, f)
    print(f"template b={args.b} vars={cnf.nv} clauses={len(cnf.clauses)}")

if __name__ == "__main__":
    main()