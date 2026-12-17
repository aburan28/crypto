#!/usr/bin/env python3
"""Toy checks relating Semaev summation polynomials to elliptic-net values.

Curve: short Weierstrass y^2 = x^3 + a x + b over F_p (p an odd prime), so the
classical third summation polynomial is

  S_3(x1,x2,x3) = (x1-x2)^2 x3^2 - 2((x1+x2)(x1 x2 + a) + 2b) x3
                  + (x1 x2 - a)^2 - 4b(x1+x2).

Checks (all exact in F_p):

 C1  S_3(x1,x2,x3) = (x1-x2)^2 (x3 - x(P1+P2)) (x3 - x(P1-P2)) for random
     points P1, P2 with x1 != x2.  By Stange's addition identity
     W_{u+v} W_{u-v} = (x(R_v) - x(R_u)) W_u^2 W_v^2 applied in the rank-3 net
     on (P1,P2,P3) with u = (1,1,0), v = (0,0,1), each factor is a product of
     two net values:
         x3 - x(P1+P2) = W_{(1,1,1)} W_{(1,1,-1)},
         x3 - x(P1-P2) = W_{(1,-1,1)} W_{(1,-1,-1)},
     so  S_3 = (x1-x2)^2 * prod_{eps in {+-1}^3 / +-1} W_eps.  Only the group
     law is needed to check C1; the net rewriting is Stange's identity.

 C2  Zero-set equivalence for m = 4 via the resultant construction
     S_4(x1..x4) = Res_X(S_3(x1,x2,X), S_3(x3,x4,X)):  S_4 vanishes exactly on
     abscissa tuples that admit signs with eps1 P1 + ... + eps4 P4 = O, i.e.
     exactly where some rank-4 net value W_eps vanishes (Lemma 3.1 of Zhang
     2026 / Stange).  Tested on planted solutions and random non-solutions.

 C3  Confluent case.  S_3(x1,x1,x3) = -4 N(x1) (x3 - x([2]P1)) with
     N(x) = x^3 + a x + b: the degree in x3 drops to one and the surviving
     root is the duplication abscissa.  The rank-2 net value
     W_{(2,1)}(P1,P3) = x(P1) - x(P1+P3) (addition identity, u=(1,1),
     v=(1,0)) vanishes iff [2]P1 + P3 = O, and the rank-1 net W_{(n)} =
     psi_n(P) (division polynomial) vanishes iff [n]P = O: the net carries
     multiplicities natively where S_m needs a separate confluent formula.
"""
import random
import sys

p = 10007
a, b = 3, 7
random.seed(20261216)


def inv(x):
    return pow(x % p, p - 2, p)


def on_curve(P):
    if P is None:
        return True
    x, y = P
    return (y * y - (x ** 3 + a * x + b)) % p == 0


def neg(P):
    return None if P is None else (P[0], (-P[1]) % p)


def add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * inv(2 * y1) % p
    else:
        lam = (y2 - y1) * inv(x2 - x1) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def mul(n, P):
    R = None
    Q = P
    if n < 0:
        n, Q = -n, neg(P)
    while n:
        if n & 1:
            R = add(R, Q)
        Q = add(Q, Q)
        n >>= 1
    return R


def random_point():
    while True:
        x = random.randrange(p)
        rhs = (x ** 3 + a * x + b) % p
        if rhs == 0:
            continue
        if pow(rhs, (p - 1) // 2, p) == 1:
            y = pow(rhs, (p + 1) // 4, p) if p % 4 == 3 else sqrt_mod(rhs)
            assert y * y % p == rhs
            return (x, y)


def sqrt_mod(n):
    # Tonelli-Shanks for p = 1 mod 4 (p = 10007 is 3 mod 4, so unused)
    raise NotImplementedError


def S3(x1, x2, x3):
    return ((x1 - x2) ** 2 * x3 * x3
            - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3
            + (x1 * x2 - a) ** 2 - 4 * b * (x1 + x2)) % p


def quad_coeffs(x1, x2):
    """S_3(x1,x2,X) = c2 X^2 + c1 X + c0."""
    c2 = (x1 - x2) ** 2 % p
    c1 = (-2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b)) % p
    c0 = ((x1 * x2 - a) ** 2 - 4 * b * (x1 + x2)) % p
    return c2, c1, c0


def resultant_quadratics(f, g):
    """Res_X of f = f2 X^2 + f1 X + f0 and g = g2 X^2 + g1 X + g0 (Sylvester)."""
    f2, f1, f0 = f
    g2, g1, g0 = g
    M = [[f2, f1, f0, 0], [0, f2, f1, f0], [g2, g1, g0, 0], [0, g2, g1, g0]]
    return det4(M)


def det4(M):
    M = [row[:] for row in M]
    n = 4
    d = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] % p), None)
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            d = -d
        d = d * M[c][c] % p
        ic = inv(M[c][c])
        for r in range(c + 1, n):
            f = M[r][c] * ic % p
            M[r] = [(x - f * y) % p for x, y in zip(M[r], M[c])]
    return d % p


def S4(x1, x2, x3, x4):
    return resultant_quadratics(quad_coeffs(x1, x2), quad_coeffs(x3, x4))


def psi(n, P):
    """Division polynomial value psi_n(P) by the standard recurrence (short Weierstrass)."""
    x, y = P
    cache = {0: 0, 1: 1, 2: 2 * y % p,
             3: (3 * x ** 4 + 6 * a * x * x + 12 * b * x - a * a) % p,
             4: 4 * y * (x ** 6 + 5 * a * x ** 4 + 20 * b * x ** 3 - 5 * a * a * x * x - 4 * a * b * x - 8 * b * b - a ** 3) % p}

    def f(m):
        if m in cache:
            return cache[m]
        k = m // 2
        if m % 2 == 1:
            v = (f(k + 2) * f(k) ** 3 - f(k - 1) * f(k + 1) ** 3) % p
        else:
            v = (f(k) * (f(k + 2) * f(k - 1) ** 2 - f(k - 2) * f(k + 1) ** 2)) * inv(2 * y) % p
        cache[m] = v
        return v
    return f(n)


def point_order(P, bound=20500):
    Q = P
    for n in range(1, bound):
        if Q is None:
            return n
        Q = add(Q, P)
    raise RuntimeError


def check_c1(trials=200):
    bad = 0
    for _ in range(trials):
        P1, P2 = random_point(), random_point()
        if P1[0] == P2[0]:
            continue
        s = add(P1, P2)
        d = add(P1, neg(P2))
        x3 = random.randrange(p)
        lhs = S3(P1[0], P2[0], x3)
        rhs = (P1[0] - P2[0]) ** 2 * (x3 - s[0]) * (x3 - d[0]) % p
        bad += lhs != rhs
    print(f"C1  S3 = (x1-x2)^2 (x3 - x(P1+P2)) (x3 - x(P1-P2)) on {trials} random (P1,P2,x3): failures={bad}")
    return bad == 0


def check_c2(trials=200):
    planted_fail = 0
    random_vanish = 0
    for _ in range(trials):
        P1, P2, P3 = random_point(), random_point(), random_point()
        e = [random.choice([1, -1]) for _ in range(3)]
        T = add(add(mul(e[0], P1), mul(e[1], P2)), mul(e[2], P3))
        if T is None:
            continue
        P4 = neg(T)  # e1 P1 + e2 P2 + e3 P3 + P4 = O
        if S4(P1[0], P2[0], P3[0], P4[0]) != 0:
            planted_fail += 1
        # random abscissa for P4: S4 should vanish only if some sign pattern sums to O
        R = random_point()
        v = S4(P1[0], P2[0], P3[0], R[0])
        sums_to_zero = any(
            add(add(add(mul(s1, P1), mul(s2, P2)), mul(s3, P3)), mul(s4, R)) is None
            for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1) for s4 in (1, -1))
        if (v == 0) != sums_to_zero:
            random_vanish += 1
    print(f"C2  S4 = Res_X(S3,S3): planted solutions not vanishing={planted_fail}; random tuples with (S4==0) != (some signed sum is O): {random_vanish}  (trials={trials})")
    return planted_fail == 0 and random_vanish == 0


def check_c3(trials=100):
    # confluent summation polynomial: the degree in x3 drops from 2 to 1 and
    # the surviving root is x([2]P1) (the second root x(P1-P1)=x(O) escapes).
    bad_a = 0
    for _ in range(trials):
        P1 = random_point()
        x3 = random.randrange(p)
        lhs = S3(P1[0], P1[0], x3)
        rhs = (-4 * (P1[0] ** 3 + a * P1[0] + b) * (x3 - mul(2, P1)[0])) % p
        bad_a += lhs != rhs
    print(f"C3a S3(x1,x1,x3) = -4 N(x1) (x3 - x([2]P1)) on {trials} random (P1,x3): failures={bad_a}  (confluent case: degree drops, duplication formula survives)")
    # rank-2 net value W_(2,1)(P1,P3) = x(P1) - x(P1+P3) from the addition identity with u=(1,1), v=(1,0):
    # W_(2,1) W_(0,1) = (x(R_v) - x(R_u)) W_u^2 W_v^2 = (x(P1) - x(P1+P3)) * 1
    bad = 0
    for _ in range(trials):
        P1, P3 = random_point(), random_point()
        if P1[0] == P3[0]:
            continue
        W21 = (P1[0] - add(P1, P3)[0]) % p
        vanish = W21 == 0
        rel = add(mul(2, P1), P3) is None  # 2P1 + P3 = O  <=>  x(P1+P3) = x(P1) with P1+P3 = -P1
        # x(P1+P3) = x(P1) also when P1+P3 = P1, i.e. P3 = O, excluded here; so vanish <=> rel
        bad += vanish != rel
    print(f"C3b W_(2,1) = x(P1) - x(P1+P3) vanishes iff [2]P1 + P3 = O on {trials} random pairs: failures={bad}")
    # rank-1 net = division polynomials
    P = random_point()
    r = point_order(P)
    zeros = [n for n in range(1, 3 * r + 1) if psi(n, P) == 0]
    expect = [n for n in range(1, 3 * r + 1) if n % r == 0]
    print(f"C3c rank-1 net psi_n(P), ord(P)={r}: zeros in [1,3r] = {zeros}; multiples of r = {expect}; agree={zeros == expect}")
    return bad_a == 0 and bad == 0 and zeros == expect


def main():
    print(f"curve y^2 = x^3 + {a}x + {b} over F_{p}")
    ok = check_c1() & check_c2() & check_c3()
    print("ALL CHECKS PASS" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
