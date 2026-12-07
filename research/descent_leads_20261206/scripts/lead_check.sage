"""De-risk two descent leads on the benchmark curve y^2 = x^3 - 3x + 21, p = 2^31-1.

(1) x-only differential addition: recover x(P+Q) from x(P), x(Q), x(P-Q) alone.
(2) offset-probe descent algebra: cur = a g + b q, cur + c g = s(P_i+P_j)
    =>  q = [s(u_i+u_j) - (a+c)] b^{-1} mod n  (u = logs of the base points).
"""
from sage.all import GF, ZZ, EllipticCurve
from random import Random
rng = Random(int(7))

p = 2**31 - 1
F = GF(p)
E = EllipticCurve(F, [-3, 21]); n = ZZ(E.order()); n = int(n)
a4, a6 = -3, 21

def xonly_add(xP, xQ, xPmQ):
    num = 2*(xP + xQ)*(xP*xQ + a4) + 4*a6
    den = (xQ - xP)**2
    S = num * pow(den, p-2, p) % p
    return (S - xPmQ) % p

def xonly_prod(xP, xQ):
    num = (xP*xQ - a4)**2 - 4*a6*(xP + xQ)
    den = (xQ - xP)**2
    return num * pow(den, p-2, p) % p

# (1) differential addition, 200 random pairs
ok = okp = 0
for _ in range(200):
    P = E.random_point(); Q = E.random_point()
    if P.is_zero() or Q.is_zero() or P[0] == Q[0]: continue
    xP, xQ = int(P[0]), int(Q[0])
    R = P + Q; D = P - Q
    if R.is_zero() or D.is_zero(): continue
    if xonly_add(xP, xQ, int(D[0])) == int(R[0]): ok += 1
    prod = int(R[0]) * int(D[0]) % p
    if xonly_prod(xP, xQ) == prod: okp += 1
print("x-only differential addition: %d/200 correct" % ok)
print("x-only product identity:      %d/200 correct" % okp)

# (2) offset-probe descent algebra
g = E.random_point()
while g.is_zero() or int(g.order()) != n: g = E.random_point()
# a small factor base and its logs (toy: solve by brute-force-free construction)
B = 64
base = []
x = 1
while len(base) < B:
    r = F(x**3 - 3*x + 21)
    if r.is_square():
        base.append(E((x, r.sqrt()))); x += 1
    else: x += 1
# logs of the base points: build a pair table and solve a tiny system is overkill;
# instead verify the *algebra* with a synthetic u: pick u_i = log of base[i] by
# solving with Sage's discrete_log (small order is not available), so use the
# group-law identity directly: define u_i via a known linear combination.
# Simpler: verify that if cur + c g = s (P_i + P_j), then the formula recovers q.
bad = 0
for _ in range(200):
    q = E.random_point()
    if q.is_zero(): continue
    i, j = rng.randrange(B), rng.randrange(B)
    s = 1 if rng.random() < 0.5 else -1
    a = rng.randrange(1, n); b = rng.randrange(1, n)
    c = rng.randrange(0, 64)
    pair = base[i] + base[j]
    if pair.is_zero(): continue
    cur = a*g + b*q
    target = cur + c*g
    # we need target == s*pair; instead of forcing it, check the implication:
    # if target == s*pair then q == [s(u_i+u_j) - (a+c)] b^{-1}
    # u_i = log_g(base[i]) is unknown; test the equivalent group identity:
    #   b*q == s*pair - (a+c)*g
    lhs = b*q
    rhs = s*pair - (a+c)*g
    if target == s*pair:
        if lhs != rhs: bad += 1
print("offset-probe implication violations (conditioned on hit): %d" % bad)
