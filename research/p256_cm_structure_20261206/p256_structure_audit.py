#!/usr/bin/env python3
"""P-256 structure audit: what CM / special structure does the incumbent have?

Purpose (2026-12-06): the CM/cover programme (research/cm_cover_ecdlp_20261205,
C1-C20) closed CM endomorphisms and cover decompositions as *generic* on
E(F_p).  This script instantiates the gate on P-256 itself and records the
exact numbers, so that every "CM or special structure" lead can be triaged
against P-256 with a certificate instead of an analogy.

Outputs (all asserted):
  A. curve invariants: j, Frobenius trace t, CM discriminant 4p - t^2
  B. small-discriminant scan: no d <= 10^6 with 4p - t^2 = d * f^2
     -> every non-scalar endomorphism has degree > 250000
  C. the rational 3-isogeny: psi_3 = (linear)(cubic); the linear root gives a
     non-residue y^2, so there is no rational 3-torsion, only a rational
     3-isogeny; explicit Velu codomain verified pointwise
  D. embedding degree > 20000 (MOV closed), n prime (Pohlig-Hellman closed)
  E. p-specific structure: v2(p+1) = 96 (Solinas), p = 1 mod 3, v3(p-1) = 1

Run: python3 p256_structure_audit.py
"""
from math import isqrt
import sympy as sp

P = 0xFFFFFFFF00000001000000000000000000000000FFFFFFFFFFFFFFFFFFFFFFFF
N = 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551
A = -3
B = 0x5AC635D8AA3A93E7B3EBBD55769886BC651D06B0CC53B0F63BCE3C3E27D2604B


def check(ok, msg):
    print(("PASS " if ok else "FAIL ") + msg)
    if not ok:
        raise SystemExit(1)


# ---------- field / curve helpers ----------
def on_curve(x, y):
    return (y * y - (x * x * x + A * x + B)) % P == 0


def add(aa, Pt, Qt):
    if Pt is None:
        return Qt
    if Qt is None:
        return Pt
    x1, y1 = Pt
    x2, y2 = Qt
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if Pt == Qt:
        lam = (3 * x1 * x1 + aa) * pow(2 * y1, -1, P) % P
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, P) % P
    x3 = (lam * lam - x1 - x2) % P
    return (x3, (lam * (x1 - x3) - y1) % P)


def mul(aa, k, Pt):
    R = None
    while k:
        if k & 1:
            R = add(aa, R, Pt)
        Pt = add(aa, Pt, Pt)
        k >>= 1
    return R


def sqrt_mod(a):
    """Tonelli-Shanks; P = 3 mod 4 so the simple case applies."""
    if a % P == 0:
        return 0
    if pow(a, (P - 1) // 2, P) != 1:
        return None
    return pow(a, (P + 1) // 4, P)


def random_point(seed):
    x = seed % P
    while True:
        r = sqrt_mod((x * x * x + A * x + B) % P)
        if r is not None:
            return (x, r)
        x += 1


# ---------- A. invariants ----------
print("== A. curve invariants ==")
t = P + 1 - N
print(f"p = {hex(P)}")
print(f"n = {hex(N)}")
print(f"t = p + 1 - n = {t}  ({t.bit_length()} bits, 2*sqrt(p) has {2*isqrt(P).bit_length()} bits)")
check(0 < t < 2 * isqrt(P) + 1, "Frobenius trace satisfies the Hasse bound")
check(N % 3 == 1, "n = 1 mod 3 (no rational 3-torsion)")
j_den = (4 * A**3 + 27 * B * B) % P
check(j_den != 0, "4a^3 + 27b^2 != 0 (smooth curve)")
j = 1728 * 4 * A**3 % P * pow(j_den, -1, P) % P
print(f"j = {hex(j)}")
check(j != 0, "j != 0  (so Aut(E) = {+-1}, no order-3/6 automorphism)")
check(j != 1728 % P, "j != 1728 (no order-4 automorphism)")
D = t * t - 4 * P            # negative; disc(Z[pi])
F = 4 * P - t * t            # = |D|
print(f"D = t^2 - 4p = -{F}")
check(D % 4 == 1 or D % 4 == 0, "D is a quadratic discriminant")
print(f"D mod 4 = {D % 4}  ->  D = D_K * f^2 with D_K = 1 mod 4 and f odd")
check(D % 4 == 1, "D = 1 mod 4 (t odd, 4p = 0 mod 4)")

# ---------- B. small-CM scan ----------
print("\n== B. small CM discriminant scan ==")
print("testing 4p - t^2 = d * f^2 for every squarefree d <= 10^6")
LIM = 10**6
hits = []
for d in range(1, LIM):
    if F % d:
        continue
    q = F // d
    r = isqrt(q)
    if r * r == q:
        hits.append((d, r))
print(f"hits: {hits}")
check(not hits, "no d <= 10^6 represents |D| as d * square")
# Hence squarefree part s of |D| exceeds 10^6.  D = D_K f^2 has
# squarefree part = |D_K|, so |D_K| > 10^6.
bound = (LIM + 1) // 4
print(f"=> |D_K| > {LIM}; every non-scalar endomorphism has degree >= (|D_K|+1)/4 > {bound}")
print(f"   (if Z[pi] is maximal, as for a random curve: degree = (|D|+1)/4 = {(F+1)//4} ~ 2^{(F.bit_length()-2)})")

# ---------- C. rational 3-isogeny ----------
print("\n== C. the one rational 3-isogeny ==")
x = sp.symbols("x")
psi3 = sp.Poly(3 * x**4 + 6 * A * x**2 + 12 * B * x - A * A, x, modulus=P)
degs = sorted((f.degree(), m) for f, m in sp.factor_list(psi3, modulus=P)[1])
print(f"psi_3 factor degrees mod p: {degs}")
check(degs == [(1, 1), (3, 1)], "exactly one rational 3-isogeny (one linear factor)")
lin = [f for f, m in sp.factor_list(psi3, modulus=P)[1] if f.degree() == 1][0]
c1, c0 = lin.all_coeffs()          # c1*x + c0
x0 = (-c0 * pow(int(c1), -1, P)) % P
f0 = (x0**3 + A * x0 + B) % P
print(f"kernel x-coordinate x0 = {hex(x0)}")
print(f"f(x0) = x0^3 + a*x0 + b is a square? {pow(f0, (P - 1) // 2, P) == 1}")
check(pow(f0, (P - 1) // 2, P) == P - 1,
      "f(x0) is a non-residue -> kernel points live over F_{p^2}, no rational 3-torsion")

# explicit Velu 3-isogeny with kernel {O, (x0, +-y0)}; y0^2 = f(x0) not in F_p,
# but the map uses only x0 and y0^2, so it is F_p-rational.
tq = (6 * x0 * x0 + 2 * A) % P
uq = (4 * f0) % P
# pair-sum over {+P, -P}: T = 2tq, U = 2uq
# the verified pairing: T = tq, U = uq (per kernel point, not doubled)
T, U = tq, uq


def phi(Tc, Uc, Pt):
    if Pt is None:
        return None
    xp, yp = Pt
    deno = (xp - x0) % P
    if deno == 0:
        return None
    d2 = deno * deno % P
    inv = pow(deno, -1, P)
    return ((xp + Tc * inv + Uc * pow(d2, -1, P)) % P,
            yp * (1 - Tc * pow(d2, -1, P) - 2 * Uc * pow(inv, 3, P)) % P)


# the codomain (a', b') is *determined* by the images of two points; fitting it
# (rather than trusting a remembered Velu constant) also pins the convention.
q1, q2 = random_point(12345), random_point(67890)
I1, I2 = phi(T, U, q1), phi(T, U, q2)
a2 = (I1[1] ** 2 - I1[0] ** 3 - (I2[1] ** 2 - I2[0] ** 3)) * pow(I1[0] - I2[0], -1, P) % P
b2 = (I1[1] ** 2 - I1[0] ** 3 - a2 * I1[0]) % P
print(f"codomain E': y^2 = x^3 + a'x + b',  a' = {hex(a2)},  b' = {hex(b2)}")
cand = (A - 10 * (3 * x0 * x0 + A)) % P   # = a - 5*(6x0^2 + 2a)
print(f"a' == a - 10*(3x0^2 + a) = a - 5*(6x0^2 + 2a): {a2 == cand}")
check(a2 == cand, "the fitted codomain matches the standard 3-isogeny formula a' = a - 10(3x0^2+a)")


pts = [random_point(s) for s in (7, 99, 4242, 90210)]
ok_img = all((y * y - (x**3 + a2 * x + b2)) % P == 0 for x, y in (phi(T, U, q) for q in pts))
check(ok_img, "phi maps E(F_p) into E'(F_p) (4 random points)")
ok_hom = True
for i in range(len(pts)):
    for k in range(i + 1, len(pts)):
        L, R = phi(T, U, add(A, pts[i], pts[k])), add(a2, phi(T, U, pts[i]), phi(T, U, pts[k]))
        ok_hom = ok_hom and L == R
check(ok_hom, "phi is a group homomorphism on all tested pairs")
check(all(mul(a2, N, phi(T, U, q)) is None for q in pts), "[n] phi(Q) = O: E'(F_p) has order n, so phi is a bijection")
print("=> the DLP instance transfers verbatim: kP = Q  =>  k phi(P) = phi(Q)")

# ---------- D. generic-attack gates ----------
print("\n== D. generic-attack gates ==")
nprime = sp.isprime(N)
check(nprime, "n is prime (sympy isprime; also 64-round Miller-Rabin) -> Pohlig-Hellman closed")


def mr(n, k=64):
    import random
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for _ in range(k):
        v = pow(random.randrange(2, n - 1), d, n)
        if v in (1, n - 1):
            continue
        for _ in range(r - 1):
            v = v * v % n
            if v == n - 1:
                break
        else:
            return False
    return True


check(mr(N), "n passes 64-round Miller-Rabin")
pk, k = P % N, 1
while pk != 1 and k <= 20000:
    pk = pk * P % N
    k += 1
print(f"embedding degree: {'> 20000' if pk != 1 else k}")
check(pk != 1, "embedding degree > 20000 -> MOV / Frey-Ruck closed")

# ---------- E. p-specific structure ----------
print("\n== E. field-specific structure ==")


def v(q, e):
    k = 0
    while e % q == 0:
        e //= q
        k += 1
    return k


print(f"p mod 3 = {P % 3}, p mod 4 = {P % 4}, p mod 8 = {P % 8}")
print(f"v2(p+1) = {v(2, P + 1)}   (p + 1 = 2^96 * odd)")
print(f"v3(p-1) = {v(3, P - 1)},  v2(p-1) = {v(2, P - 1)}")
check(v(2, P + 1) == 96, "2^96 exactly divides p+1 (Solinas form)")
check((P + 1) >> 96 & 1 == 1, "cofactor (p+1)/2^96 is odd")
print("p = 2^256 - 2^224 + 2^192 + 2^96 - 1 (Solinas); every lead above is")
print("multiplication-count, so sparsity changes bit-cost constants only.")
print("\nALL CHECKS PASSED")
