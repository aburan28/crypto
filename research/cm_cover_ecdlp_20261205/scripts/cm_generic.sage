"""CM endomorphisms act as scalars on E(F_p): numerical check on a j=0 curve."""
from sage.all import GF, EllipticCurve, ZZ, primitive_root, discrete_log

p = 10069  # p = 1 mod 3
assert p % 3 == 1 and ZZ(p).is_prime()
F = GF(p)
zeta = F.multiplicative_generator() ** ((p - 1) // 3)
assert zeta ** 3 == 1 and zeta != 1

# find b with prime order
for b in range(1, 200):
    E = EllipticCurve(GF(p), [0, b])
    n = ZZ(E.order())
    if n.is_prime():
        break
print("p", p, "b", b, "n", n)

def phi(P):
    if P.is_zero():
        return P
    return E((zeta * P[0], P[1]))

lam = []
for k in range(5):
    P = E.random_point()
    Q = phi(P)
    l = discrete_log(Q, P, operation='+')
    lam.append(l)
    print("point", k, "lambda", l, "check", l * P == Q)
print("all lambda equal:", len(set(lam)) == 1, "lambda^2+lambda+1 mod n:", (lam[0]**2 + lam[0] + 1) % n)
