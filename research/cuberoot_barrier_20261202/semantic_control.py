# Semantic control for the two disputed width gadgets.
#
# 1. The `s4_rel` gadget used the closed form
#       (e3 + a*e1)^2 = 4*(e4 + b)*(e2 + a)
#    This is NOT the Semaev S4.  The true S4 is the resultant of
#       S3(x1,x2,t) and S3(x3,x4,t)
#    (or, equivalently, vanishes exactly on the signed sums
#     +-P1 +- P2 +- P3 +- P4 = O).
#
# 2. The `rel_collinear` gadget used det[[x_i,y_i,1]] = 0, which is only the
#    collinearity condition for three distinct points; it does not handle
#    P1 = P2 (tangent) or P3 = -P1 cases.  The group-law relation needs the
#    exceptional cases.

p = 2147483647
a = 847514846
b = 2087444724


def on_curve(P):
    x, y = P
    return (y * y - (x * x * x + a * x + b)) % p == 0


def add(P, Q):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if P == Q:
        m = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        m = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (m * m - x1 - x2) % p
    y3 = (m * (x1 - x3) - y1) % p
    return (x3, y3)


def s3(x1, x2, x3):
    return ((x1 * x2 + x1 * x3 + x2 * x3 - a) ** 2
            - 4 * (x1 * x2 * x3 + b) * (x1 + x2 + x3)) % p


P = (0, 1838103288)
Q = (1, 749117756)
U = (2, 2095824861)
V = (431228545, 44974443)
xs = [P[0], Q[0], U[0], V[0]]

print("curve checks:", [on_curve(X) for X in (P, Q, U, V)])
print("P+Q+U =", add(add(P, Q), U), " -V =", (V[0], (-V[1]) % p))
print("P+Q+U+V is O:", add(add(add(P, Q), U), V) is None)

e1 = sum(xs) % p
e2 = sum(xs[i] * xs[j] for i in range(4) for j in range(i + 1, 4)) % p
e3 = sum(xs[i] * xs[j] * xs[k]
         for i in range(4) for j in range(i + 1, 4) for k in range(j + 1, 4)) % p
e4 = (xs[0] * xs[1] * xs[2] * xs[3]) % p

lhs = (e3 + a * e1) ** 2 % p
rhs = 4 * (e4 + b) * (e2 + a) % p
print("e3-formula residual:", (lhs - rhs) % p, "(must be 0 for a correct S4)")

# The correct chained construction: t = x(P1+P2), check both S3's.
t = add(P, Q)[0]
print("chained S3(x1,x2,t) =", s3(xs[0], xs[1], t),
      " S3(x3,x4,t) =", s3(xs[2], xs[3], t),
      "(both must be 0)")

# Collinearity counterexample: P1 = P2 = G, P3 = -G.  The determinant is
# zero (all abscissae coincide in the reviewer's instance after choosing a
# repeated point), but P1+P2+P3 = G != O.
G = (625037715, 2100627251)
P1 = P2 = G
P3 = (G[0], (-G[1]) % p)
det = (P1[0] * (P2[1] - P3[1]) - P1[1] * (P2[0] - P3[0])
       + (P2[0] * P3[1] - P2[1] * P3[0])) % p
print("collinear det =", det, " P1+P2+P3 =", add(add(P1, P2), P3),
      " is O:", add(add(P1, P2), P3) is None)
print("on curve:", on_curve(P1), on_curve(P3))
