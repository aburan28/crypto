# Möbius invariance of the Semaev S3 bidegree (numeric instances).
#
# S3(x1,x2,x3) = (x1x2 + x1x3 + x2x3 - a)^2
#                - 4 (x1x2x3 + b)(x1 + x2 + x3)
# is the degree-(2,2,2) summation correspondence on (P^1)^3, where P^1 is the
# x-line (the quotient E/±).  A coordinate change on the quotient is a Möbius
# transformation x = (p y + q)/(r y + s); it is an automorphism of (P^1)^3, so
# the saturated relation must still have degree 2 in each y.  This script
# clears denominators, factors, and identifies the transformed S3 in several
# numeric instances (general a, b and general Möbius parameters).

import random
import sympy as sp

random.seed(20261203)
y1, y2, y3 = sp.symbols('y1 y2 y3')

def S3(a, b):
    return ((y1*y2 + y1*y3 + y2*y3 - a)**2
            - 4*(y1*y2*y3 + b)*(y1 + y2 + y3))

def transformed(a, b, p, q, r, s):
    """Substitute x_i = (p y_i + q)/(r y_i + s), clear denominators."""
    expr = S3(a, b)
    den = 1
    for y in (y1, y2, y3):
        expr = expr.subs(y, (p*y + q)/(r*y + s))
        den *= (r*y + s)**2
    num = sp.expand(sp.numer(sp.together(expr * den)))
    return num

for trial in range(5):
    a = random.randint(1, 50)
    b = random.randint(1, 50)
    p, q, r, s = [random.randint(1, 9) for _ in range(4)]
    if r == 0:
        r = 1
    num = transformed(a, b, p, q, r, s)
    facs = sp.factor_list(num)[1]
    target = []
    for f, mult in facs:
        if (sp.degree(f, y1) == 2 and sp.degree(f, y2) == 2
                and sp.degree(f, y3) == 2):
            target.append((f, mult))
    print(f"trial {trial}: a={a} b={b} M=({p}y+{q})/({r}y+{s}) "
          f"factors={len(facs)} deg-(2,2,2)={len(target)}")
    assert len(target) == 1, "expected exactly one transformed S3 factor"
    f = target[0][0]
    print(f"    total degree {sp.Poly(f, y1, y2, y3).total_degree()} "
          f"(bidegree is what is invariant)")
print("OK: every Möbius change preserves the (2,2,2) per-variable degree")
print("Note: the total degree is coordinate-dependent (4 -> 6 after clearing")
print("denominators); the per-variable degree 2 is the invariant and the one")
print("that forces a product of two b-bit values.")
