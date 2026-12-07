# 3-torsion / 3-isogeny structure of prime-order curves.
#
# For each size, generate a prime-order curve E/F_p and record:
#   * gcd(3, r) and whether E(F_p)[3] is trivial;
#   * the factorization pattern of the 3-division polynomial over F_p
#     (the degrees of the fields containing the 3-torsion x-coordinates);
#   * how many rational 3-isogenies exist, and for each: the codomain order,
#     and a transfer check (phi(kP) = k phi(P)) for a random k.
#
# The claim under test: a 3-isogeny preserves the prime order r, so it cannot
# change the DLP group; and 3-descent is vacuous because 3 is invertible
# modulo r.

import random
random.seed(int(20261203))

def curve_with_prime_order(bits, want_isogeny=False, max_tries=200000):
    p = next_prime(2**(bits - 1) + 1)
    F = GF(p)
    tries = 0
    while tries < max_tries:
        tries += 1
        a = F.random_element(); b = F.random_element()
        if 4*a**3 + 27*b**2 == 0:
            continue
        E = EllipticCurve(F, [a, b])
        r = int(E.order())
        if not is_prime(r) or r == 3 or r == p:
            continue
        iso = E.isogenies_prime_degree(3)
        if want_isogeny and not iso:
            continue
        return E, r, iso
    return None, None, None

print("bits p a b r gcd3r psi3_degrees n_iso iso_orders transfer")
for bits in [8, 12, 16]:
    E, r, iso = curve_with_prime_order(bits, want_isogeny=True)
    if E is None:
        # No prime-order curve with a rational 3-isogeny found at this size;
        # fall back to any prime-order curve to report the torsion pattern.
        E, r, iso = curve_with_prime_order(bits, want_isogeny=False)
    p = int(E.base_field().order())
    assert gcd(3, r) == 1
    psi = E.division_polynomial(3)
    facs = psi.factor()
    degrees = sorted([f.degree() for f, _ in facs])
    # Direct check: no nonzero P in E(F_p) with 3P = O.
    no_rational_3torsion = True
    for _ in range(50):
        P = E.random_point()
        if P != E(0) and 3 * P == E(0):
            no_rational_3torsion = False
            break
    orders = []
    transfers = []
    k = random.randrange(1, r)
    P = E.random_point()
    while P.order() != r:
        P = E.random_point()
    Q = k * P
    for phi in iso:
        E2 = phi.codomain()
        r2 = int(E2.order())
        orders.append(r2)
        Q2 = phi(Q); P2 = phi(P)
        # phi is defined over F_p; check the codomain is over F_p and the
        # transferred instance has the same k.
        ok = (Q2 == k * P2) and (r2 == r)
        transfers.append(ok)
    print(bits, p, int(E.a4()), int(E.a6()), r, gcd(3, r),
          degrees, len(iso), orders, all(transfers) if transfers else "n/a",
          "no3tors" if no_rational_3torsion else "HAS3TORS")

# Also: the 3-division polynomial degree is 4 for every curve, so the
# x-coordinates of 3-torsion live in extensions of degree <= 4 (one per
# irreducible factor), and the points themselves in degree <= 8.
print("\nfield-degree summary:")
for bits in [8, 12, 16]:
    E, r, iso = curve_with_prime_order(bits, want_isogeny=False)
    facs = E.division_polynomial(3).factor()
    degrees = sorted([f.degree() for f, _ in facs])
    print(f"  b={bits}: psi3 factor degrees {degrees}, "
          f"max x-degree {max(degrees)}, max point-degree {2*max(degrees)}")
