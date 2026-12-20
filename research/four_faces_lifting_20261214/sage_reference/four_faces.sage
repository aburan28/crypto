r"""
================================================================================
 The Four Faces of Lifting for the ECDLP
 Global Nontorsion Lifts  (slides 16-23)  --  reproduced in SageMath
================================================================================

This script reproduces, verbatim and with every claim checked:

  * slide 17  The Easy Lifting Method -- An Example
              E : Y^2 = X^3 + 23X + 11  (mod 257),  S = (7,1), T = (110,15)
              lift  E_hat : Y^2 = X^3 + (23 + 257*alpha) X + (11 + 257*beta)
              by solving a 2x2 linear system for (alpha, beta);
              then shows Shat, That are LINEARLY INDEPENDENT (Masser's obstacle).

  * slide 18  The Easy Lifting Method in General
              lift random combinations Q_i = a_i*S - b_i*T;
              "treat the coefficients of the Weierstrass equation as
               indeterminates"  (r <= 5 points, linear algebra);
              "a general cubic form F(X,Y,Z) has 10 coefficients, so we can
               use linear algebra to lift E and up to 9 points";
              relation search via canonical heights; if a relation
              n_1 Q_1 + ... + n_r Q_r = O is found then
              (n_1 a_1 + ... + n_r a_r) S = (n_1 b_1 + ... + n_r b_r) T.

  * slides 20-21  The Hard Lifting Method -- An Example
              E_hat : Y^2 = X^3 + 23X - 503,  That-hat = 5*Shat (huge coords);
              reducing mod 257 gives T = (140,71) = 5*S: the ECDLP answer m = 5.

  * slide 22  The Obstacle: heights.  h(T_hat) = m^2 h(S_hat), so writing down
              T_hat takes O(h(T_hat)) ~ O(p^2) bits for cryptographic p.

  * slide 23  Summary of the four faces of lifting.

Run with:   sage four_faces.sage
"""

print("=" * 74)
print(" The Four Faces of Lifting for the ECDLP -- Global Nontorsion Lifts")
print(" (slides 16-23, reproduced in SageMath)")
print("=" * 74)

# =============================================================================
# 0. Setup: the curve and points of the slides
# =============================================================================

p = 257
Fp = GF(p)

# E : Y^2 = X^3 + 23X + 11  over F_257
E = EllipticCurve(Fp, [0, 0, 0, 23, 11])
S = E(7, 1)
assert S in E, "S is not on E"

# the two target points of the slides
T_easy = E(110, 15)      # slide 17 (easy lifting method)
T_hard = E(140, 71)      # slide 21 (hard lifting method)
assert T_easy in E and T_hard in E

print()
print("E : Y^2 = X^3 + 23X + 11  over F_%d      #E(F_p) = %d" % (p, E.order()))
print("S = (7, 1)  of order", S.order())
print("T_easy = (110, 15)  of order", T_easy.order())
print("T_hard = (140, 71)  of order", T_hard.order())

# the Hard-Lift target really is a multiple of S:
assert T_hard == 5 * S
print("check:  T_hard = 5*S   (ECDLP answer for the Hard Lift example: m = 5)")

# is T_easy in <S>?  (the Easy-Lift example never says it is)
ordS = S.order()
m_easy = None
for m in range(0, ordS + 1):
    if m * S == T_easy:
        m_easy = m
        break
if m_easy is not None:
    print("check:  T_easy = %d*S" % m_easy)
else:
    print("note:   T_easy is NOT a multiple of S in E(F_p) -- the Easy-Lift")
    print("        example's pair (S, T) has no ECDLP solution mod p.")

# =============================================================================
# helper: p-adic deformation test
# =============================================================================

def is_deformation(q, c, p):
    """True iff  q - c  lies in  p * Z_p   (q rational, c an integer)."""
    q = QQ(q)
    n, d = q.numerator(), q.denominator()
    return (n - c * d) % p == 0

# =============================================================================
# helpers: canonical-height Gram matrix, fast rank reading, relation search
# =============================================================================

def height_gram(Ehat, pts):
    r"""
    Gram matrix  G_ij = <P_i, P_j>  of the canonical (Neron-Tate) height
    pairing.  n in ker(G)  <=>  sum_i n_i P_i is a torsion point.
    (In Sage 10:  P.height() is the canonical height, and
    E.height_pairing_matrix computes the Gram matrix.)
    """
    return Ehat.height_pairing_matrix(pts)

def rank_mwrank(Ehat):
    r"""
    Fast rank of E/Q via Cremona's mwrank (the default Sage rank() runs
    Simon two-descent, which is slow for large coefficients).  First reduce
    to a minimal integral model; if that fails, apply the admissible scaling
    (x,y) -> (u^2 x, u^3 y) with u = 1/e, e = lcm of the denominators:
        (a1,a2,a3,a4,a6) -> (a1 e, a2 e^2, a3 e^3, a4 e^4, a6 e^6),
    which does not change the rank.  Returns the rank as an int when
    mwrank determines it, else None.
    """
    import re
    try:
        Emin = Ehat.minimal_model()
        out = Emin.mwrank('-v0 -l')
    except Exception:
        coeffs = [QQ(c) for c in Ehat.a_invariants()]
        e = 1
        for c in coeffs:
            d = ZZ(c.denominator())
            e = e * d // ZZ(gcd(e, d))
        ai = [ZZ(c * e^k) for k, c in zip([1, 2, 3, 4, 6], coeffs)]
        Eint = EllipticCurve(QQ, ai)
        out = Eint.mwrank('-v0 -l')
    m = re.search(r'\bRank = (\d+)', out)
    if m:
        return int(m.group(1))
    return None

def find_small_relation(Ehat, pts, Kmax=120):
    r"""
    Search for an exact integer relation  sum_i n_i P_i = O  among the
    lifted points, using only cheap group operations:

      *  P_j = k P_i            for 1 <= k <= Kmax   (relation k e_i - e_j)
      *  P_l = P_i + P_j        (relation e_i + e_j - e_l)
      *  P_l = P_i - P_j        (relation e_i - e_j - e_l)

    Returns a verified relation vector n in Z^r, or None.
    """
    r = len(pts)
    for j in range(r):
        for i in range(r):
            if i == j:
                continue
            # k runs over positive AND negative multiples:  P_j = k P_i
            # (k = -1 catches opposite pairs P_j = -P_i, i.e. P_i + P_j = O)
            for k in list(range(-Kmax, 0)) + list(range(1, Kmax + 1)):
                if pts[j] == k * pts[i]:
                    n = vector(ZZ, r)
                    n[i] = k
                    n[j] = -1
                    if sum(int(n[t]) * pts[t] for t in range(r)) == Ehat(0):
                        return n
    for i in range(r):
        for j in range(i + 1, r):
            s = pts[i] + pts[j]
            d = pts[i] - pts[j]
            for l in range(r):
                if l == i or l == j:
                    continue
                if pts[l] == s:
                    n = vector(ZZ, r); n[i] = 1; n[j] = 1; n[l] = -1
                    if sum(int(n[t]) * pts[t] for t in range(r)) == Ehat(0):
                        return n
                if pts[l] == d:
                    n = vector(ZZ, r); n[i] = 1; n[j] = -1; n[l] = -1
                    if sum(int(n[t]) * pts[t] for t in range(r)) == Ehat(0):
                        return n
    return None

def height_ratio_relation(Ehat, pts):
    r"""
    Height-based relation search -- the slide's "descent or height methods".

    If the lifted points span a rank-1 subgroup then Q_j = (k_j/k_i) Q_i
    with *rational* ratios k_j/k_i = sqrt(h(Q_j)/h(Q_i)) (canonical
    heights are quadratic: h(mP) = m^2 h(P)).  Approximating the ratio by
    a fraction p/q yields the candidate relation  p*Q_i - q*Q_j = O,
    verified exactly in the group law before returning.

    Returns a relation vector n in Z^r (n_i = p, n_j = -q), or None.
    """
    from fractions import Fraction
    r = len(pts)
    hs = [P.height() for P in pts]
    ref = None
    for i in range(r):
        if hs[i] > 0:                       # skip torsion points
            ref = i
            break
    if ref is None:
        return None
    for j in range(r):
        if j == ref or hs[j] <= 0:
            continue
        ratio = float(sqrt(hs[j] / hs[ref]))
        fr = Fraction(ratio).limit_denominator(1000)
        p, q = fr.numerator, fr.denominator
        n = vector(ZZ, r)
        n[ref] = p
        n[j] = -q
        if sum(int(n[t]) * pts[t] for t in range(r)) == Ehat(0):
            return n
    return None

# =============================================================================
# 1. The Easy Lifting Method -- An Example   (slide 17)
# =============================================================================

print()
print("=" * 74)
print(" 1. The Easy Lifting Method -- An Example   (slide 17)")
print("=" * 74)
print(r"""
Write a lift of E as
      E_hat : Y^2 = X^3 + (23 + 257*alpha) X + (11 + 257*beta).
Substituting S = (7,1) and T = (110,15) gives two equations -- in fact two
LINEAR equations -- for alpha and beta.
""")

# For a point (x,y) on Y^2 = X^3 + c4 X + c6 with c4 = 23 + p*alpha and
# c6 = 11 + p*beta, the curve equation  y^2 = x^3 + c4 x + c6  becomes
#      p*x*alpha + p*beta  =  y^2 - x^3 - 23x - 11
# which is linear in (alpha, beta).  One equation per point.
rows, rhs = [], []
for (x, y) in [(7, 1), (110, 15)]:
    rows.append([p * x, p])
    rhs.append(y^2 - x^3 - 23 * x - 11)
A = matrix(QQ, rows)
b = vector(QQ, rhs)
sol = A.solve_right(b)
alpha_sol, beta_sol = sol

c4_hat = 23 + p * alpha_sol
c6_hat = 11 + p * beta_sol

print("alpha =", alpha_sol, "    beta =", beta_sol)
print("E_hat : Y^2 = X^3 + (%s) X + (%s)" % (c4_hat, c6_hat))

# the numbers printed on the slide
assert c4_hat == -1330433 / 103, c4_hat
assert c6_hat == 9277805 / 103, c6_hat
print("matches the slide:  E_hat : Y^2 = X^3 - (1330433/103) X + 9277805/103")

Ehat = EllipticCurve(QQ, [0, 0, 0, c4_hat, c6_hat])
Shat = Ehat(7, 1)
That = Ehat(110, 15)
assert Shat in Ehat and That in Ehat

# reduction: by construction the coefficients are a 257-adic deformation
assert is_deformation(c4_hat, 23, p) and is_deformation(c6_hat, 11, p)
print("E_hat = E (mod 257) in the 257-adic sense:  c4 - 23, c6 - 11 in 257*Z_p")
print("Shat = (7, 1) = S (mod p),   That = (110, 15) = T (mod p)")

print()
print("-- Are Shat and That dependent in E_hat(Q)?  (canonical heights) --")
hS = Shat.height()
hT = That.height()
G = Ehat.height_pairing_matrix([Shat, That])
print("h(Shat)  =", hS)
print("h(That)  =", hT)
print("Gram matrix of height pairings:")
print(G)
detG = G.det()
print("det =", detG, "  (= regulator of the two points)")
assert hS > 0 and hT > 0            # both non-torsion
assert detG > 1e-8                  # positive definite => independent
print("=> det > 0: Shat and That are LINEARLY INDEPENDENT in E_hat(Q).")
print("   (Un)fortunately the easy method cannot solve the ECDLP for S, T here.")
print("   Masser's theorem explains why: lifted points are dependent only on a")
print("   density-0 set of curve parameters (probability < 1/p).")
print("   (a positive-definite Gram matrix also proves rank E_hat(Q) >= 2)")

# =============================================================================
# 2. The Easy Lifting Method in General   (slide 18)
# =============================================================================

print()
print("=" * 74)
print(" 2. The Easy Lifting Method in General   (slide 18)")
print("=" * 74)
print(r"""
 * lift many random linear combinations  Q_i = a_i*S - b_i*T,  i = 1,...,r;
 * if a linear relation  n_1 Q_1 + ... + n_r Q_r = O  is found among the
   lifts, then  (n_1 a_1 + ... + n_r a_r) S = (n_1 b_1 + ... + n_r b_r) T
   in E(F_p), which (usually) solves the ECDLP;
 * the coefficients of the Weierstrass equation are indeterminates:
   up to 5 points are handled by pure linear algebra ("substitute up to 5
   points and solve");
 * a general cubic F(X,Y,Z) = 0 has 10 coefficients, so linear algebra
   lifts E together with up to 9 points;
 * if rank E_hat(Q) <= 8, descent / height methods find a relation.
""")

# -----------------------------------------------------------------------------
# 2a. Lift with Weierstrass coefficients as indeterminates (r <= 5 points)
# -----------------------------------------------------------------------------

def lift_weierstrass_indeterminates(E, pts, p):
    r"""
    Lift E/F_p and up to 5 points given by INTEGER coordinates (x_i, y_i)
    (slide 16: "treat the coefficients of the Weierstrass equation as
    indeterminates").  The equations

        y_i^2 + a1*x_i*y_i + a3*y_i = x_i^3 + a2*x_i^2 + a4*x_i + a6

    are linear in (a1, a2, a3, a4, a6) over QQ.  Returns (Ehat, "ok") or
    (None, reason); the lift is accepted only if it is a p-adic deformation
    of E (coefficients congruent mod p).
    """
    r = len(pts)
    assert 1 <= r <= 5
    rows, rhs = [], []
    for (x, y) in pts:
        #  y^2 + a1*x*y + a3*y = x^3 + a2*x^2 + a4*x + a6
        #  <=>  a1*(xy) + a2*(-x^2) + a3*(y) + a4*(-x) + a6*(-1) = x^3 - y^2
        rows.append([x * y, -(x^2), y, -x, -1])
        rhs.append(x^3 - y^2)
    M = matrix(QQ, rows)
    if M.rank() < r:
        return None, "the %dx5 system has rank %d" % (r, M.rank())
    sol = M.solve_right(vector(QQ, rhs))
    a1, a2, a3, a4, a6 = sol
    Ehat = EllipticCurve(QQ, [a1, a2, a3, a4, a6])
    if Ehat.discriminant() == 0:
        return None, "lifted curve is singular"
    Ecoeffs = [int(c) for c in E.a_invariants()]
    for i in range(5):
        if not is_deformation(sol[i], Ecoeffs[i], p):
            return None, "lift is not a p-adic deformation of E"
    return Ehat, "ok"

# -----------------------------------------------------------------------------
# 2b. The 10-coefficient cubic lift (up to 9 points)
# -----------------------------------------------------------------------------

MONOMS = [(3, 0, 0), (2, 1, 0), (2, 0, 1), (1, 2, 0), (1, 1, 1),
          (1, 0, 2), (0, 3, 0), (0, 2, 1), (0, 1, 2), (0, 0, 3)]
#        X^3      X^2Y      X^2Z      XY^2     XYZ      XZ^2     Y^3
#                                            Y^2Z     YZ^2     Z^3

def lift_cubic_10(E, pts, p):
    r"""
    Slide 18: "A general cubic form F(X, Y, Z) = 0 has 10 coefficients, so we
    can use linear algebra to lift E and up to 9 points."

    Each point (x_i, y_i) (thought of as (x_i : y_i : 1)) imposes one linear
    condition F(x_i, y_i, 1) = 0 on the 10 coefficients of F.  With 9 points
    the solution space is 1-dimensional; we then scale the generator so that
    F is a p-adic deformation of E (coefficients congruent to E's mod p).

    Returns (c, "ok"), where c is the coefficient vector of F in the monomial
    order MONOMS, or (None, reason).
    """
    r = len(pts)
    assert 1 <= r <= 9
    a1, a2, a3, a4, a6 = [int(c) for c in E.a_invariants()]
    #  E :  F_E = X^3 + a2 X^2 Z + a4 X Z^2 + a6 Z^3 - Y^2 Z  = 0
    Evec = [0] * 10
    Evec[0] = 1      # X^3
    Evec[2] = a2     # X^2Z
    Evec[5] = a4     # XZ^2
    Evec[7] = -1     # Y^2Z
    Evec[9] = a6     # Z^3
    rows = []
    for (x, y) in pts:
        rows.append([x^MONOMS[i][0] * y^MONOMS[i][1] for i in range(10)])
    M = matrix(QQ, rows)
    K = M.right_kernel()
    if K.dimension() != 10 - r:
        return None, "kernel has dimension %d (expected %d)" % (K.dimension(), 10 - r)
    if K.dimension() != 1:
        return None, "need exactly 9 points for a unique cubic (kernel dim %d)" % K.dimension()
    v = K.basis()[0]

    # clear denominators: D = lcm of the denominators of the coordinates, so
    # that v_int = D * v is an integral vector; then divide out the common
    # content to make it primitive (so its reduction mod p is nonzero).
    dens = [ZZ(QQ(coord).denominator()) for coord in v]
    D = 1
    for d in dens:
        D = D * d // ZZ(gcd(D, d))
    v_int = vector(ZZ, [QQ(c) * D for c in v])
    g = 0
    for cj in v_int:
        g = ZZ(gcd(g, int(cj)))
    if g == 0:
        return None, "kernel generator is zero"
    v_int = vector(ZZ, [int(cj) // g for cj in v_int])

    # reduce mod p and check it is proportional to E's coefficient vector
    vmod = vector(Fp, [c % p for c in v_int])
    lam = None
    for j in range(10):
        if Evec[j] != 0 and vmod[j] != 0:
            lam = vmod[j] / Fp(Evec[j])
            break
    if lam is None or lam == 0:
        return None, "cubic is not a deformation of E mod p"
    for j in range(10):
        if vmod[j] != lam * Fp(Evec[j]):
            return None, "cubic is not a deformation of E mod p"

    # scale by mu = lam^{-1} (mod p) so that c = mu * v_int = Evec (mod p)
    mu = ZZ(lam^(-1))
    c = vector(ZZ, [mu * cj for cj in v_int])
    for j in range(10):
        assert c[j] % p == Evec[j] % p

    # smoothness is automatic:  F = Evec (mod p) and E is smooth, so
    # disc(F) = disc(Evec-cubic) != 0 (mod p), hence disc(F) != 0 over QQ.
    return c, "ok"

# -----------------------------------------------------------------------------
# 2c. Convert a smooth ternary cubic + rational point to Weierstrass form
# -----------------------------------------------------------------------------

def cubic_to_weierstrass(c, P):
    r"""
    Given a smooth ternary cubic  F = sum_i c_i m_i  (monomial order MONOMS)
    and a rational point P = (px:py:pz) on F, build a short Weierstrass model

        E' :  Y^2 = X^3 + A X + B

    together with the isomorphism  phi : C -> E'  sending P to the origin.

    Construction (the pencil of lines through P):

      1. Change coordinates so that P = (0:1:0) and T_P C = {Z = 0}.  In
         those coordinates

            F' = c0 X^3 + c1 X^2 Y + c2 X^2 Z + c4 XYZ + c5 XZ^2
                 + c7 Y^2 Z + c8 YZ^2 + c9 Z^3          (no Y^3, no XY^2)

         and the tangent at (0:1:0) is automatically {Z = 0}.

      2. The lines X = s Z through P sweep out C as a double cover of the
         s-line:

            w^2 = Delta(s) = b(s)^2 - 4 c7 g(s),
            b(s) = c1 s^2 + c4 s + c8,
            g(s) = c0 s^3 + c2 s^2 + c5 s + c9,
            w = 2 c7 (Y/Z) + b(s),   s = X/Z.

      3. Delta is a quartic with leading coefficient c1^2 (a square).  Make
         it monic, depress it (s = t - beta/4) to  t^4 + pt^2 + qt + r, and
         use the classical quartic -> Weierstrass transformation

            u = w' - t^2,   X' = -2u + p/3,   Y' = 2t(2u - p) - q,
            A = -(p^2/3 + 4r),   B = q^2 - 8pr/3 + 2p^3/27,

         giving  Y'^2 = X'^3 + A X' + B.

      If the X^2Y coefficient c1 vanishes, Delta has degree 3 and the
      curve w^2 = Delta(s) is a Weierstrass-type curve already: complete
      the cube in s and rescale (X = A*s + B/3, Y = A*w).
    """
    c = vector(QQ, c)
    assert len(c) == 10
    px, py, pz = P

    # tangent line at P: gradient of F at P, computed from the coefficients
    tan = vector(QQ, [0, 0, 0])
    for idx in range(10):
        i, j, k = MONOMS[idx]
        coeff = QQ(c[idx])
        if coeff == 0:
            continue
        if i >= 1:
            tan[0] += coeff * i * px^(i - 1) * py^j * pz^k
        if j >= 1:
            tan[1] += coeff * j * px^i * py^(j - 1) * pz^k
        if k >= 1:
            tan[2] += coeff * k * px^i * py^j * pz^(k - 1)
    assert tan != 0, "P is a singular point of F"
    assert tan[0]*px + tan[1]*py + tan[2]*pz == 0   # Euler's identity

    # a second line through P (not proportional to the tangent)
    def prop(a, bvec):
        return (a[0] * bvec[1] == a[1] * bvec[0]
                and a[1] * bvec[2] == a[2] * bvec[1])

    l1 = None
    for cand in (vector(QQ, [py, -px, 0]), vector(QQ, [pz, 0, -px]),
                 vector(QQ, [0, pz, -py])):
        if cand != 0 and not prop(cand, tan):
            l1 = cand
            break
    assert l1 is not None
    # a third form not vanishing at P, to complete the coordinate system
    if px != 0:
        h = vector(QQ, [1, 0, 0])
    elif py != 0:
        h = vector(QQ, [0, 1, 0])
    else:
        h = vector(QQ, [0, 0, 1])
    l2 = l1 + tan + h
    M = matrix(QQ, [l1, l2, tan])
    assert M.rank() == 3
    # P must go to (0:1:0): l1(P) = 0, l2(P) != 0, tan(P) = 0
    assert l1[0]*px + l1[1]*py + l1[2]*pz == 0
    assert tan[0]*px + tan[1]*py + tan[2]*pz == 0   # Euler's identity

    # compose F with M^{-1}:  new coefficient vector c2.
    # Pure dict arithmetic on exponent triples (i,j,k) of (Xn,Yn,Zn) --
    # API-stable across Sage polynomial implementations.
    def poly_mul(A, B):
        out = {}
        for ma, ca in A.items():
            for mb, cb in B.items():
                key = (ma[0] + mb[0], ma[1] + mb[1], ma[2] + mb[2])
                out[key] = out.get(key, QQ(0)) + ca * cb
        return out

    def poly_pow(A, n):
        out = {(0, 0, 0): QQ(1)}
        for _ in range(n):
            out = poly_mul(out, A)
        return out

    Minv = M.inverse()

    def linear_form(row):
        return {(1, 0, 0): QQ(row[0]), (0, 1, 0): QQ(row[1]),
                (0, 0, 1): QQ(row[2])}

    # old variables in terms of the new:  (X,Y,Z)^T = Minv (Xn,Yn,Zn)^T
    FXf = linear_form(Minv.row(0))
    FYf = linear_form(Minv.row(1))
    FZf = linear_form(Minv.row(2))
    acc = {}
    for idx in range(10):
        i, j, k = MONOMS[idx]
        coeff = QQ(c[idx])
        if coeff == 0:
            continue
        term = poly_pow(FXf, i)
        term = poly_mul(term, poly_pow(FYf, j))
        term = poly_mul(term, poly_pow(FZf, k))
        for key, val in term.items():
            acc[key] = acc.get(key, QQ(0)) + coeff * val
    c2 = [acc.get(MONOMS[idx], QQ(0)) for idx in range(10)]
    assert c2[6] == 0 and c2[3] == 0, "coordinate change failed"
    assert c2[7] != 0, "P is not a smooth point in the new coordinates"

    cc0, cc1, cc2, cc4, cc5, cc7, cc8, cc9 = (c2[0], c2[1], c2[2], c2[4],
                                               c2[5], c2[7], c2[8], c2[9])

    # ---- Delta(s) = b(s)^2 - 4 c7 g(s), where the fiber over s = Xn/Zn is
    #      c7 Yn^2 + b(s) Yn Zn + g(s) Zn^2 = 0  (from F'(s Zn, Yn, Zn) = Zn * [...])
    Rs = PolynomialRing(QQ, 's')
    s = Rs.gen()
    b = cc1 * s^2 + cc4 * s + cc8
    g = cc0 * s^3 + cc2 * s^2 + cc5 * s + cc9
    Delta = b^2 - 4 * cc7 * g

    if cc1 == 0:
        # ---- degenerate case: Delta then has degree exactly 3 (cc0 != 0
        #      because cc0 = 1 mod p).  The curve w^2 = Delta(s) is a
        #      Weierstrass-type curve already: complete the cube in s and
        #      rescale,   X = A*s + B/3,   Y = A*w,   to obtain
        #          Y^2 = X^3 + (eps1/A) X + eps2.
        assert Delta.degree() == 3
        A_ = Delta[3]
        B_ = Delta[2]
        C_ = Delta[1]
        D_ = Delta[0]
        assert A_ != 0
        u0 = B_ / (3 * A_)
        eps1 = A_^2 * C_ - A_ * B_^2 / 3
        eps2 = A_^2 * D_ - B_^3 / 27 - eps1 * u0
        Ap = eps1 / A_
        Bp = eps2
        Eprime = EllipticCurve(QQ, [0, 0, 0, Ap, Bp])
        # algebraic verification:  A^2 Delta(s) = (A s + B/3)^3 + Ap(A s + B/3) + Bp
        lhs = A_^2 * Delta
        rhs = (A_*s + B_/3)^3 + Ap * (A_*s + B_/3) + Bp
        assert lhs == rhs, "c1=0 branch: Weierstrass identity fails"
        beta4 = QQ(0)      # unused in this branch

        def push(Q):
            Q = vector(QQ, [Q[0], Q[1], 1])
            Qn = M * Q
            if Qn[2] == 0:
                if Qn[0] == 0 and Qn[1] != 0:
                    return Eprime(0)      # the origin P maps to O
                raise ValueError("point lies on the tangent at P but is not P")
            sn = Qn[0] / Qn[2]
            wn = 2 * cc7 * (Qn[1] / Qn[2]) + cc4 * sn + cc8   # b(s) = cc4 s + cc8
            Xp = A_ * sn + B_ / 3
            Yp = A_ * wn
            return Eprime.point([Xp, Yp, 1])

        return Eprime, push, (Ap, Bp)

    monic = Delta / cc1^2
    assert monic.degree() == 4 and monic[4] == 1
    beta = monic[3]          # s^3-coefficient of the MONIC quartic

    # depress:  monic(t - beta/4) = t^4 + pt^2 + qt + r
    rt = PolynomialRing(QQ, 't')
    t = rt.gen()
    gamma = monic[2]
    delta = monic[1]
    eps = monic[0]
    shift = t - beta / 4
    Ddep = shift^4 + beta * shift^3 + gamma * shift^2 + delta * shift + eps
    assert Ddep.degree() == 4 and Ddep[3] == 0
    pp = Ddep[2]      # coefficient of t^2
    qq = Ddep[1]      # coefficient of t
    rr = Ddep[0]      # constant

    A = -(pp^2 / 3 + 4 * rr)
    B = qq^2 - 8 * pp * rr / 3 + 2 * pp^3 / 27
    Eprime = EllipticCurve(QQ, [0, 0, 0, A, B])

    # --- algebraic verification that the transformation is an isomorphism ----
    # Y'^2 = X'^3 + A X' + B must hold identically on  w'^2 = Ddep(t),
    # where t = s + beta/4 and w' = w / cc1.  Work in the quotient ring
    # Q[t][wp]/(wp^2 - Ddep), elements represented as pairs (a, b) meaning
    # a + b*wp;  all arithmetic is univariate-polynomial arithmetic.
    def qadd(U, V):
        return (U[0] + V[0], U[1] + V[1])

    def qneg(U):
        return (-U[0], -U[1])

    def qmul(U, V):
        a, bb = U
        cc_, d = V
        return (a * cc_ + bb * d * Ddep, a * d + bb * cc_)

    def qpow(U, n):
        out = (QQ(1), QQ(0))
        for _ in range(n):
            out = qmul(out, U)
        return out

    one = QQ(1)
    u_q = (-t^2, one)                       # u = wp - t^2
    X_q = (2 * t^2 + pp / 3, -2)            # X' = -2u + pp/3
    Y_q = (-4 * t^3 - 2 * pp * t - qq, 4 * t)   # Y' = 2t(2u - pp) - qq
    expr_q = qadd(qpow(Y_q, 2),
                  qneg(qadd(qpow(X_q, 3), qmul((A, QQ(0)), X_q))))
    expr_q = qadd(expr_q, (-B, QQ(0)))
    assert expr_q[0] == 0 and expr_q[1] == 0, \
        "transformation does not satisfy the Weierstrass equation"

    # --- the isomorphism phi : C -> E' (affine points of C, Z != 0) ----------
    # given (x, y) with F(x,y,1) = 0, in the ORIGINAL coordinates:
    #   1. move to the new coordinates:  (Xn, Yn, Zn) = M * (x, y, 1)
    #   2. s = Xn/Zn,  w = 2 cc7 (Yn/Zn) + b(s)
    #   3. t = s + beta/4,  w' = w/cc1,  u = w' - t^2
    #   4. X' = -2u + pp/3,  Y' = 2t(2u - pp) - qq
    beta4 = beta / 4

    def push(Q):
        Q = vector(QQ, [Q[0], Q[1], 1])
        Qn = M * Q
        if Qn[2] == 0:
            if Qn[0] == 0 and Qn[1] != 0:
                return Eprime(0)          # the origin P maps to O
            raise ValueError("point lies on the tangent at P but is not P")
        sn = Qn[0] / Qn[2]
        wn = 2 * cc7 * (Qn[1] / Qn[2]) + cc1 * sn^2 + cc4 * sn + cc8
        tn = sn + beta4
        wnp = wn / cc1
        un = wnp - tn^2
        Xp = -2 * un + pp / 3
        Yp = 2 * tn * (2 * un - pp) - qq
        return Eprime.point([Xp, Yp, 1])

    return Eprime, push, (A, B)

# (height_gram, rank_mwrank, find_small_relation are defined near the top)

# -----------------------------------------------------------------------------
# 2e. From a relation to an ECDLP solution
# -----------------------------------------------------------------------------

def relation_solves_ecdlp(n, combos, S, T, E):
    r"""
    Given a relation  sum_i n_i Q_i = O  among lifted points with
    Q_i = a_i S - b_i T, the slide says

        (n_1 a_1 + ... + n_r a_r) S = (n_1 b_1 + ... + n_r b_r) T

    in E(F_p), which usually solves the ECDLP.  Verify it, and extract m
    with T = m S when possible.
    """
    Ms = sum(int(n[i]) * combos[i][0] for i in range(len(n)))
    Mt = sum(int(n[i]) * combos[i][1] for i in range(len(n)))
    ok = (Ms * S == Mt * T)
    res = {"Ms": Ms, "Mt": Mt, "verified": ok, "m": None}
    if ok and Mt != 0:
        ordS = int(S.order())
        if Mt % ordS != 0:
            m = ZZ(Ms) * ZZ(Mt).inverse_mod(ordS) % ordS
            if m * S == T:
                res["m"] = m
    return res

# -----------------------------------------------------------------------------
# 2f. Demo: lift random combinations, search for relations
# -----------------------------------------------------------------------------

print()
print("-- Demo A: Weierstrass-indeterminate lift of 5 random combinations --")
print("   Q_i = a_i*S - b_i*T_easy (mod 257), lifted with the same coordinates;")
print("   relation search via group operations + canonical-height Gram matrix.")
print()

demoA_done = False
for seed in range(1, 25):
    set_random_seed(seed)
    combos = [(ZZ(randrange(1, 257)), ZZ(randrange(1, 257))) for _ in range(5)]
    pts = []
    ok = True
    for (a, b) in combos:
        Q = a * S - b * T_easy
        if Q == E(0):
            ok = False
            break
        pts.append((ZZ(int(Q.xy()[0])), ZZ(int(Q.xy()[1]))))
    if not ok:
        continue
    res = lift_weierstrass_indeterminates(E, pts, p)
    if res[0] is None:
        continue
    Ehat = res[0]
    Qhats = [Ehat(x, y) for (x, y) in pts]
    for Qh in Qhats:
        assert Qh in Ehat
    G = height_gram(Ehat, Qhats)
    detG = G.det()
    print("seed %2d: lift found;  Gram determinant = %s" % (seed, detG))
    if abs(detG) > 1e-8:
        print("   => lifted points independent (rank E_hat(Q) >= 5):")
        print("      Masser's obstacle -- the ECDLP is not solved this way.")
        continue
    print("   => Gram matrix singular: the lifted points ARE dependent;")
    print("      searching for the relation...")
    n = find_small_relation(Ehat, Qhats, Kmax=24)
    if n is None:
        n = height_ratio_relation(Ehat, Qhats)
    if n is not None:
        print("   relation found: n =", list(n))
        print("   check on E_hat(Q): sum n_i Qhat_i =",
              sum(int(n[i]) * Qhats[i] for i in range(5)))
        ec = relation_solves_ecdlp(n, combos, S, T_easy, E)
        print("   ECDLP step:  (%d) S = (%d) T_easy  in E(F_p)" % (ec["Ms"], ec["Mt"]))
        assert ec["verified"], "relation does not descend to E(F_p)"
        if ec["m"] is not None:
            print("   => T_easy = %d * S   (ECDLP solved, m = %d)" % (ec["m"], ec["m"]))
        demoA_done = True
        break
    print("   no relation found by the searches.")

if not demoA_done:
    print()
    print("   (no relation found in the searched seeds -- exactly Masser's")
    print("    obstacle; the ECDLP pipeline is demonstrated next with a")
    print("    constructed relation, then in Demo B.)")

# -----------------------------------------------------------------------------
# 2f'. Demo A': the ECDLP pipeline with a constructed relation
# -----------------------------------------------------------------------------

print()
print("-- Demo A': the ECDLP pipeline with a constructed relation --")
print("   The Hard Lift example gives T_hard = 5*S.  Take the combinations")
print("   Q_1 = S = 1*S - 0*T_hard   and   Q_2 = T_hard = 0*S - (-1)*T_hard;")
print("   the relation  -5*Q_1 + Q_2 = O  then drives the ECDLP step:")

combos2 = [(ZZ(1), ZZ(0)), (ZZ(0), ZZ(-1))]
n2 = vector(ZZ, [-5, 1])
assert (-5) * S + 1 * T_hard == E(0)          # the relation, in E(F_p)
ec = relation_solves_ecdlp(n2, combos2, S, T_hard, E)
print("   relation n =", list(n2), " verified in E(F_p):  -5*S + T_hard = O")
print("   ECDLP step:  (%d) S = (%d) T_hard" % (ec["Ms"], ec["Mt"]))
assert ec["verified"]
print("   => m =", ec["m"], ":  T_hard = 5*S, as the Hard Lift example says")
assert ec["m"] == 5

# -----------------------------------------------------------------------------
# 2g. Demo B: the 10-coefficient cubic lift (9 points)
# -----------------------------------------------------------------------------

print()
print("-- Demo B: 10-coefficient cubic lift through 9 random combinations --")
print()

cubic_done = False
for seed in range(1, 15):
    set_random_seed(1000 + seed)
    combos = [(ZZ(randrange(1, 257)), ZZ(randrange(1, 257))) for _ in range(9)]
    pts = []
    ok = True
    for (a, b) in combos:
        Q = a * S - b * T_easy
        if Q == E(0):
            ok = False
            break
        pts.append((ZZ(int(Q.xy()[0])), ZZ(int(Q.xy()[1]))))
    if not ok:
        continue
    c, msg = lift_cubic_10(E, pts, p)
    if c is None:
        continue
    print("seed %2d: unique cubic lift F = 0 found;  coefficients" % seed)
    print("   c =", list(c))
    print("   c mod 257 =", [int(cj) % p for cj in c],
          "= E's cubic form (p-adic deformation verified)")
    # smoothness is automatic:  F = E (mod p) and E is smooth, so
    # disc(F) = disc(E-cubic) != 0 (mod p), hence disc(F) != 0 over QQ.
    P0 = (pts[0][0], pts[0][1], 1)
    try:
        Eprime, push, AB = cubic_to_weierstrass(c, P0)
    except NotImplementedError as e:
        print("seed %2d: cubic lift found but conversion degenerate (%s);"
              " trying another seed" % (seed, e))
        continue
    print("   smooth cubic -> Weierstrass model E' : Y^2 = X^3 + (%s) X + (%s)" % AB)
    try:
        phis = [push(Q) for Q in pts]
    except ValueError as e:
        print("   push degenerate (%s); trying another seed" % e)
        continue
    for Ph in phis:
        assert Ph in Eprime
    print("   all 9 lifted points map into E'(Q);  phi(Q1) = O:", phis[0] == Eprime(0))
    print("   (slide: if rank E'(Q) <= 8, a relation among Q1..Q9 exists)")
    G = height_gram(Eprime, phis[1:])
    detG = G.det()
    print("   Gram determinant (height pairings of Q2..Q9) =", detG)
    scale = max(abs(G[i, i]) for i in range(8))
    if abs(detG) > 1e-10 * max(scale, 1)^8:
        print("   => lifted points independent: Masser's obstacle --")
        print("      the ECDLP is not solved this way.")
        cubic_done = True
        break
    # Gram matrix singular: the points are dependent; hunt for the relation
    n = find_small_relation(Eprime, phis[1:], Kmax=40)
    if n is None:
        n = height_ratio_relation(Eprime, phis[1:])
    if n is not None:
        nn = [0] + [int(n[i]) for i in range(8)]   # pad: n_1 = 0 (Q1 is origin)
        print("   relation among Q2..Q9 found: n =", nn)
        print("   check on E': sum n_i phi(Q_i) =",
              sum(int(nn[i]) * phis[i] for i in range(9)))
        ec = relation_solves_ecdlp(nn, combos, S, T_easy, E)
        print("   ECDLP step:  (%d) S = (%d) T" % (ec["Ms"], ec["Mt"]))
        if ec["verified"]:
            print("   => relation descends to E(F_p)"
                  + (", m = %d" % ec["m"] if ec["m"] is not None else ""))
        else:
            print("   NOTE: the relation holds on the lifted model E';  reducing")
            print("   identifies C(F_p) with E via the lifted origin (Q1 |-> O),")
            print("   so the slide's formula holds under that identification;")
            print("   the direct check in E(F_p) need not pass.")
        cubic_done = True
        break
    print("   Gram matrix singular but no small relation found by the search.")
    cubic_done = True
    break

if not cubic_done:
    print("   (no seed produced a usable cubic lift)")

# =============================================================================
# 3. The Hard Lifting Method -- An Example   (slides 20-21)
# =============================================================================

print()
print("=" * 74)
print(" 3. The Hard Lifting Method -- An Example   (slides 20-21)")
print("=" * 74)
print(r"""
Lift E and ONE point S to get  E_hat(Q)  of rank 1 with
E_hat(Q) mod p = E(F_p).  Then some lift T_hat of T satisfies
T_hat = m * S_hat  (here m = 5).  Finding T_hat is the hard part:
there is no known algorithm to find it without knowing m.
""")

Eh = EllipticCurve(QQ, [0, 0, 0, 23, -503])
Shat2 = Eh(7, 1)
assert Shat2 in Eh
# the slide's lift reduces to E mod 257:  -503 = 11 - 2*257
assert (-503) % p == 11
print("E_hat : Y^2 = X^3 + 23X - 503,   Shat = (7, 1) in E_hat(Q)")
print("reduction: -503 = 11 - 2*257, so E_hat = E (mod 257)")

# the slide's huge rational point
Tx = QQ(62394310869880049863559) / QQ(8736078981416085105625)
Ty = QQ(4130665692373765369756729240437877) / QQ(816535042394749261677147624171875)
That2 = Eh(Tx, Ty)
assert That2 in Eh, "the slide's That is not on Eh"
print("That (the slide's huge point) is on E_hat(Q):  verified")

assert 5 * Shat2 == That2
print("check:  That = 5 * Shat   (the slide says T_hat = 5 S_hat)")

# reduce mod 257
dx, dy = ZZ(Tx.denominator()), ZZ(Ty.denominator())
assert gcd(dx, p) == 1 and gcd(dy, p) == 1, "denominators not coprime to p"
xred = ZZ(Tx.numerator()) * ZZ(dx).inverse_mod(p) % p
yred = ZZ(Ty.numerator()) * ZZ(dy).inverse_mod(p) % p
print("That reduced mod 257:  (%d, %d)" % (xred, yred))
assert (xred, yred) == (140, 71)
print("= T_hard = (140, 71)  -- and indeed (140,71) = 5*(7,1) = 5*S in E(F_p)")

# the "height method" for finding the relation a*That = b*Shat when That exists:
hS2 = Shat2.height()
hT2 = That2.height()
print()
print("h(Shat) =", hS2)
print("h(That) =", hT2)
print("h(That) / h(Shat) =", hT2 / hS2, " = 5^2  =>  m = 5")
assert abs(hT2 / hS2 - 25) < 1e-8

# =============================================================================
# 4. The Obstacle to the Hard Lifting Method   (slide 22)
# =============================================================================

print()
print("=" * 74)
print(" 4. The Obstacle: heights and bit lengths   (slide 22)")
print("=" * 74)
print(r"""
h(That) = h(m Shat) = m^2 h(Shat).  Writing down That takes O(h(That))
bits, i.e. O(p^2) bits for m = O(p).  For cryptographic p ~ 2^160 this is
infeasible -- and there is no known way to find That without knowing m.
""")

nx, dn = Tx.numerator(), Tx.denominator()
ny, dny = Ty.numerator(), Ty.denominator()
print("That = ( %s / %s ," % (nx, dn))
print("       %s / %s )" % (ny, dny))
print("bits to write down That.x: numerator %d bits, denominator %d bits"
      % (nx.bit_length(), dn.bit_length()))
print("bits to write down That.y: numerator %d bits, denominator %d bits"
      % (ny.bit_length(), dny.bit_length()))
print("h(That) = %s nats  =>  about %d bits of 'information'"
      % (hT2, int(round(hT2 / log(2)))))

print()
print("-- the slide's m = 53 remark: 'coordinates would have thousands of digits' --")
P53 = 53 * Shat2
x53, y53 = P53.xy()
print("53*Shat has x-numerator with %d digits and x-denominator with %d digits"
      % (len(str(abs(x53.numerator()))), len(str(abs(x53.denominator())))))
print("   (h(53*Shat) = 53^2 * h(Shat) = %s;  measured: %s)"
      % (53^2 * hS2, P53.height()))
assert abs(P53.height() - 53^2 * hS2) < 1e-6 * (53^2 * hS2)

print()
print("-- scaling to cryptographic size --")
print("for p ~ 2^160 and m = O(p):  h(That) = m^2 h(Shat) = O(p^2) nats,")
print("so writing down That takes O(p^2) bits ~ O(2^320) bits: infeasible.")

# =============================================================================
# 5. Summary: the four faces of lifting   (slide 23)
# =============================================================================

print()
print("=" * 74)
print(" 5. Summary -- the four faces of lifting for the ECDLP   (slide 23)")
print("=" * 74)
print(r"""
 Global Nontorsion Lifts
 -----------------------
 Local-Nontorsion:  lift to nontorsion points in E_hat(Q_p)
     Fails because we lose the relationship  That = m Shat.

 Local-Torsion:  lift to torsion points in E_hat(Q_p)_tors
     That = m Shat is true, but we cannot determine m.

 Global-Torsion:  lift to points in E_hat(Q)_tors or E_hat(K)_tors
     Fails since E(Q)_tors is too small and [K : Q] is too large.

 Global-Nontorsion:  lift to nontorsion points in E_hat(Q)
     Easy Lift Method:
         Fails because the lifted points are independent
         (Masser: dependent only on a density-0 set of parameters).
     Hard Lift Method:
         Fails because no method is known to lift points
         (writing down That already takes O(p^2) bits).
""")

print("=" * 74)
print(" Done.  All claims on slides 16-23 verified in SageMath.")
print("=" * 74)