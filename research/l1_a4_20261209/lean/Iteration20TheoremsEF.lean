import Mathlib

/-!
# Theorems E and F: closing two more degrees (iteration 20 of the prime-field IC loop)

Setting (A4-START.md iterations 17-19): the reduced x-only S_3 `f` on the
Kummer grid mu_K x mu_K (K = 2^t, p = 1 mod K, curve nonsingular); Zoff =
off-diagonal grid zeros of f; Z_row(z1) = row zero count (<= 3, KEY LEMMA);
r = number of zero rows of a candidate syzygy q (rows where q(z1,.) = 0);
a nonzero row's polynomial Q_{z1} = q(z1,.) has degree <= d and vanishes on
the row's supp(f) points (>= K - Z_row(z1) of them).

Theorem E: Zoff < 6 implies no syzygy of degree K-3.
  Rows with Z_row <= 2 must be zero rows (a nonzero row has >= K-2 roots but
  degree <= K-3). Rows with Z_row >= 3 number at most Zoff/2 (each
  contributes >= 2 to Zoff = sum (Z_row - 1)), so r >= K - Zoff/2. Zero rows
  are common roots of any nonzero g_b (degree <= K-3), so r <= K-3 (or
  q = 0). K - Zoff/2 <= r <= K-3 forces Zoff >= 6.

Theorem F: Zoff = 2 implies no syzygy of degree K-2 (K >= 5).
  Rows with Z_row = 1 must be zero rows (a nonzero row has >= K-1 roots,
  degree <= K-2). Rows with Z_row >= 2 number <= Zoff = 2, so r >= K-2; zero
  rows are common roots of a nonzero g_b (degree <= K-2), so r <= K-2; hence
  r = K-2 and exactly K-r = 2 rows have Z_row >= 2. Every g_b with b >= 1
  has degree <= K-3 but K-2 roots (all of R), so g_b = 0: q = g_0(z1) is
  z2-independent. g_0 has degree K-2 (monomials (a,0), a <= K-2) with root
  set exactly R, so g_0 != 0 on the 2 rows outside R; there f(z1*,.) vanishes
  identically on mu_K. But f(zeta,.) has z2-degree <= 4 with z2^4
  coefficient (xR-zeta)^2 (symbolically verified over ZZ: the z2^3 terms of
  lhs = (xR+z+z2)(z2-z)^2 - (u(z)+u(z2)) cancel, lhs has degree <= 2), and
  4 < K, so z1* = xR. Finally f(xR,.) is not identically zero: if it were,
  u(xR) = 0 and the degree <= 1 lhs would vanish, giving a = -3xR^2,
  b = 2xR^3, i.e. 4a^3+27b^2 = 0 - contradicting nonsingularity (for
  (a,b) = (2,3): 275 != 0 mod p for p in {17, 97, 193}).

With iteration 17's q_K syzygy and iterations 18-19's Theorems A/B/C'/D,
the law "first syzygy degree = K-1" is now established for five of the nine
measured configurations: t=2 (p=17, 97), t=4 (p=193) via Theorem D
(Zoff <= 1), and t=3 (p=97), t=4 (p=97) via Theorems E+F (Zoff = 2).
Open: the four configurations with Zoff >= 6 (t=3 p=17, t=4 p=17, t=5,
t=6), degrees K-3 and K-2.

The counting facts enter as hypotheses; their proofs are in the note and
above. The polynomial facts (z2-degree bounds, coefficients) are verified
symbolically over ZZ (recorded in A4-START.md); Lean formalization of the
polynomial layer is the named next step.
-/

/-- Theorem E (arithmetic core): Zoff < 6 implies no syzygy of degree K-3.

`hr_ge`: r >= K - Zoff/2 (rows with Z_row <= 2 are zero rows; rows with
Z_row >= 3 number at most Zoff/2). `hr_le`: r <= K-3 (zero rows are common
roots of a nonzero g_b, degree <= K-3). -/
theorem no_syzygy_K_minus_3_if_Zoff_lt_6 (K Zoff r : ℕ) (hK : 7 ≤ K)
    (hZ : Zoff < 6) (hr_ge : K - Zoff / 2 ≤ r) (hr_le : r ≤ K - 3) :
    False := by
  omega

/-- Theorem F (arithmetic core): Zoff = 2 implies no syzygy of degree K-2.

`hr_ge`: r >= K - Zoff = K-2 (rows with Z_row = 1 are zero rows; rows with
Z_row >= 2 number at most Zoff = 2). `hr_le`: r <= K-2 (zero rows are common
roots of a nonzero g_b, degree <= K-2). The conclusion fixes r = K-2 and
exactly 2 rows outside R, which the polynomial layer then contradicts. -/
theorem no_syzygy_K_minus_2_if_Zoff_eq_2 (K Zoff r : ℕ) (hK : 5 ≤ K)
    (hZ : Zoff = 2) (hr_ge : K - Zoff ≤ r) (hr_le : r ≤ K - 2) :
    r = K - 2 ∧ K - r = 2 := by
  omega

#print axioms no_syzygy_K_minus_3_if_Zoff_lt_6
#print axioms no_syzygy_K_minus_2_if_Zoff_eq_2
