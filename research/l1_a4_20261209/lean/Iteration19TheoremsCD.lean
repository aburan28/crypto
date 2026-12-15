import Mathlib

/-!
# Theorems C' and D on the zero-row regime (iteration 19 of the prime-field IC loop)

Setting (A4-START.md iterations 17-18): the reduced x-only S_3 `f` on the
Kummer grid mu_K x mu_K (K = 2^t, p = 1 mod K); Zoff = off-diagonal grid
zeros of f. A syzygy of degree d is a nonzero q of total degree d with q·f = 0
on the grid (equivalently q vanishes on supp(f)). Rows: q(z1,·) as a
univariate polynomial in z2 of degree <= d < K; f(z1,·) has <= 3 zeros in
mu_K per row (KEY LEMMA, proved in the note: f(z1,z2) = 0 with z2 ≠ z1
means the triple is realizable, x2 = x(-(P1+P3)) for P1 over z1 and P3 over
xR; the four sign choices (y1,y3) give only two distinct x2 because
negating both or neither negates the slope λ and negating exactly one
negates the other slope, and x is even in the slope; plus the diagonal
z2 = z1).

Theorem C' (arithmetic core below): no syzygy of degree < K-3.
  A nonzero row of q: its row polynomial has >= K-3 roots (it vanishes on
  the row's supp(f) points, >= K-3 of them) but degree <= d, so K-3 <= d.
  All rows zero: every g_b (degree <= d) vanishes on all K points of mu_K,
  so K <= d. Both contradict d <= K-4.

Theorem D (arithmetic core below): Zoff <= 1 implies the first syzygy degree
is K-1. With Zoff <= 1, at most one row has Z_row >= 2, so >= K-1 rows have
Z_row = 1 (the diagonal only); a syzygy of degree d <= K-2 cannot have such
a row as a nonzero row (it would force K-1 <= d), so those rows are zero
rows: r >= K-1. But zero rows are common roots of any nonzero g_b (degree
<= K-2 < K), so r <= K-2 (or all g_b vanish and q = 0): contradiction.
Together with the q_K syzygy of degree K-1 (SyzygyK.lean): first syzygy
degree = K-1 exactly whenever Zoff <= 1. Measured: t=2 (p=17, 97) and
t=4 (p=193) have Zoff = 0 — the law is proved for those three configurations.

The counting facts enter as hypotheses `hrows` / `hr_ge`, `hr_le`; their
proofs are in the note (row root counts + the KEY LEMMA).
-/

/-- Theorem C' (arithmetic core): no syzygy of degree d <= K-4 (K >= 4).

`hrows` records the counting dichotomy: either q has a nonzero row, forcing
K-3 <= d (the row polynomial has >= K-3 roots in mu_K, degree <= d), or all
rows are zero, forcing K <= d (a nonzero g_b would have K roots, degree
<= d). -/
theorem no_syzygy_below_K_minus_3 (K d : ℕ) (hK : 4 ≤ K) (hd : d ≤ K - 4)
    (hrows : K - 3 ≤ d ∨ K ≤ d) : False := by
  omega

/-- Theorem D (arithmetic core): a syzygy of degree d <= K-2 with Zoff <= 1
is impossible.

`hr_ge`: the >= K-Zoff rows with Z_row = 1 must be zero rows of q (a nonzero
row forces K-1 <= d, contradicting d <= K-2), so r >= K-Zoff.
`hr_le`: zero rows are common roots of any nonzero g_b (degree <= K-2), so
r <= K-2 (or all g_b vanish and q = 0). -/
theorem no_syzygy_with_Zoff_le_1 (K d Zoff r : ℕ) (hK : 3 ≤ K) (hd : d ≤ K - 2)
    (hZ : Zoff ≤ 1) (hr_ge : K - Zoff ≤ r) (hr_le : r ≤ K - 2) : False := by
  omega

#print axioms no_syzygy_below_K_minus_3
#print axioms no_syzygy_with_Zoff_le_1
