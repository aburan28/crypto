import Mathlib

/-!
# Arithmetic core of the conditional lower half (iteration 18 of the prime-field IC loop)

Setting (see A4-START.md iterations 17-18): the reduced x-only S_3 `f` on the
Kummer grid mu_K x mu_K (K = 2^t, p = 1 mod K); `Zoff` = the number of
off-diagonal grid zeros of f. A *syzygy of degree d* is a nonzero polynomial
q of total degree d with q·f = 0 on the grid; equivalently q vanishes on
supp(f). Splitting the grid into rows: if q has `r` zero rows (rows where
q(ζ,·) ≡ 0 on mu_K) then its zero set has size at most r·K + (K−r)·d (a
nonzero row polynomial of degree ≤ d < K has ≤ d roots in mu_K), while it has
at least K²−K−Zoff zeros (it vanishes on supp(f), whose size is K²−K−Zoff
since the diagonal is always in zeros(f) — Lean: `fS3_diag`).

Theorem A: a zero-row-free syzygy of degree ≤ K−2 forces Zoff ≥ K.
Theorem B: a syzygy of degree ≤ K−2 with Zoff < K−2 has ≥ (K−Zoff)/2 zero
rows.

Together with the q_K syzygy of degree K−1 (SyzygyK.lean, iteration 17),
Theorem A closes the no-zero-row regime whenever Zoff < K; the zero-row
regime (r ≥ 1) is bounded below by Theorem B but not ruled out — the
structural attack on it (the row-polynomial common-root argument) is named in
the note as the next step.

The counting facts (root bound per nonzero row; supp inclusion) enter as the
hypotheses `hcount`, `hd`; their proofs are in the note, using Mathlib's
`Polynomial.card_roots'` and the identity f(z,z) = 0. The side condition
`hsub : K + Zoff ≤ K * K` holds in every use (Zoff ≤ K²−K always).
-/

/-- Theorem A: a zero-row-free syzygy of degree d ≤ K−2 forces Zoff ≥ K.

Input `hcount`: K²−K−Zoff ≤ K·d (the zero set of q contains supp(f), of size
K²−K−Zoff, and has ≤ K·d points when no row is identically zero). -/
theorem syzygy_no_zero_rows_forces (K Zoff d : ℕ) (hK : 2 ≤ K)
    (hsub : K + Zoff ≤ K * K) (hd : d ≤ K - 2)
    (hcount : K * K - K - Zoff ≤ K * d) : K ≤ Zoff := by
  have hsub1 : K ≤ K * K := by nlinarith
  have hsub2 : Zoff ≤ K * K - K := by omega
  have h1 : (K : ℤ) * (d : ℤ) ≤ (K : ℤ) * ((K : ℤ) - 2) := by
    exact_mod_cast Nat.mul_le_mul_left K hd
  have h2 : ((K * K - K - Zoff : ℕ) : ℤ)
      = (K : ℤ) * (K : ℤ) - (K : ℤ) - (Zoff : ℤ) := by
    rw [Nat.cast_sub hsub2, Nat.cast_sub hsub1]
    push_cast
    ring
  have h3 : ((K * K - K - Zoff : ℕ) : ℤ) ≤ (K : ℤ) * (d : ℤ) := by
    exact_mod_cast hcount
  have h4 : (K : ℤ) * (K : ℤ) - (K : ℤ) - (Zoff : ℤ)
      ≤ (K : ℤ) * ((K : ℤ) - 2) := by
    linarith
  have h6 : (K : ℤ) * ((K : ℤ) - 2) = (K : ℤ) * (K : ℤ) - 2 * (K : ℤ) := by
    ring
  have h5 : (K : ℤ) ≤ (Zoff : ℤ) := by
    rw [h6] at h4
    linarith
  exact_mod_cast h5

/-- Theorem B: a syzygy of degree d ≤ K−2 with Zoff < K−2 has at least
(K−Zoff)/2 zero rows.

Input `hcount`: K²−K−Zoff ≤ r·K + (K−r)·d (r zero rows contribute K zeros
each, each of the K−r nonzero rows at most d). -/
theorem syzygy_zero_rows_bound (K Zoff d r : ℕ) (hK : 2 ≤ K)
    (hsub : K + Zoff ≤ K * K) (hr : r ≤ K) (hZ : Zoff < K - 2)
    (hd : d ≤ K - 2)
    (hcount : K * K - K - Zoff ≤ r * K + (K - r) * d) :
    (K - Zoff) / 2 ≤ r := by
  have hsub1 : K ≤ K * K := by nlinarith
  have hsub2 : Zoff ≤ K * K - K := by omega
  have h2 : ((K * K - K - Zoff : ℕ) : ℤ)
      = (K : ℤ) * (K : ℤ) - (K : ℤ) - (Zoff : ℤ) := by
    rw [Nat.cast_sub hsub2, Nat.cast_sub hsub1]
    push_cast
    ring
  have h3 : ((r * K + (K - r) * d : ℕ) : ℤ)
      = (r : ℤ) * (K : ℤ) + ((K : ℤ) - (r : ℤ)) * (d : ℤ) := by
    simp only [Nat.cast_add, Nat.cast_mul, Nat.cast_sub hr]
  have h4 : ((K * K - K - Zoff : ℕ) : ℤ)
      ≤ ((r * K + (K - r) * d : ℕ) : ℤ) := by
    exact_mod_cast hcount
  have h5 : (K : ℤ) * (K : ℤ) - (K : ℤ) - (Zoff : ℤ)
      ≤ (r : ℤ) * (K : ℤ) + ((K : ℤ) - (r : ℤ)) * (d : ℤ) := by
    linarith
  have hnonneg : (0 : ℤ) ≤ (K : ℤ) - (r : ℤ) := by
    have : (r : ℤ) ≤ (K : ℤ) := by exact_mod_cast hr
    linarith
  have hde : (d : ℤ) ≤ (K : ℤ) - 2 := by
    exact_mod_cast hd
  have h6 : (r : ℤ) * (K : ℤ) + ((K : ℤ) - (r : ℤ)) * (d : ℤ)
      ≤ (r : ℤ) * (K : ℤ) + ((K : ℤ) - (r : ℤ)) * ((K : ℤ) - 2) := by
    have := mul_le_mul_of_nonneg_left hde hnonneg
    linarith
  have h7 : (r : ℤ) * (K : ℤ) + ((K : ℤ) - (r : ℤ)) * ((K : ℤ) - 2)
      = (K : ℤ) * (K : ℤ) - 2 * (K : ℤ) + 2 * (r : ℤ) := by
    ring
  have h8 : (K : ℤ) - (Zoff : ℤ) ≤ 2 * (r : ℤ) := by
    linarith
  have h9 : (K - Zoff : ℕ) ≤ 2 * r := by
    have hlhs : (K : ℤ) - (Zoff : ℤ) = ((K - Zoff : ℕ) : ℤ) :=
      (Nat.cast_sub (by omega : Zoff ≤ K)).symm
    have hrhs : 2 * (r : ℤ) = ((2 * r : ℕ) : ℤ) := by push_cast; rfl
    rw [hlhs, hrhs] at h8
    exact_mod_cast h8
  omega

#print axioms syzygy_no_zero_rows_forces
#print axioms syzygy_zero_rows_bound
