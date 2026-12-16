import Mathlib

/-!
# Syzygy of the reduced S_3 at degree K − 1 (iteration 17 of the prime-field IC loop)

Source of the obligation: `research/l1_a4_20261209/A4-START.md` iteration-16
section (corrected tower picture) and iteration-17 measurement
(`rank_lag2.rs`, `rank_lag2_native.txt`): the first syzygy degree of the
multiplier span {z^k f : deg k ≤ D} of the reduced x-only S_3 on the Kummer
grid mu_K × mu_K is exactly K − 1 = 2^t − 1 at t = 2..6, with the unique
syzygy at D = K − 1

    q_K = Σ_{i=0}^{K−1} z1^i z2^{K−1−i}   (all coefficients +1).

This file proves the upper half of that statement:

    q_K · f ≡ 0 on mu_K × mu_K,   deg q_K = K − 1,

so the first syzygy degree is ≤ K − 1. The lower half (no syzygy of smaller
degree) is measured at t = 2..6 but not proved here.

The proof is the two-variable geometric-series identity
(z1 − z2) q_K = z1^K − z2^K (Mathlib `Commute.mul_geom_sum₂`), plus:

- off-diagonal points z1 ≠ z2: z1^K = z2^K = 1 gives q_K = 0, hence q_K f = 0;
- diagonal points z1 = z2 = z: f(z, z) = 0 identically, because the
  (z2 − z1)^2 term vanishes and ((−2u)² − 4u·u) = 0; q_K there is
  K z^{K−1} ≠ 0 but irrelevant.
-/

open Finset BigOperators

variable {p : ℕ} [Fact p.Prime]

/-- u(z) = z³ + a z + b over F_p -/
def uP (a b z : ZMod p) : ZMod p := z ^ 3 + a * z + b

/-- The x-only S_3 elimination form with x3 = xR fixed:
f(z1, z2) = [(xR + z1 + z2)(z2 − z1)² − (u1 + u2)]² − 4 u1 u2. -/
def fS3 (a b xR z1 z2 : ZMod p) : ZMod p :=
  ((xR + z1 + z2) * (z2 - z1) ^ 2 - (uP a b z1 + uP a b z2)) ^ 2
    - 4 * uP a b z1 * uP a b z2

/-- q_K = Σ_{i < K} z1^i z2^{K−1−i}; total degree K − 1. -/
def qK (K : ℕ) (z1 z2 : ZMod p) : ZMod p :=
  ∑ i ∈ range K, z1 ^ i * z2 ^ (K - 1 - i)

theorem fS3_diag (a b xR z : ZMod p) : fS3 a b xR z z = 0 := by
  simp [fS3, uP]
  ring

/-- The syzygy: for z1, z2 K-th roots of unity in F_p (the Kummer grid),
q_K(z1, z2) · f(z1, z2) = 0. Hence the multiplier span of f has a syzygy of
degree K − 1, and the first syzygy degree is ≤ K − 1 = 2^t − 1. -/
theorem qK_mul_fS3 (K : ℕ) (a b xR z1 z2 : ZMod p)
    (hz1 : z1 ^ K = 1) (hz2 : z2 ^ K = 1) :
    qK K z1 z2 * fS3 a b xR z1 z2 = 0 := by
  have hgeo : (z1 - z2) * qK K z1 z2 = z1 ^ K - z2 ^ K := by
    simpa [qK] using (Commute.all z1 z2).mul_geom_sum₂ K
  by_cases hz : z1 = z2
  · subst hz
    rw [fS3_diag]
    simp
  · have hq : qK K z1 z2 = 0 :=
      (mul_eq_zero.mp (by rw [hgeo, hz1, hz2]; simp)).resolve_left
        (sub_ne_zero.mpr hz)
    rw [hq]
    simp

#print axioms fS3_diag
#print axioms qK_mul_fS3
