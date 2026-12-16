import Speed

noncomputable section
namespace InvariantForm

/-- It suffices to check sums at which the value is nonzero. If the
sum has value zero, solve the same group relation for a term with
nonzero value. This handles infinity and points of order two together. -/
theorem recover {G H : Type} [AddCommGroup G] [AddCommGroup H]
    (f : G → H) (neg : ∀ P, f (-P) = -f P)
    (step : ∀ P Q, f (P+Q) ≠ 0 → f (P+Q) = f P + f Q)
    (P Q : G) : f (P+Q) = f P + f Q := by
  by_cases hp : f P = 0
  · by_cases hq : f Q = 0
    · by_cases h : f (P+Q) = 0
      · rw [h, hp, hq, add_zero]
      · exact step P Q h
    · have h := step (-P) (P+Q) (by rwa [neg_add_cancel_left])
      rw [neg_add_cancel_left, neg, hp, neg_zero, zero_add] at h
      rw [hp, zero_add, h]
  · have h := step (P+Q) (-Q) (by rwa [add_neg_cancel_right])
    rw [add_neg_cancel_right, neg, ← sub_eq_add_neg] at h
    exact (eq_sub_iff_add_eq.mp h).symm

variable {F K : Type} [Field F] [Field K] [Algebra F K] (D : Derivation F K K)

/-- Differentiate the third abscissa on a nonvertical line.
The two line equations identify the coefficients of the two rates. -/
theorem chordRate (x z y w m r s : K)
    (line : (x-z)*m = y-w)
    (dx : D x = y*r) (dz : D z = w*s)
    (dm : 2*D m = (x-(m^2-x-z))*r + (z-(m^2-x-z))*s)
    (out : -(m*(m^2-x-z-x)+y) ≠ 0) :
    speed D (m^2-x-z) (-(m*(m^2-x-z-x)+y)) = r+s := by
  rw [speed, div_eq_iff out, map_sub, map_sub, dx, dz, D.leibniz_pow]
  simp only [nsmul_eq_mul, smul_eq_mul, Nat.cast_ofNat, Nat.reduceSub, pow_one]
  linear_combination m * dm - s * line

end InvariantForm
#print axioms InvariantForm.recover
#print axioms InvariantForm.chordRate
