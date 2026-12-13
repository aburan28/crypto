import H118OrientedHolonomy

/-!
# H119 smooth holonomy index transfer

Two exact facts used to interpret the bounded H119 experiment.  First, both
frozen complete-index bits reverse when an odd-order index is replaced by its
negative representative.  Second, a cyclic affine transfer from period `r`
to modulus `m` has slope annihilated by `r`; coprimality forces the slope to
vanish modulo `m`.  The concrete selector and finite-field index calculation
remain experimental premises.
-/

namespace H119SmoothHolonomy

/-- Least-significant-bit and centered-half bits both complement when an
index `a`, strictly between zero and odd `m`, is replaced by `m-a`. -/
theorem odd_index_bits_complement
    (m a : ℕ) (hm : m % 2 = 1) (_ha0 : 0 < a) (ham : a < m) :
    (m - a) % 2 = 1 - a % 2 ∧
      ((if m - a > m / 2 then 1 else 0) =
        1 - (if a > m / 2 then 1 else 0)) := by
  constructor
  · omega
  · split_ifs <;> omega

/-- Periodicity of an exact affine index forces its slope to be annihilated
by the source period.  The affine intercept cancels explicitly. -/
theorem affine_period_forces_slope_annihilation
    (r m alpha beta : ℕ) (_hm : 0 < m)
    (hperiod : (alpha * r + beta) % m = beta % m) :
    m ∣ r * alpha := by
  have hmod : alpha * r + beta ≡ beta [MOD m] := hperiod
  have hdvd : m ∣ alpha * r := Nat.add_modEq_right_iff.mp hmod
  simpa [Nat.mul_comm] using hdvd

/-- If source and destination periods are coprime, an exact cyclic affine
transfer can only have zero slope modulo the destination period. -/
theorem coprime_affine_period_forces_zero_slope
    (r m alpha beta : ℕ) (hm : 0 < m) (hcoprime : Nat.Coprime r m)
    (hperiod : (alpha * r + beta) % m = beta % m) :
    alpha % m = 0 := by
  have hdvd : m ∣ r * alpha :=
    affine_period_forces_slope_annihilation r m alpha beta hm hperiod
  have halpha : m ∣ alpha :=
    hcoprime.symm.dvd_of_dvd_mul_right (by simpa [Nat.mul_comm] using hdvd)
  exact Nat.mod_eq_zero_of_dvd halpha

end H119SmoothHolonomy

#print axioms H119SmoothHolonomy.odd_index_bits_complement
#print axioms H119SmoothHolonomy.affine_period_forces_slope_annihilation
#print axioms H119SmoothHolonomy.coprime_affine_period_forces_zero_slope
