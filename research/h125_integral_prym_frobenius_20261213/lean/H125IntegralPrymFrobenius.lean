import Mathlib.Tactic

/-!
# H125 integral invariant and even-feature obstruction

This file formalizes only integer identities, permutation invariance, the
conditional obstruction to decoding a scalar residue from a negation-even
feature, and radix-five recovery. It does not formalize the Kummer cover,
normalization, Prym geometry, point counts or the premise that a specific
cover feature is negation-even.
-/

namespace H125IntegralPrymFrobenius

section IntegralInvariant

/-- The zero-sum trace identity makes `-2*e2` the sum of three squares. -/
theorem neg_two_e2_eq_sum_squares
    (t0 t1 t2 : ℤ) (hsum : t0 + t1 + t2 = 0) :
    -2 * (t0 * t1 + t1 * t2 + t2 * t0) =
      t0 ^ 2 + t1 ^ 2 + t2 ^ 2 := by
  nlinarith [sq_nonneg (t0 + t1 + t2)]

/-- A common residue modulo three forces the exact second symmetric function
to be divisible by three. -/
theorem three_dvd_e2_of_common_residue
    (t0 t1 t2 : ℤ)
    (h01 : 3 ∣ t0 - t1)
    (h02 : 3 ∣ t0 - t2) :
    3 ∣ t0 * t1 + t1 * t2 + t2 * t0 := by
  obtain ⟨a, ha⟩ := h01
  obtain ⟨b, hb⟩ := h02
  have ht1 : t1 = t0 - 3 * a := by linarith
  have ht2 : t2 = t0 - 3 * b := by linarith
  rw [ht1, ht2]
  refine ⟨t0 ^ 2 - 2 * t0 * a - 2 * t0 * b + 3 * a * b, ?_⟩
  ring

/-- The exact symmetric pair survives a cyclic relabeling of cubic twists. -/
theorem integral_pair_rotate (t0 t1 t2 : ℤ) :
    (t0 * t1 + t1 * t2 + t2 * t0, t0 * t1 * t2) =
      (t1 * t2 + t2 * t0 + t0 * t1, t1 * t2 * t0) := by
  ring

end IntegralInvariant

section EvenFeatureObstruction

variable {X F : Type*}

/-- If a feature is equal on a point and its negation, any deterministic
decoder from that feature is equal on the pair. -/
theorem decoder_equal_of_even_feature
    (feature : X → F) (neg : X → X) (decode : F → ℕ) (x : X)
    (heven : feature x = feature (neg x)) :
    decode (feature x) = decode (feature (neg x)) := by
  rw [heven]

/-- Consequently an even feature cannot decode two supplied unequal labels. -/
theorem no_decoder_of_even_feature_and_unequal_labels
    (feature : X → F) (neg : X → X) (label : X → ℕ) (x : X)
    (heven : feature x = feature (neg x))
    (hne : label x ≠ label (neg x)) :
    ¬ ∃ decode : F → ℕ,
        decode (feature x) = label x ∧
        decode (feature (neg x)) = label (neg x) := by
  intro h
  obtain ⟨decode, hx, hneg⟩ := h
  apply hne
  calc
    label x = decode (feature x) := hx.symm
    _ = decode (feature (neg x)) := by rw [heven]
    _ = label (neg x) := hneg

end EvenFeatureObstruction

section RadixFiveRecovery

theorem radixFive_reconstruct (k : ℕ) :
    5 * (k / 5) + k % 5 = k := by
  omega

theorem radixFive_digit_lt (k : ℕ) : k % 5 < 5 := by
  omega

theorem radixFive_strict_descent (k : ℕ) (hk : 0 < k) :
    k / 5 < k := by
  omega

theorem recover_of_correct_radixFive_digit
    (k q d : ℕ) (hq : q = k / 5) (hd : d = k % 5) :
    5 * q + d = k := by
  subst q
  subst d
  exact radixFive_reconstruct k

end RadixFiveRecovery

end H125IntegralPrymFrobenius

#print axioms H125IntegralPrymFrobenius.neg_two_e2_eq_sum_squares
#print axioms H125IntegralPrymFrobenius.three_dvd_e2_of_common_residue
#print axioms H125IntegralPrymFrobenius.integral_pair_rotate
#print axioms H125IntegralPrymFrobenius.decoder_equal_of_even_feature
#print axioms H125IntegralPrymFrobenius.no_decoder_of_even_feature_and_unequal_labels
#print axioms H125IntegralPrymFrobenius.radixFive_reconstruct
#print axioms H125IntegralPrymFrobenius.radixFive_digit_lt
#print axioms H125IntegralPrymFrobenius.radixFive_strict_descent
#print axioms H125IntegralPrymFrobenius.recover_of_correct_radixFive_digit
