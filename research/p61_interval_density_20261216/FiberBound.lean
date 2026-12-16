import P61Population

namespace IntervalDensity
open WordEnergy

/-- A linear inequality from coverage, including the empty target set. -/
private theorem linear (L S D k : ℕ) (cover : L^2 ≤ S*D) :
    2*k*L ≤ k^2*S + D := by
  rcases Nat.eq_zero_or_pos S with zero | pos
  · rw [zero, zero_mul, Nat.le_zero, Nat.pow_eq_zero] at cover
    simp [cover.1]
  apply Nat.le_of_mul_le_mul_left _ pos
  calc
    S * (2*k*L) = 2*(k*S)*L := by ring
    _ ≤ (k*S)^2 + L^2 := two_mul_le_add_sq _ _
    _ ≤ (k*S)^2 + S*D := Nat.add_le_add_left cover _
    _ = S * (k^2*S + D) := by ring

/-- Keep the actual word count until subtracting the permutation contribution.
Only the remaining nonnegative coefficient multiplies the growth bound. -/
theorem fiberBound {α β : Type*} [Fintype α] [DecidableEq α] [DecidableEq β]
    {opp : α → α} (t : Table α β opp) (hi : Function.Involutive opp)
    (free : ∀ a, opp a ≠ a) (k : ℕ) (hk : 5040 ≤ 2*k) :
    (2*k-5040)*J (Fintype.card α) ≤
      k^2*t.targets.card + (residual opp t.words t.out).card := by
  have size : J (Fintype.card α) ≤ t.words.card := count opp t.block t.small
  have bound := linear _ _ _ k (coverage t.words t.out t.targets t.covers)
  have split' : (collisions t.words t.out).card ≤
      5040*t.words.card + (residual opp t.words t.out).card :=
    WordEnergy.split opp hi t.words t.out (freeWords opp t.block hi free)
  refine (Nat.mul_le_mul_left _ size).trans ?_
  apply Nat.le_of_add_le_add_right (b := 5040 * t.words.card)
  rw [← add_mul, Nat.sub_add_cancel hk]
  exact bound.trans ((Nat.add_le_add_left split' _).trans_eq (by ac_rfl))

end IntervalDensity
#print axioms IntervalDensity.fiberBound
