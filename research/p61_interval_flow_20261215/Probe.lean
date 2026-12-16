import Tails
#check Retry.Law.exceed
#check IntervalGrowth.growth
#check IntervalLength.p61
#check Rat.div_mul_cancel
#check Rat.mul_div_cancel
#check Rat.inv_pos
#check Rat.mul_le_mul_of_nonneg_left
#check Rat.natCast_le_natCast
#check IntervalEnergy.addBounds
#check Cold.total
example (k c : Nat) :
    ∃ K : Nat, (c * (420+1)^2 * (61+1)^k)^3 ≤ K*(2^61-1) := by
  obtain ⟨K,h⟩ := IntervalGrowth.growth k c
  exact ⟨K,h 420 (2^61-1) 61 (by decide) IntervalLength.p61.1 (by decide)⟩
example (B V d : Rat) (hd : 0 < d) :
    ∃ n : Nat, 1 ≤ n ∧ B*V < (n:Rat)*d := Retry.Law.exceed hd (B*V) 1
