import SumTangent
import OrderDensity

namespace IntervalDensity
open LiftMean IntervalTarget

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B)

include c in
theorem familyBudget :
    1265344081920 * (h^7 * (p-1)) ≤ 120 * budget h 32 A B := by
  have low : 120 * (h * (nz (ZMod p)).card) ≤
      120 * (∑ u ∈ nz (ZMod p), letters h A B u) + 1*(h*(nz (ZMod p)).card) := by
    rw [scaleSize]
    have r := liftFloor c
    rw [mul_assoc] at r
    omega
  have b := massFloor _ _ h 32 1 120 low
  rw [scaleSize, show 120*value 32 shifts - 1*32*slope 32 shifts = 1265344081920 by decide] at b
  exact b

include c in
private theorem bounds :
    4 * ((p-1) * Nat.card (primary A B).Point) ≤ 5 * (h^7 * (p-1)) ∧
    c.family.counts.sum ≤ 229376 * (h^7 * (p-1)) := by
  constructor
  · rw [mul_comm (p-1), ← mul_assoc, ← mul_assoc]
    exact Nat.mul_le_mul_right _ (orderLimit c)
  · rw [← mul_assoc]
    exact SignedExtension.residualMean c

include c in
/-- The mean support as a fraction of the entire group, averaging uniformly
over nonzero scales. A repeated target counts once at each such scale. -/
theorem density :
    (p-1) * Nat.card (primary A B).Point ≤ 3065000 * total h A B := by
  obtain ⟨ord,res⟩ := bounds c
  have enough := familyBudget c
  have count := aggregate c 32 (by decide) c.wide 752470 (by decide)
  norm_num at count
  omega

include c in
/-- At least one in twenty scales covers at least one in 12,500,000
points. This uses the cap on the linear lower bound for each scale. -/
theorem frequency : p-1 ≤ 20 * (many h A B 12500000).card := by
  obtain ⟨ord,res⟩ := bounds c
  have enough := familyBudget c
  have count := threshold c 32 (by decide) c.wide 1500000 (by decide) 12500000
  rw [show value 32 shifts + 32 * slope 32 shifts = 104600494080 by decide] at count
  norm_num at count
  have pos : 0 < h^7 := Nat.pow_pos (by have := c.wide; omega)
  apply Nat.le_of_mul_le_mul_left _ pos
  rw [mul_left_comm (h^7) 20]
  omega

end IntervalDensity
#print axioms IntervalDensity.familyBudget
#print axioms IntervalDensity.density
#print axioms IntervalDensity.frequency
