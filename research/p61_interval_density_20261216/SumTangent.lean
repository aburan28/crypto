import TargetTotal
import MassFloor
import GroupedBounds

noncomputable section
namespace IntervalDensity
open LiftMean IntervalTarget

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
  (c : Inputs h A B) (q : ℕ) (lo : 8 ≤ q) (hi : q ≤ h)

def credit (h q : ℕ) (A B u : ZMod p) := mass h q (letters h A B u)
def budget (h q : ℕ) (A B : ZMod p) := ∑ u ∈ nz (ZMod p), credit h q A B u

include lo hi in
theorem creditBound (k : ℕ) (hk : 5040 ≤ 2*k) (u : ZMod p) (hu : u ∈ nz (ZMod p)) :
    (2*k-5040) * credit h q A B u ≤
      q^7 * (k^2 * support h A B u + c.family.remaining u) := by
  refine (Nat.mul_le_mul_left _ (massJ _ _ _ lo hi)).trans ?_
  rw [mul_left_comm]
  exact Nat.mul_le_mul_left _ (pointwise c k hk u hu)

include lo hi in
theorem aggregate (k : ℕ) (hk : 5040 ≤ 2*k) :
    (2*k-5040) * budget h q A B ≤
      q^7 * (k^2 * total h A B + c.family.counts.sum) := by
  rw [← sumResidual]
  exact allSum _ _ _ _ _ _ _ (creditBound c q lo hi k hk)

include lo hi in
theorem threshold (k : ℕ) (hk : 5040 ≤ 2*k) (d : ℕ) :
    d * ((2*k-5040) * budget h q A B) ≤
      q^7 * (k^2 * ((p-1) * Nat.card (primary A B).Point) + d * c.family.counts.sum) +
      d * (2*k-5040) * (value q shifts + q * slope q shifts) *
        (h^7 * (many h A B d).card) := by
  have cap (u) (_hu : u ∈ nz (ZMod p)) :
      credit h q A B u ≤ (value q shifts + q * slope q shifts) * h^7 :=
    massCap _ _ _ (upper c u)
  have r := countSum _ _ _ _ _ _ _ (creditBound c q lo hi k hk)
    d (Nat.card (primary A B).Point) _ cap
  rw [scaleSize, sumResidual] at r
  simpa only [budget, many, mul_assoc] using r

end IntervalDensity
#print axioms IntervalDensity.creditBound
#print axioms IntervalDensity.aggregate
#print axioms IntervalDensity.threshold
