import Frames
import P61Density
import ECDLPv2.L132_Final

namespace CounterFloor
open LiftMean SetupCost IntervalTarget

variable {p : ℕ} [Fact p.Prime]

/-- The structural validity condition does not depend on the prefix bits.
Canonical representatives give back the original curve and target. -/
theorem valid (A B : ZMod p) [(primary A B).IsElliptic] (t : Target A B) (π : List Bool) :
    ECDLP.L77.Gx (p,A.val,B.val,t.val.1.val,t.val.2.val,π) := by
  refine ⟨Fact.out, ?_⟩
  change (primary (A.val : ZMod p) (B.val : ZMod p)).Δ ≠ 0 ∧
    (primary (A.val : ZMod p) (B.val : ZMod p)).Nonsingular t.val.1.val t.val.2.val
  simp only [ZMod.natCast_zmod_val]
  refine ⟨(primary A B).isUnit_Δ.ne_zero, ?_⟩
  rw [← WeierstrassCurve.Affine.equation_iff_nonsingular]
  simpa [WeierstrassCurve.Affine.equation_iff, primary, cubic] using t.property

/-- Nonzero scaling preserves both the discriminant condition and the
affine target equation, regardless of the query's count. -/
theorem queryValid {A B : ZMod p} [(primary A B).IsElliptic] (h : ℕ)
    (u : ZMod p) (hu : u ≠ 0) (t : Target A B) :
    ECDLP.L77.Gx (query h u hu t).input := by
  have := scaledElliptic A B u hu
  exact valid _ _ (scale A B u hu t) []

end CounterFloor

#print axioms CounterFloor.valid
#print axioms CounterFloor.queryValid
