import Assemble
import Two

namespace SetupCost
open LiftMean
variable {F : Type*} [Field F]

abbrev Target (A B : F) := {xy : F × F // xy.2^2 = cubic A B xy.1}

variable [Fintype F] [DecidableEq F]

/-- The affine targets omit exactly the point at infinity. -/
theorem order (A B : F) [(primary A B).IsElliptic] :
    Nat.card (primary A B).Point = Fintype.card (Target A B) + 1 := by
  rw [Nat.card_congr (primary A B).pointEquiv]
  change Nat.card (Option {xy : F × F // (primary A B).Equation xy.1 xy.2}) = _
  rw [Finite.card_option, ← Nat.card_eq_fintype_card]
  have eq : ∀ xy : F × F, (primary A B).Equation xy.1 xy.2 ↔ xy.2^2 = cubic A B xy.1 := by
    intro xy
    simp [WeierstrassCurve.Affine.equation_iff, primary, cubic]
  exact congrArg (· + 1) (Nat.card_congr (Equiv.subtypeEquivRight eq))

/-- Every abscissa has at most two possible ordinates, including repeated roots. -/
theorem targetCap (A B : F) : Fintype.card (Target A B) ≤ 2 * Fintype.card F := by
  rw [← Finset.card_univ]
  refine le_trans (WordEnergy.twice _ (fun p => p.1.1) (fun p => p.1.2) Neg.neg ?_ ?_)
    (Nat.mul_le_mul_left _ (Finset.card_le_univ _))
  · intro p _ q _ same
    exact sq_eq_sq_iff_eq_or_eq_neg.mp
      (q.2.trans ((congrArg (cubic A B) same).trans p.2.symm))
  · intro p _ q _ hx hy
    exact Subtype.ext (Prod.ext hx hy)

/-- The strict upper endpoint pays for the extra point at infinity. -/
theorem orderCap (A B : F) [(primary A B).IsElliptic] (h : ℕ) (large : 32 ≤ h)
    (top : Fintype.card F < (h+1)^7) : Nat.card (primary A B).Point ≤ 256*h^7 := by
  have upper := top.trans_le (Nat.pow_le_pow_left (show h + 1 ≤ 2*h by omega) 7)
  rw [Nat.mul_pow] at upper
  rw [order]
  have bound := targetCap A B
  omega

end SetupCost

#print axioms SetupCost.order
#print axioms SetupCost.targetCap
#print axioms SetupCost.orderCap
