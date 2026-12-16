import ResidueOrder

namespace SplitOrder
open Polynomial

variable {F : Type} [Field F] [DecidableEq F] {d : ℕ}

/-- Although T² - X reduces to the split polynomial T² at X = 0, there is
no product of linear factors over the fraction field of the power series.
The outer order jumps by two while the constant coefficient has order one. -/
theorem noBranchSplit (c : FractionRing (PowerSeries F))
    (u v : Fin d → FractionRing (PowerSeries F)) :
    ((X : Polynomial F[X])^2 - C X).map
      ((algebraMap (PowerSeries F) (FractionRing (PowerSeries F))).comp (around 0)) ≠
        C c * ∏ i, (C (u i) + C (v i) * X) := by
  intro prod
  let D : Polynomial F[X] := X^2 - C X
  have red : D.map (evalRingHom 0) = X^2 := by simp [D]
  have coeff : D.coeff 0 = -X := by simp [D, coeff_X_pow]
  have order : (D.coeff 0).rootMultiplicity 0 = 1 := by
    rw [coeff]
    have h := rootMultiplicity_mul_X_sub_C_pow (a := (0 : F)) (n := 1) (p := C (-1)) (by simp)
    rw [rootMultiplicity_C] at h
    simpa using h
  have jump := rootJump 0 D (by rw [red]; exact pow_ne_zero _ X_ne_zero)
    c u v prod 0 (by rw [coeff]; exact neg_ne_zero.mpr X_ne_zero)
  rw [red, natTrailingDegree_X_pow, Nat.sub_zero, order] at jump
  exact (by decide : ¬ 2 ≤ (1 : ℕ)) jump

end SplitOrder
#print axioms SplitOrder.noBranchSplit
