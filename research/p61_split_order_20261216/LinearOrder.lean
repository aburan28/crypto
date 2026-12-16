import LocalFactors
import Mathlib.Algebra.Polynomial.Degree.TrailingDegree

namespace SplitOrder
open Polynomial

variable {K : Type} [Field K]

/-- Embedding the coefficient ring preserves the least exponent in the support. -/
theorem unchanged {F : Type} [CommRing F] (f : F[X]) (i : F →+* K)
    (inj : Function.Injective i) :
    (f.map i).natTrailingDegree = f.natTrailingDegree := by
  unfold natTrailingDegree trailingDegree
  rw [support_map_of_injective f inj]

variable [DecidableEq K]

private theorem lineOrder (a b : K) (ne : C a + C b * X ≠ 0) :
    (C a + C b * X).natTrailingDegree = if a = 0 then 1 else 0 := by
  split
  · rename_i h
    rw [h, map_zero, zero_add] at ne ⊢
    rw [natTrailingDegree_mul (left_ne_zero_of_mul ne) X_ne_zero,
      natTrailingDegree_C, natTrailingDegree_X]
  · rename_i h
    apply natTrailingDegree_eq_zero_of_constantCoeff_ne_zero
    simpa using h

/-- Each nonzero line through the origin contributes one to the order.
Repeated factors count separately, including those with proportional coefficients. -/
theorem lineCount {d : ℕ} (P : K[X]) (c : K) (u v : Fin d → K) (ne : P ≠ 0)
    (prod : P = C c * ∏ i, (C (u i) + C (v i) * X)) :
    P.natTrailingDegree = (Finset.univ.filter fun i => u i = 0).card := by
  subst P
  rw [natTrailingDegree_mul (left_ne_zero_of_mul ne) (right_ne_zero_of_mul ne),
    natTrailingDegree_C, zero_add]
  replace ne := right_ne_zero_of_mul ne
  generalize (Finset.univ : Finset (Fin d)) = s at ne ⊢
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    rw [Finset.prod_insert hi] at ne ⊢
    rw [natTrailingDegree_mul (left_ne_zero_of_mul ne) (right_ne_zero_of_mul ne),
      lineOrder _ _ (left_ne_zero_of_mul ne), ih (right_ne_zero_of_mul ne),
      Finset.filter_insert]
    split <;> simp [hi, Nat.add_comm]

end SplitOrder
#print axioms SplitOrder.unchanged
#print axioms SplitOrder.lineCount
