import IntervalOrder
import Mathlib.RingTheory.Polynomial.Resultant.Basic

noncomputable section
namespace FixedResultant
open Polynomial

variable {R I : Type} [CommRing R]

/-- Dehomogenization of a linear factor. A root at infinity leaves a unit. -/
def factor : Option R → R[X]
  | none => 1
  | some z => X - C z

/-- Evaluation of the homogeneous quadratic, including at infinity. -/
def value (g : R[X]) : Option R → R
  | none => g.coeff 2
  | some z => g.eval z

/-- Keep the left degree equal to the number of slots. Each missing affine
degree contributes the quadratic coefficient, even when that coefficient is zero. -/
theorem fixedProduct [IsDomain R] [Fintype I] (z : I → Option R) (c : R)
    (g : R[X]) (hg : g.natDegree ≤ 2) :
    resultant (C c * ∏ i, factor (z i)) g (Fintype.card I) 2 =
      c^2 * ∏ i, value g (z i) := by
  let f := fun i => factor (z i)
  let pad := fun i => 1 - (f i).natDegree
  have leading : ∏ i, (f i).leadingCoeff ≠ 0 := by
    have monic (i) : (f i).leadingCoeff = 1 := by
      unfold f
      cases z i <;> simp [factor]
    simp [monic]
  have size : Fintype.card I = (∏ i, f i).natDegree + ∑ i, pad i := by
    rw [natDegree_prod' _ _ leading, ← Finset.sum_add_distrib]
    have each (i) : (f i).natDegree + pad i = 1 := by
      unfold pad f
      cases z i <;> simp [factor]
    simp [each]
  rw [resultant_C_mul_left, size, resultant_add_left_deg _ _ _ _ _ le_rfl,
    pow_mul, neg_one_sq, one_pow, one_mul, ← Finset.prod_pow_eq_pow_sum,
    resultant_prod_left _ _ _ _ leading hg, ← Finset.prod_mul_distrib]
  congr 1
  apply Finset.prod_congr rfl
  intro i _
  unfold pad f
  cases z i <;> simp [factor, value, hg]

end FixedResultant
#print axioms FixedResultant.fixedProduct
