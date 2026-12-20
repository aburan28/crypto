import IntervalOrder
import Mathlib.Algebra.Polynomial.Bivariate

noncomputable section
namespace FixedResultant
open Polynomial

variable {R : Type} [CommRing R]

/-- Exchange the outer variable and the variable in the coefficients. -/
def flipXY : Polynomial R[X] →+* Polynomial R[X] :=
  Bivariate.swap.toRingEquiv.toRingHom

theorem flipFlip (f : Polynomial R[X]) : flipXY (flipXY f) = f :=
  Bivariate.swap_swap_apply f

/-- The coefficient table is transposed, including zero rows and columns. -/
theorem flipCoeff (f : Polynomial R[X]) (i j : ℕ) :
    ((flipXY f).coeff i).coeff j = (f.coeff j).coeff i := by
  induction f using Polynomial.induction_on' with
  | add p q hp hq => rw [map_add, coeff_add, coeff_add, hp, hq, coeff_add, coeff_add]
  | monomial k a =>
    change ((Bivariate.swap (monomial k a)).coeff i).coeff j = _
    rw [Bivariate.swap_monomial, coeff_mul_C, coeff_map, coeff_C_mul_X_pow, coeff_monomial]
    by_cases e : k = j
    · subst j; simp
    · simp [e, Ne.symm e]

/-- A uniform bound on all coefficient degrees is exactly the outer degree
bound after exchanging the variables. This includes the zero polynomial. -/
theorem flipWidth (f : Polynomial R[X]) (n : ℕ) :
    (flipXY f).natDegree ≤ n ↔ ∀ i, (f.coeff i).natDegree ≤ n := by
  constructor
  · intro h i
    refine natDegree_le_iff_coeff_eq_zero.mpr fun j hj => ?_
    rw [← flipCoeff, coeff_eq_zero_of_natDegree_lt (h.trans_lt hj), coeff_zero]
  · intro h
    refine natDegree_le_iff_coeff_eq_zero.mpr fun j hj => Polynomial.ext fun i => ?_
    rw [flipCoeff, coeff_eq_zero_of_natDegree_lt ((h i).trans_lt hj), coeff_zero]

end FixedResultant
#print axioms FixedResultant.flipFlip
#print axioms FixedResultant.flipCoeff
#print axioms FixedResultant.flipWidth
