import FixedProduct

noncomputable section
namespace FixedResultant
open Polynomial

variable {R S : Type} [CommRing R] [CommRing S]

/-- Quadratic in the third abscissa, with the first two held fixed. -/
def tri (a b x y : R) : R[X] :=
  C ((x*y-a)^2 - 4*b*(x+y)) + C (-2*((x*y+a)*(x+y)+2*b)) * X + C ((x-y)^2) * X^2

theorem triDegree (a b x y : R) : (tri a b x y).natDegree ≤ 2 := by
  nontriviality R
  unfold tri
  refine natDegree_add_le_of_degree_le (natDegree_add_le_of_degree_le
    (by rw [natDegree_C]; decide) ?_) ?_
  · exact natDegree_mul_le.trans (by rw [natDegree_C, natDegree_X]; decide)
  · exact natDegree_mul_le.trans (by rw [natDegree_C, natDegree_X_pow])

theorem triMap (φ : R →+* S) (a b x y : R) :
    (tri a b x y).map φ = tri (φ a) (φ b) (φ x) (φ y) := by
  simp [tri, map_ofNat]

theorem triValue (a b x z : R) :
    value (tri (C a) (C b) (C x) (X : R[X])) (some (C z)) = tri a b z x := by
  simp [value, tri, C_ofNat]
  ring

private theorem quadCoeff (a b c : R) (i : ℕ) :
    (C a + C b * X + C c * X^2).coeff i =
      if i = 0 then a else if i = 1 then b else if i = 2 then c else 0 := by
  simp only [coeff_add, coeff_C, coeff_C_mul, coeff_X, coeff_X_pow]
  split_ifs <;> first | omega | simp

theorem triInfinity (a b x : R) :
    value (tri (C a) (C b) (C x) (X : R[X])) none = (X - C x)^2 := by
  rw [value, tri, quadCoeff]
  norm_num
  ring

/-- The coefficients remain quadratic when at most one of the input
abscissas is linear in the parameter and the other is constant. -/
theorem triWidth (a b x y : R[X]) (ha : a.natDegree ≤ 0) (hb : b.natDegree ≤ 0)
    (hx : x.natDegree ≤ 1) (hy : y.natDegree ≤ 1)
    (h : x.natDegree ≤ 0 ∨ y.natDegree ≤ 0) (i : ℕ) :
    ((tri a b x y).coeff i).natDegree ≤ 2 := by
  have xy : (x*y).natDegree ≤ 1 := natDegree_mul_le.trans (by omega)
  have plus := natDegree_add_le_of_degree_le hx hy
  have two : (2 : R[X]).natDegree ≤ 0 := by simp
  have four : (4 : R[X]).natDegree ≤ 0 := by simp
  rw [tri, quadCoeff]
  split_ifs
  · exact natDegree_sub_le_of_le (natDegree_pow_le_of_le 2 (natDegree_sub_le_of_le xy ha))
      (natDegree_mul_le_of_le (natDegree_mul_le_of_le four hb) plus)
  · exact natDegree_mul_le_of_le (natDegree_neg_le_of_le two) (natDegree_add_le_of_le
      (natDegree_mul_le_of_le (natDegree_add_le_of_le xy ha) plus)
      (natDegree_mul_le_of_le two hb))
  · exact natDegree_pow_le_of_le 2 (natDegree_sub_le_of_le hx hy)
  · simp

end FixedResultant
#print axioms FixedResultant.triDegree
#print axioms FixedResultant.triMap
#print axioms FixedResultant.triValue
#print axioms FixedResultant.triInfinity
#print axioms FixedResultant.triWidth
