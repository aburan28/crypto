import Triangle

namespace FixedResultant
open LiftMean Polynomial
variable {K : Type} [Field K]

/-- A repeated root of the cubic would make the affine point (z,0) singular. -/
theorem curveSimple (a b : K) [(primary a b).IsElliptic] (z : K)
    (root : z^3 + a*z + b = 0) : 3*z^2 + a ≠ 0 := by
  have smooth : (primary a b).Nonsingular z 0 := by
    rw [← WeierstrassCurve.Affine.equation_iff_nonsingular]
    simpa [WeierstrassCurve.Affine.equation_iff, primary] using root.symm
  exact Ne.symm (by simpa [primary] using ((primary a b).nonsingular_iff z 0 |>.mp smooth).2)

/-- If the quadratic and linear terms both vanish, the abscissae
coincide at a branch point. Simplicity keeps the constant term nonzero. -/
theorem triNonzero (a b x y : K) (odd : (4 : K) ≠ 0)
    (simple : ∀ z : K, z^3 + a*z + b = 0 → 3*z^2 + a ≠ 0) :
    tri a b x y ≠ 0 := by
  intro zero
  have diagonal : (x - y)^2 = 0 := by
    have h : (tri a b x y).coeff 2 = 0 := by rw [zero, coeff_zero]
    rw [tri, coeff_add, coeff_add, coeff_C, coeff_C_mul, coeff_C_mul, coeff_X, coeff_X_pow] at h
    simpa using h
  have eq := sub_eq_zero.mp (sq_eq_zero_iff.mp diagonal)
  subst y
  have mid : (tri a b x x).coeff 1 = -(4*(x^3 + a*x + b)) := by
    rw [tri, coeff_add, coeff_add, coeff_C, coeff_C_mul, coeff_C_mul, coeff_X, coeff_X_pow]
    norm_num
    ring
  rw [zero, coeff_zero, eq_neg_iff_add_eq_zero, zero_add] at mid
  have root := (mul_eq_zero.mp mid).resolve_left odd
  have last : (tri a b x x).coeff 0 = (3*x^2 + a)^2 - 8*x*(x^3 + a*x + b) := by
    rw [tri, coeff_add, coeff_add, coeff_C, coeff_C_mul, coeff_C_mul, coeff_X, coeff_X_pow]
    norm_num
    ring
  rw [zero, coeff_zero, root, mul_zero, sub_zero] at last
  exact simple x root (sq_eq_zero_iff.mp last.symm)

end FixedResultant
#print axioms FixedResultant.curveSimple
#print axioms FixedResultant.triNonzero
