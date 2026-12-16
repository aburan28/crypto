import Positions
import Mathlib.RingTheory.Derivation.Basic

namespace InvariantForm
open LiftMean WeierstrassCurve.Affine
variable {F K : Type} [Field F] [Field K] [Algebra F K] (D : Derivation F K K)

/-- Differentiate the secant equation after cancelling the difference of
the abscissae in the two cubic equations. -/
private theorem secantRate {A B x z y w r s m : K}
    (hx : y^2 = x^3 + A*x + B) (hz : w^2 = z^3 + A*z + B) (ne : x - z ≠ 0)
    (dx : D x = y*r) (dy : 2*D y = (3*x^2 + A)*r)
    (dz : D z = w*s) (dw : 2*D w = (3*z^2 + A)*s)
    (line : (x-z)*m = y-w) :
    2*D m = (x - (m^2 - x - z))*r + (z - (m^2 - x - z))*s := by
  have chord : m*(y+w) = x^2 + x*z + z^2 + A := by
    apply mul_left_cancel₀ ne
    linear_combination (y+w)*line + hx - hz
  have left : 3*x^2 + A - 2*m*y = (x-z)*(x - (m^2 - x - z)) := by
    linear_combination m*line - chord
  have right : 3*z^2 + A - 2*m*w = (z-x)*(z - (m^2 - x - z)) := by
    linear_combination -m*line - chord
  have rate := congrArg D line
  simp only [D.leibniz, smul_eq_mul, map_sub, dx, dz] at rate
  apply mul_left_cancel₀ ne
  linear_combination 2*rate + dy - dw + r*left - s*right

/-- Differentiate the tangent equation directly. This avoids cancelling a
difference of abscissae that is zero in this case. -/
private theorem tangentRate {A x y r m : K} (dA : D A = 0) (ny : y ≠ 0)
    (dx : D x = y*r) (dy : 2*D y = (3*x^2 + A)*r)
    (line : (2*y)*m = 3*x^2 + A) :
    2*D m = (x - (m^2 - x - x))*r + (x - (m^2 - x - x))*r := by
  have d2 : D 2 = 0 := by simpa only [Nat.cast_ofNat] using D.map_natCast 2
  have d3 : D 3 = 0 := by simpa only [Nat.cast_ofNat] using D.map_natCast 3
  have rate := congrArg D line
  simp only [D.leibniz, smul_eq_mul, map_add, pow_two, d2, d3, dA, dx] at rate
  apply mul_left_cancel₀ ny
  linear_combination rate - m*dy + m*r*line

variable [DecidableEq K]

/-- Twice the derivative of a nonvertical slope, in terms of the two
invariant velocities and the abscissa of the sum. -/
theorem slopeRate (A B : K) (dA : D A = 0) (two : (2 : K) ≠ 0)
    (x z y w r s : K) (hx : y^2 = x^3 + A*x + B) (hz : w^2 = z^3 + A*z + B)
    (hn : ¬ (x = z ∧ y = -w)) (dx : D x = y*r) (dy : 2*D y = (3*x^2 + A)*r)
    (dz : D z = w*s) (dw : 2*D w = (3*z^2 + A)*s) :
    let m := (primary A B).slope x z y w
    2*D m = (x - (m^2 - x - z))*r + (z - (m^2 - x - z))*s := by
  by_cases same : x = z
  · subst z
    have notOpp : y ≠ -w := fun e => hn ⟨rfl, e⟩
    have yw := (sq_eq_sq_iff_eq_or_eq_neg.mp (hx.trans hz.symm)).resolve_right notOpp
    subst w
    have ny : y ≠ 0 := fun h => notOpp (by rw [h, neg_zero])
    have rs := mul_left_cancel₀ ny (dx.symm.trans dz)
    subst s
    apply tangentRate D dA ny dx dy
    have nv : y ≠ (primary A B).negY x y := by simpa [primary, negY] using notOpp
    rw [slope_of_Y_ne rfl nv]
    simp only [primary, negY, zero_mul, mul_zero, add_zero, sub_zero, sub_neg_eq_add, ← two_mul]
    exact mul_div_cancel₀ _ (mul_ne_zero two ny)
  · apply secantRate D hx hz (sub_ne_zero.mpr same) dx dy dz dw
    rw [slope_of_X_ne same]
    exact mul_div_cancel₀ _ (sub_ne_zero.mpr same)

end InvariantForm
#print axioms InvariantForm.slopeRate
