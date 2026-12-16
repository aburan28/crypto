import Positions
import Mathlib.RingTheory.Derivation.Basic

noncomputable section
namespace InvariantForm
open LiftMean WeierstrassCurve.Affine

variable {F K : Type} [Field F] [Field K] [Algebra F K] (D : Derivation F K K)

def speed (x y : K) := D x / y

variable (A B : K) (dA : D A = 0) (dB : D B = 0)

include dA dB in
/-- Differentiate the short Weierstrass equation at a nonsingular point.
At a zero ordinate both coordinate derivatives vanish, so the field's
division by zero convention still gives the two identities. -/
theorem velocity {x y : K} (h : (primary A B).Nonsingular x y) :
    D x = y * speed D x y ∧ 2 * D y = (3*x^2 + A) * speed D x y := by
  have eq : y^2 = x^3 + A*x + B := by
    simpa [primary, equation_iff] using h.1
  have diff : 2 * (y * D y) = (3*x^2 + A) * D x := by
    simpa [smul_eq_mul, nsmul_eq_mul, dA, dB, add_mul, mul_assoc] using congrArg D eq
  by_cases hy : y = 0
  · subst y
    have nonzero : 3*x^2 + A ≠ 0 := by
      exact Ne.symm (by simpa [primary] using ((primary A B).nonsingular_iff x 0 |>.mp h).2)
    have prod : (3*x^2 + A) * D x = 0 := by simp [← diff]
    have dx := (mul_eq_zero.mp prod).resolve_left nonzero
    simp [speed, dx]
  · constructor
    · rw [speed, mul_div_cancel₀ _ hy]
    · rw [speed, ← mul_div_assoc, ← diff, eq_div_iff hy]
      ring

end InvariantForm
#print axioms InvariantForm.velocity
