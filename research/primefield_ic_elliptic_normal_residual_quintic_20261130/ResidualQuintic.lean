import Mathlib.Tactic

/-!
Algebraic obligations for Protocol 013.  These results certify the corrected
coefficient elimination, elliptic norm factorization, section-to-norm
vanishing, and a supplied linear residual factor. They do not certify the
Riemann--Roch divisor bridge, synthetic-division implementation, measured
witness sets, or an ECDLP complexity claim.
-/

namespace ResidualQuintic

variable {R : Type*} [CommRing R]

def rawMinusTarget (r s a1 a2 b0 b1 x y : R) : R :=
  (s * b0 + s * r * b1 - a1 * r - a2 * r ^ 2) +
    a1 * x + a2 * x ^ 2 + (b0 + b1 * x) * y

def correctedDual (r s a1 a2 b0 b1 x y : R) : R :=
  (x - r) * a1 + (x ^ 2 - r ^ 2) * a2 +
    (y + s) * b0 + (x * y + r * s) * b1

theorem eliminate_minus_target
    (r s a1 a2 b0 b1 x y : R) :
    rawMinusTarget r s a1 a2 b0 b1 x y =
      correctedDual r s a1 a2 b0 b1 x y := by
  simp [rawMinusTarget, correctedDual]
  ring

def normValue (A B C : R) : R := A ^ 2 - C * B ^ 2

theorem norm_factorization (A B C y : R) (hy : y ^ 2 = C) :
    normValue A B C = (A + B * y) * (A - B * y) := by
  rw [← hy]
  simp [normValue]
  ring

theorem section_zero_implies_norm_zero
    (A B C y : R) (hy : y ^ 2 = C) (hsection : A + B * y = 0) :
    normValue A B C = 0 := by
  rw [norm_factorization A B C y hy, hsection]
  ring

theorem supplied_factor_root
    (N D Q root : R)
    (hfactor : N = (root - root) * D * Q) : N = 0 := by
  rw [hfactor]
  ring

section Field

variable {K : Type*} [Field K]

theorem linear_residual_value_zero (q0 q1 : K) (hq1 : q1 ≠ 0) :
    q0 + q1 * (-q0 / q1) = 0 := by
  field_simp
  ring

theorem supplied_linear_residual_sound
    (D q0 q1 : K) (hq1 : q1 ≠ 0) :
    D * (q0 + q1 * (-q0 / q1)) = 0 := by
  rw [linear_residual_value_zero q0 q1 hq1]
  ring

end Field

#print axioms eliminate_minus_target
#print axioms norm_factorization
#print axioms section_zero_implies_norm_zero
#print axioms supplied_factor_root
#print axioms linear_residual_value_zero
#print axioms supplied_linear_residual_sound

end ResidualQuintic
