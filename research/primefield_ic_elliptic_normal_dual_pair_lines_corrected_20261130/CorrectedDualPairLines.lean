import Mathlib.Tactic

/-!
Algebraic obligations for Protocol 012.  The corrected identity eliminates the
constant coefficient under `F(-T)=0`; the retained control identity uses the
Protocol-011 `F(T)=0` orientation.  These theorems do not certify the
Riemann--Roch bridge, finite implementation, empirical witness sets, runtime,
or an ECDLP complexity claim.
-/

namespace CorrectedDualPairLines

variable {R : Type*} [CommRing R]

/-- Evaluation of `A(x) + B(x)y` after eliminating `A0` with `F(r,-s)=0`. -/
def rawMinusTarget (r s a1 a2 b0 b1 x y : R) : R :=
  (s * b0 + s * r * b1 - a1 * r - a2 * r ^ 2) +
    a1 * x + a2 * x ^ 2 + (b0 + b1 * x) * y

def correctedDual (r s a1 a2 b0 b1 x y : R) : R :=
  (x - r) * a1 + (x ^ 2 - r ^ 2) * a2 +
    (y + s) * b0 + (x * y + r * s) * b1

theorem eliminate_minus_target_coefficient
    (r s a1 a2 b0 b1 x y : R) :
    rawMinusTarget r s a1 a2 b0 b1 x y =
      correctedDual r s a1 a2 b0 b1 x y := by
  simp [rawMinusTarget, correctedDual]
  ring

/-- Protocol 011's retained orientation: `A(x) - B(x)y` with value zero at T. -/
def rawAtTargetControl (r s a1 a2 b0 b1 x y : R) : R :=
  (s * b0 + s * r * b1 - a1 * r - a2 * r ^ 2) +
    a1 * x + a2 * x ^ 2 - (b0 + b1 * x) * y

def orientationControlDual (r s a1 a2 b0 b1 x y : R) : R :=
  (x - r) * a1 + (x ^ 2 - r ^ 2) * a2 +
    (s - y) * b0 + (s * r - x * y) * b1

theorem eliminate_target_control_coefficient
    (r s a1 a2 b0 b1 x y : R) :
    rawAtTargetControl r s a1 a2 b0 b1 x y =
      orientationControlDual r s a1 a2 b0 b1 x y := by
  simp [rawAtTargetControl, orientationControlDual]
  ring

theorem corrected_control_difference
    (r s a1 a2 b0 b1 x y : R) :
    correctedDual r s a1 a2 b0 b1 x y -
        orientationControlDual r s a1 a2 b0 b1 x y =
      (2 : R) * y * b0 + (2 : R) * x * y * b1 := by
  simp [correctedDual, orientationControlDual]
  ring

theorem corrected_projective_scale
    (c r s a1 a2 b0 b1 x y : R) :
    correctedDual r s (c * a1) (c * a2) (c * b0) (c * b1) x y =
      c * correctedDual r s a1 a2 b0 b1 x y := by
  simp [correctedDual]
  ring

def dot4 (u0 u1 u2 u3 v0 v1 v2 v3 : R) : R :=
  u0 * v0 + u1 * v1 + u2 * v2 + u3 * v3

theorem line_parameter_sound
    (u0 u1 u2 u3 v0 v1 v2 v3 w0 w1 w2 w3 t : R)
    (hv : dot4 u0 u1 u2 u3 v0 v1 v2 v3 = 0)
    (hw : dot4 u0 u1 u2 u3 w0 w1 w2 w3 = 0) :
    dot4 u0 u1 u2 u3
      (v0 + t * w0) (v1 + t * w1) (v2 + t * w2) (v3 + t * w3) = 0 := by
  simp [dot4] at hv hw ⊢
  linear_combination hv + t * hw

theorem pair_line_parameter_sound
    (u0 u1 u2 u3 q0 q1 q2 q3 v0 v1 v2 v3 w0 w1 w2 w3 t : R)
    (huv : dot4 u0 u1 u2 u3 v0 v1 v2 v3 = 0)
    (huw : dot4 u0 u1 u2 u3 w0 w1 w2 w3 = 0)
    (hqv : dot4 q0 q1 q2 q3 v0 v1 v2 v3 = 0)
    (hqw : dot4 q0 q1 q2 q3 w0 w1 w2 w3 = 0) :
    dot4 u0 u1 u2 u3
        (v0 + t * w0) (v1 + t * w1) (v2 + t * w2) (v3 + t * w3) = 0 ∧
      dot4 q0 q1 q2 q3
        (v0 + t * w0) (v1 + t * w1) (v2 + t * w2) (v3 + t * w3) = 0 := by
  exact ⟨line_parameter_sound _ _ _ _ _ _ _ _ _ _ _ _ _ huv huw,
    line_parameter_sound _ _ _ _ _ _ _ _ _ _ _ _ _ hqv hqw⟩

#print axioms eliminate_minus_target_coefficient
#print axioms eliminate_target_control_coefficient
#print axioms corrected_control_difference
#print axioms corrected_projective_scale
#print axioms line_parameter_sound
#print axioms pair_line_parameter_sound

end CorrectedDualPairLines
