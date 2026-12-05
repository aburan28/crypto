import Mathlib.Tactic

/-!
Algebraic obligations for Protocol 011.  These results certify the
target-elimination identity, projective scaling, and pair-line soundness. They
do not certify the Riemann--Roch completeness bridge, finite RREF code,
measured witnesses, or any ECDLP complexity claim.
-/

namespace DualPairLines

variable {R : Type*} [CommRing R]

def rawEval (r s a1 a2 b0 b1 x y : R) : R :=
  (s * b0 + s * r * b1 - a1 * r - a2 * r ^ 2) +
    a1 * x + a2 * x ^ 2 - (b0 + b1 * x) * y

def dualEval (r s a1 a2 b0 b1 x y : R) : R :=
  (x - r) * a1 + (x ^ 2 - r ^ 2) * a2 +
    (s - y) * b0 + (s * r - x * y) * b1

theorem eliminate_target_coefficient
    (r s a1 a2 b0 b1 x y : R) :
    rawEval r s a1 a2 b0 b1 x y =
      dualEval r s a1 a2 b0 b1 x y := by
  simp [rawEval, dualEval]
  ring

theorem projective_scale
    (c r s a1 a2 b0 b1 x y : R) :
    dualEval r s (c * a1) (c * a2) (c * b0) (c * b1) x y =
      c * dualEval r s a1 a2 b0 b1 x y := by
  simp [dualEval]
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

#print axioms eliminate_target_coefficient
#print axioms projective_scale
#print axioms line_parameter_sound
#print axioms pair_line_parameter_sound

end DualPairLines
