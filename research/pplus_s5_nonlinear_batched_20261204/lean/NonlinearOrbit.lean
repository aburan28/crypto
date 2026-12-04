import Init

/-!
# Nonlinear S5 orbit-norm identities

This module formalizes the algebraic parity identity and the exact component
count comparison used by the frozen Prime31 experiment. It does not formalize
the numeric interpolation, transcript replay, or a complete query algorithm.
-/

namespace PPlusS5NonlinearOrbit

/-- Splitting `f = a + u*b` into even and odd parts contracts the two sign
children to `a^2 - u^2*b^2`. -/
theorem parityNormIdentity (a b u : Int) :
    (a + u * b) * (a - u * b) = a * a - (u * u) * (b * b) := by
  calc
    (a + u * b) * (a - u * b) =
        a * a - a * (u * b) + ((u * b) * a - (u * b) * (u * b)) := by
          rw [Int.add_mul, Int.mul_sub, Int.mul_sub]
    _ = a * a - (u * b) * (u * b) := by
          rw [Int.mul_comm (u * b) a]
          simp [Int.sub_eq_add_neg, ← Int.add_assoc]
          rw [Int.add_assoc]
          rw [Int.add_left_neg, Int.add_zero]
    _ = a * a - (u * u) * (b * b) := by
          simp [Int.mul_comm, Int.mul_left_comm]

/-- The frozen parity/Graeffe circuit uses fewer dense field products than the
strong paired-orbit baseline, but is less than a factor two improvement. -/
theorem exactComponentCountBoundary :
    183633490 < 366868738 ∧
      366868738 < 2 * 183633490 ∧
      2 * 183633490 - 366868738 = 398242 := by
  decide

/-- After charging both Horner translations to `D₂(x) = x² - 2`, the ordinary
coordinate parity circuit beats the strongest ordinary paired construction;
avoiding Laurent expansion saves more than a factor 48 in this component. -/
theorem dicksonBasisCountBoundary :
    3815898 < 7449234 ∧
      7449234 < 2 * 3815898 ∧
      48 * 3815898 < 183633490 ∧
      183633490 < 49 * 3815898 := by
  decide

/-- A materialized tensor recurrence with asymptotic factor sixteen cannot
satisfy the protocol's strict factor-below-four admission condition. -/
theorem stateFactorSixteenFailsAdmission : ¬ (16 : Nat) < 4 := by
  decide

#print axioms parityNormIdentity
#print axioms exactComponentCountBoundary
#print axioms dicksonBasisCountBoundary
#print axioms stateFactorSixteenFailsAdmission

end PPlusS5NonlinearOrbit
