import Cubics
import Mathlib.Data.ZMod.Basic

namespace LiftMean
namespace Checks

local instance : Fact (Nat.Prime 7) := ⟨by decide⟩

/-- The label one is a square, three a nonsquare. -/
theorem signs :
    quadraticChar (ZMod 7) 1 = 1 ∧ quadraticChar (ZMod 7) 3 = -1 := by
  decide +kernel

/-- Nonsingular with square constant term. Count roots for all six scalings
directly, without applying the two-trace identity. -/
theorem squareConstant :
    4 * (1 : ZMod 7)^3 + 27 * 1^2 ≠ 0 ∧
    trace (cubic (1 : ZMod 7) 1) = 3 ∧ trace (dual (1 : ZMod 7) 1) = -3 ∧
    (∑ u ∈ nz (ZMod 7), lifts 1 1 1 u) = 4 ∧
    (∑ u ∈ nz (ZMod 7), lifts 1 1 3 u) = 0 := by
  decide +kernel

/-- The opposite sign for the constant term reverses its zero correction. -/
theorem nonsquareConstant :
    4 * (3 : ZMod 7)^3 + 27 * 3^2 ≠ 0 ∧
    trace (cubic (3 : ZMod 7) 3) = 2 ∧ trace (dual (3 : ZMod 7) 3) = -2 ∧
    (∑ u ∈ nz (ZMod 7), lifts 3 3 1 u) = 6 ∧
    (∑ u ∈ nz (ZMod 7), lifts 3 3 3 u) = 4 := by
  decide +kernel

/-- At B = 0, x ↦ B/x loses the nonzero domain. At x = 1 even the
pointwise character comparison fails. The original cubic is nonsingular. -/
theorem zeroConstant :
    4 * (1 : ZMod 7)^3 + 27 * 0^2 ≠ 0 ∧
    quadraticChar (ZMod 7) 0 = 0 ∧
    (0 / 1 : ZMod 7) ∉ nz (ZMod 7) ∧
    quadraticChar (ZMod 7) (1 * cubic 1 0 1) = 1 ∧
    quadraticChar (ZMod 7) (dual 1 0 (0 / 1)) = 0 := by
  decide +kernel

/-- The two sums can still agree with the numerical prediction in this
excluded case. A pointwise failure alone cannot disprove a sum identity. -/
theorem excludedSums :
    trace (cubic (1 : ZMod 7) 0) = 0 ∧ trace (dual (1 : ZMod 7) 0) = 1 ∧
    (∑ u ∈ nz (ZMod 7), lifts 1 0 1 u) = 4 ∧
    (∑ u ∈ nz (ZMod 7), lifts 1 0 3 u) = 8 := by
  decide +kernel

end Checks
end LiftMean

#print axioms LiftMean.Checks.signs
#print axioms LiftMean.Checks.squareConstant
#print axioms LiftMean.Checks.nonsquareConstant
#print axioms LiftMean.Checks.zeroConstant
#print axioms LiftMean.Checks.excludedSums
