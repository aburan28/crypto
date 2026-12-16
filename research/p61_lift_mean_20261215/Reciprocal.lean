import Cubics
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.GroupWithZero.Units.Equiv

namespace LiftMean
variable {F : Type*} [Field F] [Fintype F] [DecidableEq F]

private theorem withoutZero (f : F → F) :
    (∑ x ∈ nz F, quadraticChar F (f x)) = -trace f - quadraticChar F (f 0) := by
  rw [nz, Finset.sum_erase_eq_sub (Finset.mem_univ 0), trace, neg_neg]

theorem firstSum (A B : F) :
    (∑ x ∈ nz F, quadraticChar F (cubic A B x)) = -trace (cubic A B) - quadraticChar F B := by
  rw [withoutZero, show cubic A B 0 = B by simp [cubic]]

/-- At nonzero x, the reciprocal substitution introduces a nonzero square. -/
private theorem reciprocal (A B x : F) (hB : B ≠ 0) (hx : x ≠ 0) :
    quadraticChar F x * quadraticChar F (cubic A B x) =
      quadraticChar F (dual A B (B / x)) := by
  have eq : dual A B (B / x) = (B / x^2)^2 * (x * cubic A B x) := by
    unfold dual cubic
    field_simp
    ring
  have h : B / x^2 ≠ 0 := div_ne_zero hB (pow_ne_zero _ hx)
  rw [eq, map_mul, quadraticChar_sq_one' h, one_mul, map_mul]

/-- The dual cubic contributes one at zero because its constant is B². -/
theorem secondSum (A B : F) (hB : B ≠ 0) :
    (∑ x ∈ nz F, quadraticChar F x * quadraticChar F (cubic A B x)) =
      -trace (dual A B) - 1 := by
  calc
    _ = ∑ y ∈ nz F, quadraticChar F (dual A B y) := by
      apply Finset.sum_equiv (Equiv.divLeft₀ B hB)
      · intro x
        simp [nz, hB]
      · intro x hx
        exact reciprocal A B x hB (Finset.mem_erase.mp hx).1
    _ = _ := by
      rw [withoutZero, show dual A B 0 = B^2 by simp [dual], quadraticChar_sq_one' hB]

end LiftMean

#print axioms LiftMean.firstSum
#print axioms LiftMean.secondSum
