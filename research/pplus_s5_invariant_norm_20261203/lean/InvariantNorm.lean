import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Tactic.Nlinarith
import Mathlib.Tactic.NormNum

/-!
# Exact growth of symmetric-pair slots

This module formalizes only the arithmetic part of the explicit invariant-ring
count in `research/pplus_s5_invariant_norm_20261203/PROTOCOL.md`. The readable
proof separately establishes that these slots index a basis of the swap-fixed
tensor algebra.
-/

namespace PPlusS5InvariantNorm

open scoped BigOperators

/-- The number `0 + 1 + ... + n`, used for unordered pairs with repetition. -/
def unorderedPairSlots (n : ℕ) : ℕ := ∑ i in Finset.range (n + 1), i

/-- Division-free Gauss formula for the symmetric-pair slot count. -/
theorem unorderedPairSlots_mul_two (n : ℕ) :
    2 * unorderedPairSlots n = n * (n + 1) := by
  rw [mul_comm]
  simpa [unorderedPairSlots, mul_comm] using Finset.sum_range_id_mul_two (n + 1)

/-- Exact adjacent identity: doubling the side length approaches a factor four. -/
theorem unorderedPairSlots_double (n : ℕ) :
    unorderedPairSlots (2 * n) + n = 4 * unorderedPairSlots n := by
  have hn := unorderedPairSlots_mul_two n
  have h2n := unorderedPairSlots_mul_two (2 * n)
  nlinarith

/-- The slot count is at least one half of `n^2`, in division-free form. -/
theorem unorderedPairSlots_quadratic_lower (n : ℕ) :
    n * n ≤ 2 * unorderedPairSlots n := by
  rw [unorderedPairSlots_mul_two]
  nlinarith

/-- The slot count is at most `n^2` for positive `n`, in division-free form. -/
theorem unorderedPairSlots_quadratic_upper (n : ℕ) (hn : 1 ≤ n) :
    2 * unorderedPairSlots n ≤ 2 * (n * n) := by
  rw [unorderedPairSlots_mul_two]
  nlinarith

example : unorderedPairSlots 1 = 1 := by norm_num [unorderedPairSlots]
example : unorderedPairSlots 2 = 3 := by norm_num [unorderedPairSlots]
example : unorderedPairSlots 4 = 10 := by norm_num [unorderedPairSlots]

#print axioms unorderedPairSlots_mul_two
#print axioms unorderedPairSlots_double
#print axioms unorderedPairSlots_quadratic_lower
#print axioms unorderedPairSlots_quadratic_upper

end PPlusS5InvariantNorm
