import Mathlib.Algebra.BigOperators.Group.Finset.Basic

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

/-- Appending the next index gives the semantic counting recurrence. -/
theorem unorderedPairSlots_succ (n : ℕ) :
    unorderedPairSlots (n + 1) = unorderedPairSlots n + (n + 1) := by
  simpa [unorderedPairSlots] using Finset.sum_range_succ (fun i : ℕ => i) (n + 1)

/-- Division-free Gauss formula for the symmetric-pair slot count. -/
theorem unorderedPairSlots_mul_two (n : ℕ) :
    2 * unorderedPairSlots n = n * (n + 1) := by
  induction n with
  | zero => decide
  | succ n ih =>
    rw [show Nat.succ n = n + 1 by rfl, unorderedPairSlots_succ, Nat.mul_add, ih]
    calc
      n * (n + 1) + 2 * (n + 1) = (n + 2) * (n + 1) :=
        (Nat.add_mul n 2 (n + 1)).symm
      _ = (n + 1) * (n + 2) := Nat.mul_comm _ _

/-- Exact adjacent identity: doubling the side length approaches a factor four. -/
theorem unorderedPairSlots_double (n : ℕ) :
    unorderedPairSlots (2 * n) + n = 4 * unorderedPairSlots n := by
  have hsq : (2 * n) * (2 * n) = 4 * (n * n) := by
    calc
      (2 * n) * (2 * n) = 2 * (n * (2 * n)) := Nat.mul_assoc 2 n (2 * n)
      _ = 2 * (2 * (n * n)) := by rw [Nat.mul_left_comm n 2 n]
      _ = (2 * 2) * (n * n) := (Nat.mul_assoc 2 2 (n * n)).symm
      _ = 4 * (n * n) := by rfl
  have hlin : 2 * n + 2 * n = 4 * n := by
    calc
      2 * n + 2 * n = (2 + 2) * n := (Nat.add_mul 2 2 n).symm
      _ = 4 * n := by rfl
  have inner : n * n + n = n * (n + 1) := by
    calc
      n * n + n = n * n + n * 1 := by rw [Nat.mul_one]
      _ = n * (n + 1) := (Nat.mul_add n n 1).symm
  have hpoly : (2 * n) * (2 * n + 1) + 2 * n = 4 * (n * (n + 1)) := by
    calc
      (2 * n) * (2 * n + 1) + 2 * n =
          ((2 * n) * (2 * n) + (2 * n) * 1) + 2 * n := by
            rw [Nat.mul_add]
      _ = (2 * n) * (2 * n) + 2 * n + 2 * n := by rw [Nat.mul_one]
      _ = 4 * (n * n) + 2 * n + 2 * n := by rw [hsq]
      _ = 4 * (n * n) + (2 * n + 2 * n) := Nat.add_assoc _ _ _
      _ = 4 * (n * n) + 4 * n := by rw [hlin]
      _ = 4 * (n * n + n) := (Nat.mul_add 4 (n * n) n).symm
      _ = 4 * (n * (n + 1)) := congrArg (fun value => 4 * value) inner
  apply Nat.mul_left_cancel (by decide : 0 < 2)
  calc
    2 * (unorderedPairSlots (2 * n) + n) =
        2 * unorderedPairSlots (2 * n) + 2 * n := Nat.mul_add _ _ _
    _ = (2 * n) * (2 * n + 1) + 2 * n := by
      rw [unorderedPairSlots_mul_two]
    _ = 4 * (n * (n + 1)) := hpoly
    _ = 4 * (2 * unorderedPairSlots n) := by
      rw [unorderedPairSlots_mul_two]
    _ = (4 * 2) * unorderedPairSlots n :=
      (Nat.mul_assoc 4 2 (unorderedPairSlots n)).symm
    _ = (2 * 4) * unorderedPairSlots n := by rw [Nat.mul_comm 4 2]
    _ = 2 * (4 * unorderedPairSlots n) := Nat.mul_assoc 2 4 (unorderedPairSlots n)

/-- The slot count is at least one half of `n^2`, in division-free form. -/
theorem unorderedPairSlots_quadratic_lower (n : ℕ) :
    n * n ≤ 2 * unorderedPairSlots n := by
  rw [unorderedPairSlots_mul_two]
  exact Nat.mul_le_mul_left n (Nat.le_add_right n 1)

/-- The slot count is at most `n^2` for positive `n`, in division-free form. -/
theorem unorderedPairSlots_quadratic_upper (n : ℕ) (hn : 1 ≤ n) :
    2 * unorderedPairSlots n ≤ 2 * (n * n) := by
  rw [unorderedPairSlots_mul_two]
  calc
    n * (n + 1) ≤ n * (n + n) := Nat.mul_le_mul_left n (Nat.add_le_add_left hn n)
    _ = n * n + n * n := Nat.mul_add n n n
    _ = 2 * (n * n) := (Nat.two_mul (n * n)).symm

example : unorderedPairSlots 1 = 1 := by decide
example : unorderedPairSlots 2 = 3 := by decide
example : unorderedPairSlots 4 = 10 := by decide

#print axioms unorderedPairSlots_succ
#print axioms unorderedPairSlots_mul_two
#print axioms unorderedPairSlots_double
#print axioms unorderedPairSlots_quadratic_lower
#print axioms unorderedPairSlots_quadratic_upper

end PPlusS5InvariantNorm
