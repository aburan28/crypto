import ECDLPLogarithmCost

namespace Factoring.Aux.Ex

/-- Existing logarithm search, truncated to a supplied iteration budget. -/
def log2BudgetE (budget : Nat) : Ex :=
  .iter 910 911 (.ifLt (.var 0) (.lit budget) (.var 0) (.lit budget)) (.lit 0)
    (.ifLt (.var 0) (pow2 912 (.add (.var 911) (.lit 1)))
      (.var 911) (.add (.var 911) (.lit 1)))

theorem eval_log2BudgetE_exact (budget : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) :
    eval σ A (log2BudgetE budget) = min (min (σ 0) budget) (Nat.log 2 (σ 0)) := by
  rw [log2BudgetE, eval_iter]
  change iterF _ 0 (if σ 0 < budget then σ 0 else budget) = _
  rw [log2E_iter]
  by_cases h : σ 0 < budget
  · rw [ite_eq_left h, Nat.min_eq_left (Nat.le_of_lt h)]
  · rw [ite_eq_right h, Nat.min_eq_right (Nat.le_of_not_gt h)]

theorem eval_log2BudgetE (budget : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (h : Nat.log 2 (σ 0) ≤ budget) :
    eval σ A (log2BudgetE budget) = Nat.log 2 (σ 0) := by
  rw [eval_log2BudgetE_exact]
  exact Nat.min_eq_right (le_min (Nat.log_le_self 2 (σ 0)) h)

end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Finset
/-- Shortening an iteration only removes nonnegative body costs. -/
theorem cost_iter_count_mono (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (x y : Nat) (n m i b : Ex) (h : eval σ A n ≤ eval σ A m) :
    cost σ A (.iter x y n i b) + cost σ A m ≤
      cost σ A (.iter x y m i b) + cost σ A n := by
  let f := fun j => cost (Function.update (Function.update σ x j) y
    (iterF (fun k s => eval (Function.update (Function.update σ x k) y s) A b)
      (eval σ A i) j)) A b + 5
  have hs : (∑ j ∈ range (eval σ A n), f j) ≤
      ∑ j ∈ range (eval σ A m), f j :=
    Finset.sum_le_sum_of_subset (Finset.range_subset_range.mpr h)
  change cost σ A n + cost σ A i + 14 + (∑ j ∈ range (eval σ A n), f j) +
      cost σ A m ≤
    cost σ A m + cost σ A i + 14 + (∑ j ∈ range (eval σ A m), f j) + cost σ A n
  omega

theorem log2BudgetE_cost_le (budget : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) :
    cost σ A (log2BudgetE budget) ≤ cost σ A log2E + 8 := by
  have hcount : eval σ A (.ifLt (.var 0) (.lit budget) (.var 0) (.lit budget)) ≤
      eval σ A (.var 0) := by
    change (if σ 0 < budget then σ 0 else budget) ≤ σ 0
    by_cases h : σ 0 < budget
    · rw [ite_eq_left h]
    · rw [ite_eq_right h]
      omega
  have h := cost_iter_count_mono σ A 910 911
    (.ifLt (.var 0) (.lit budget) (.var 0) (.lit budget)) (.var 0) (.lit 0)
    (.ifLt (.var 0) (pow2 912 (.add (.var 911) (.lit 1)))
      (.var 911) (.add (.var 911) (.lit 1))) hcount
  change cost σ A (log2BudgetE budget) + 1 ≤ cost σ A log2E +
    cost σ A (.ifLt (.var 0) (.lit budget) (.var 0) (.lit budget)) at h
  have hc : cost σ A (.ifLt (.var 0) (.lit budget) (.var 0) (.lit budget)) = 9 := by
    simp only [cost, ite_self]
  rw [hc] at h
  omega
end Factoring.Aux.Ex

namespace Factoring.Aux
/-- A polynomial numeric envelope supplies a linear logarithm budget. -/
theorem log_two_le_polynomial_budget (x C n k : Nat)
    (hx : x ≤ C*(n+1)^k) :
    Nat.log 2 x ≤ Nat.log 2 C+1+k*(n+1) := by
  have hc : C ≤ 2^(Nat.log 2 C+1) :=
    (Nat.lt_pow_succ_log_self (by decide : 1 < 2) C).le
  have hn : n+1 ≤ 2^(n+1) := (Nat.lt_two_pow_self (n := n+1)).le
  have hp : x ≤ 2^(Nat.log 2 C+1+k*(n+1)) := calc
    x ≤ C*(n+1)^k := hx
    _ ≤ 2^(Nat.log 2 C+1)*(2^(n+1))^k :=
      Nat.mul_le_mul hc (Nat.pow_le_pow_left hn k)
    _ = 2^(Nat.log 2 C+1+k*(n+1)) := by
      rw [← pow_mul, ← pow_add]
      congr 1
      ring
  calc
    Nat.log 2 x ≤ Nat.log 2 (2^(Nat.log 2 C+1+k*(n+1))) := Nat.log_mono_right hp
    _ = Nat.log 2 C+1+k*(n+1) := Nat.log_pow (by decide : 1 < 2) _

namespace Ex
/-- Instantiate the bounded search at a proved polynomial input envelope. -/
theorem eval_log2BudgetE_of_polynomial (C n k : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (h : σ 0 ≤ C*(n+1)^k) :
    eval σ A (log2BudgetE (Nat.log 2 C+1+k*(n+1))) = Nat.log 2 (σ 0) :=
  eval_log2BudgetE _ σ A (log_two_le_polynomial_budget _ C n k h)
end Ex
end Factoring.Aux


namespace Factoring.Aux.Ex
/-- Truncation never increases the logarithm result beyond its numeric input. -/
theorem eval_log2BudgetE_le_input (budget : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    eval σ A (log2BudgetE budget) ≤ σ 0 := by
  rw [eval_log2BudgetE_exact]
  exact (Nat.min_le_right _ _).trans (Nat.log_le_self 2 (σ 0))

/-- Existing source-cost bound, instantiated at the level argument envelope. -/
theorem log2BudgetE_cost_polynomial (budget R : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (h : σ 0 ≤ 4*R+64) :
    cost σ A (log2BudgetE budget) ≤ (64*(8*R+131)^3)^dp log2E+8 := by
  calc
    _ ≤ cost σ A log2E+8 := log2BudgetE_cost_le budget σ A
    _ ≤ (64*(2*(σ 0+1)+1)^3)^dp log2E+8 :=
      Nat.add_le_add_right (log2E_cost_polynomial σ A) 8
    _ ≤ _ := by
      have harg : 2*(σ 0+1)+1 ≤ 8*R+131 := by omega
      exact Nat.add_le_add_right (Nat.pow_le_pow_left
        (Nat.mul_le_mul_left 64 (Nat.pow_le_pow_left harg 3)) _) 8
end Factoring.Aux.Ex
