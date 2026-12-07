import ECDLPScheduleSearchCost

namespace Factoring.Aux
/-- Bounded increasing search saturates at the existing natural logarithm. -/
theorem iterF_log_search (b n j : Nat) (hb : 1 < b) :
    iterF (fun _ y => if n < b^(y+1) then y else y+1) 0 j = min j (Nat.log b n) := by
  induction j with
  | zero => simp [iterF]
  | succ j ih =>
      rw [iterF, ih]
      by_cases h : Nat.log b n ≤ j
      · rw [Nat.min_eq_right h,
          ite_eq_left (Nat.lt_pow_succ_log_self hb n),
          Nat.min_eq_right (by omega)]
      · have hj : j+1 ≤ Nat.log b n := by omega
        have hn : n ≠ 0 := by
          intro hz
          subst n
          simp at h
        have hp : b^(j+1) ≤ n := Nat.pow_le_of_le_log hn hj
        rw [Nat.min_eq_left (by omega), ite_eq_right (not_lt_of_ge hp),
          Nat.min_eq_left hj]

namespace Ex
/-- Exact base-two logarithm of scalar zero, using the existing expression operations. -/
def log2E : Ex :=
  .iter 910 911 (.var 0) (.lit 0)
    (.ifLt (.var 0) (pow2 912 (.add (.var 911) (.lit 1)))
      (.var 911) (.add (.var 911) (.lit 1)))

theorem eval_log2E_step (σ : Nat → Nat) (A : Nat → Nat → Nat) (j y : Nat) :
    eval (Function.update (Function.update σ 910 j) 911 y) A
      (.ifLt (.var 0) (pow2 912 (.add (.var 911) (.lit 1)))
        (.var 911) (.add (.var 911) (.lit 1))) =
      (if σ 0 < 2^(y+1) then y else y+1) := by
  rw [eval_ifLt', eval_pow2]
  simp [Ex.eval]

theorem log2E_iter (σ : Nat → Nat) (A : Nat → Nat → Nat) (j : Nat) :
    iterF (fun i y => eval (Function.update (Function.update σ 910 i) 911 y) A
      (.ifLt (.var 0) (pow2 912 (.add (.var 911) (.lit 1)))
        (.var 911) (.add (.var 911) (.lit 1)))) 0 j = min j (Nat.log 2 (σ 0)) := by
  have key := funext fun i => funext fun y => eval_log2E_step σ A i y
  rw [key, iterF_log_search 2 (σ 0) j (by norm_num)]

theorem eval_log2E (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    eval σ A log2E = Nat.log 2 (σ 0) := by
  rw [log2E, eval_iter]
  change iterF _ 0 (σ 0) = _
  rw [log2E_iter, Nat.min_eq_right (Nat.log_le_self 2 (σ 0))]

theorem log2E_bdd (σ : Nat → Nat) (A : Nat → Nat → Nat) {V : Nat}
    (hV : 2*(σ 0+1) ≤ V) : Bdd V σ A log2E := by
  change σ 0 ≤ V ∧ 0 ≤ V ∧ ∀ j < σ 0, _
  refine ⟨by omega, Nat.zero_le _, ?_⟩
  intro j hj
  change Bdd V (Function.update (Function.update σ 910 j) 911 (iterF _ 0 j)) A _
  rw [log2E_iter]
  let y := min j (Nat.log 2 (σ 0))
  let τ := Function.update (Function.update σ 910 j) 911 y
  have h0 : τ 0 = σ 0 := by simp [τ]
  have hy : τ 911 = y := by simp [τ]
  have hyl : y ≤ Nat.log 2 (σ 0) := Nat.min_le_right _ _
  have hyn : y ≤ σ 0 := le_trans hyl (Nat.log_le_self 2 (σ 0))
  have hp : 2^(y+1) ≤ V := calc
    2^(y+1) = 2^y*2 := pow_succ _ _
    _ ≤ 2^(Nat.log 2 (σ 0))*2 := Nat.mul_le_mul_right 2
      (Nat.pow_le_pow_right (by norm_num) hyl)
    _ ≤ (σ 0+1)*2 := Nat.mul_le_mul_right 2 (Nat.pow_log_le_add_one 2 (σ 0))
    _ ≤ V := by omega
  have hadd : Bdd V τ A (.add (.var 911) (.lit 1)) := by
    refine ⟨?_, ?_, ?_⟩
    · change τ 911 ≤ V
      rw [hy]; omega
    · change 1 ≤ V
      omega
    · change τ 911 + 1 ≤ V
      rw [hy]; omega
  change Bdd V τ A _
  apply B_ifLt
  · exact SB.B_var (by rw [h0]; omega)
  · apply B_pow2 hadd (by omega)
    simpa only [Ex.eval, hy] using hp
  · intro _
    exact SB.B_var (by rw [hy]; omega)
  · intro _
    exact hadd

theorem log2E_cost_polynomial (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    cost σ A log2E ≤ (64*(2*(σ 0+1)+1)^3)^dp log2E :=
  cost_le_of_Bdd A log2E σ (log2E_bdd σ A le_rfl)
end Ex
end Factoring.Aux
