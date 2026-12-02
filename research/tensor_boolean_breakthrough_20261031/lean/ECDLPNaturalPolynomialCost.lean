import ECDLPScheduledPhaseBounds
import Mathlib.Algebra.Polynomial.Eval.Degree
namespace Polynomial
 theorem nat_eval_le_length_power (p : Polynomial Nat) (n : Nat) :
    p.eval n ≤ p.eval 1 * (n+1)^p.natDegree := by
  rw [eval_eq_sum_range, eval_eq_sum_range, Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i hi
  simp only [one_pow, Nat.mul_one]
  apply Nat.mul_le_mul_left
  exact (Nat.pow_le_pow_left (Nat.le_succ n) i).trans
    (Nat.pow_le_pow_right (by omega) (by have := Finset.mem_range.mp hi; omega))
 theorem nat_eval_subexponential (p : Polynomial Nat) (k : Nat) (hk : 1 ≤ k) :
    ∃ C : Nat, ∀ n, p.eval n ≤ C*2^(n/k) := by
  obtain ⟨C, hC⟩ := ECDLP.L80.poly_subexp p.natDegree k hk
  refine ⟨p.eval 1*C, fun n => ?_⟩
  calc
    _ ≤ p.eval 1*(n+1)^p.natDegree := nat_eval_le_length_power p n
    _ ≤ p.eval 1*(C*2^(n/k)) := Nat.mul_le_mul_left _ (hC n)
    _ = _ := by rw [Nat.mul_assoc]
end Polynomial
