import Tails
import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

namespace SetupBits
/-- Expected accumulated reward from at most n fresh attempts. -/
def rounds (p u : ℚ) : ℕ → ℚ
  | 0 => 0
  | n+1 => u + (1-p)*rounds p u n

def Limit (s : ℕ → ℚ) (v : ℚ) : Prop :=
  (∀ n, s n ≤ v) ∧ ∀ ε : ℚ, 0 < ε → ∃ N, ∀ n ≥ N, v - s n < ε

theorem gap (p u v : ℚ) (balance : u = p*v) (n : ℕ) :
    v - rounds p u n = (1-p)^n*v := by
  induction n with
  | zero => simp [rounds]
  | succ n ih =>
    rw [rounds, pow_succ]
    linear_combination (1-p) * ih - balance

theorem tailBound (p : ℚ) (hi : p ≤ 1) (n : ℕ) :
    (1 + (n : ℚ)*p) * (1-p)^n ≤ 1 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    have hn : 0 ≤ 1-p := sub_nonneg.mpr hi
    have help : (1 + ((n:ℚ)+1)*p) * (1-p) ≤ 1 + n*p := by
      nlinarith [mul_nonneg (show (0:ℚ) ≤ (n:ℚ)+1 by positivity) (sq_nonneg p)]
    exact le_trans (by rw [← mul_assoc, mul_right_comm]; exact
      mul_le_mul_of_nonneg_right help (pow_nonneg hn n)) ih

theorem mean {p u v : ℚ} (lo : 0 < p) (hi : p ≤ 1) (nn : 0 ≤ v)
    (balance : u = p*v) : Limit (rounds p u) v := by
  have nonneg (n : ℕ) : 0 ≤ (1-p)^n := pow_nonneg (sub_nonneg.mpr hi) n
  refine ⟨fun n => sub_nonneg.mp (by rw [gap _ _ _ balance]; exact mul_nonneg (nonneg n) nn), ?_⟩
  intro ε he
  obtain ⟨N,_,gt⟩ := Retry.Law.exceed (mul_pos lo he) v 0
  refine ⟨N, fun n hn => ?_⟩
  rw [gap _ _ _ balance]
  have big : v < (1+(n:ℚ)*p)*ε := by
    have h := mul_le_mul_of_nonneg_right (show (N:ℚ) ≤ n by exact_mod_cast hn)
      (mul_pos lo he).le
    linarith
  have hp : 0 < 1 + (n:ℚ)*p := by positivity
  apply lt_of_mul_lt_mul_left _ hp.le
  rw [← mul_assoc]
  exact lt_of_le_of_lt (by simpa using
    mul_le_mul_of_nonneg_right (tailBound p hi n) nn) big

end SetupBits
#print axioms SetupBits.mean
