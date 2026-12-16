import Growth
import Population
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

noncomputable section
namespace WordEnergy
open IntervalClip (n W)

/-- The product in natural numbers is truncated when the alphabet is small. -/
theorem active (f : ℕ) (hf : 9 ≤ (f : ℚ)) : (J f : ℚ) = IntervalClip.J f := by
  have hf' : 9 ≤ f := by exact_mod_cast hf
  simp only [J, IntervalClip.J, Nat.cast_mul, Nat.cast_sub (show 2 ≤ f by omega),
    Nat.cast_sub (show 4 ≤ f by omega), Nat.cast_sub (show 5 ≤ f by omega),
    Nat.cast_sub (show 6 ≤ f by omega), Nat.cast_sub (show 7 ≤ f by omega),
    Nat.cast_sub (show 8 ≤ f by omega)]
  norm_num

def full (f : ℕ) (z : ℚ) := (J f : ℚ)^2 / n f z
def clipped (f : ℕ) (h z : ℚ) := if h ≤ (f : ℚ) then W h z else full f z

theorem pos (x z : ℚ) (hx : 0 ≤ x) (hz : 0 ≤ z) : 0 < n x z := by
  unfold n
  positivity

theorem fullEq (f : ℕ) (z : ℚ) (hf : 9 ≤ (f : ℚ)) : full f z = W f z := by
  rw [full, active f hf, W]

theorem limits (f : ℕ) {h z : ℚ} (hh : 32 ≤ h) (hz : 0 ≤ z) :
    0 ≤ clipped f h z ∧ clipped f h z ≤ full f z ∧
    clipped f h z * (f : ℚ)^7 ≤ full f z * h^7 ∧ clipped f h z ≤ W h z := by
  have h9 : 9 ≤ h := by linarith
  have ph := pos h z (by linarith) hz
  have hw : 0 ≤ W h z := div_nonneg (sq_nonneg _) ph.le
  have fw : 0 ≤ full f z := div_nonneg (sq_nonneg _) (pos f z (by positivity) hz).le
  unfold clipped
  split
  · rename_i hi
    rw [fullEq f z (h9.trans hi)]
    exact ⟨hw, (IntervalClip.clipping h9 hi hz).1, (IntervalClip.clipping h9 hi hz).2, le_rfl⟩
  · rename_i hi
    have lo := le_of_not_ge hi
    refine ⟨fw, le_rfl, mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) lo 7) fw, ?_⟩
    by_cases hf : 9 ≤ (f : ℚ)
    · rw [fullEq f z hf]
      exact (IntervalClip.clipping hf lo hz).1
    · have hf' : f < 9 := by exact_mod_cast (lt_of_not_ge hf)
      have j : J f = 0 := by rw [J, Nat.sub_eq_zero_of_le (show f ≤ 8 by omega), mul_zero]
      simpa [full, j] using hw

end WordEnergy
