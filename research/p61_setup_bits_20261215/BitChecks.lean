import Lottery
import Mathlib.Tactic.FinCases

namespace SetupBits.Checks

def unequal (i : Fin 3) : ℚ := i.val + 1

theorem unequalLaw : Law unequal 3 6 (2/3) := by
  apply lottery (by decide) (by norm_num) _ _ (by norm_num) (by norm_num) (by norm_num)
  · rw [Fin.sum_univ_three]
    decide +kernel
  · intro i
    fin_cases i <;> decide +kernel

theorem unequalResults : success unequal 3 = 1/2 ∧
    Limit (rounds (success unequal 3) (width 3 + valid 3 * 2)) 7 ∧
    Limit (rounds (success unequal 3) (chance unequal 3 0)) (1/6) := by
  have h := unequalLaw
  rw [h.passed, validEq (by decide)]
  have h₁ := h.bits
  have h₂ := h.mass 0
  rw [h.passed, validEq (by decide)] at h₁ h₂
  rw [show allowance 3 / (2/3) = 7 by decide +kernel] at h₁
  rw [show unequal 0 = 1 by decide +kernel] at h₂
  exact ⟨by decide +kernel, h₁, h₂⟩

def remCount (i : ℕ) := ((List.range 4).filter fun w => w % 3 == i).length

/-- The remainder map makes the first position twice as likely
before the acceptance test. Normalization cannot repair this. -/
theorem biased :
    [remCount 0,remCount 1,remCount 2] = [2,1,1] ∧
    ((remCount 0 : ℚ) / 4) / ((remCount 0 : ℚ)/4 +
      (remCount 1 : ℚ)/4*2 + (remCount 2 : ℚ)/4*3) = 2/7 ∧
    (2/7 : ℚ) ≠ 1/6 := by
  decide +kernel

theorem endpoints : Coin.cut 0 6 = 0 ∧ Coin.cut 1 6 = 63/64 ∧
    Coin.bits 6 = 63/32 ∧ Coin.tail 6 = 1/64 := by
  decide +kernel

end SetupBits.Checks
#print axioms SetupBits.Checks.unequalLaw
#print axioms SetupBits.Checks.unequalResults
#print axioms SetupBits.Checks.biased
#print axioms SetupBits.Checks.endpoints
