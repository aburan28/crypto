import LastLevels
import ReadLayout
import Placement

namespace LiteralLayout
open ECDLP.L77 ECDLP.L92 ECDLP.L115 ECDLP.L132 Factoring.Aux
  Factoring.Aux.Copied.PLib CostBridge

/-- Index of the final tree in the dispatcher, one below the threshold. -/
def topIndex : ℕ := 54698721961685319700451426303

theorem indexFacts :
    T1 6 = topIndex + 1 ∧ 2 ≤ topIndex ∧
    2^107 < 1410 * (3*topIndex-1) ∧ 7*topIndex+106 = 382891053731797237903159984227 := by
  have t : CostBridge.threshold = T1 6 := CostBridge.finite.1
  rw [← t]
  decide

/-- All declared names, including the recoding and terminal labels. -/
theorem names (r : SProg) : Fintype.card (ΛR r) = r.size + 7 := by
  simp only [ΛR, Fintype.card_sum, Fintype.card_fin]

theorem layout (g : Cmd) (flag : ℕ) :
    1410 * (3*topIndex-1) * 2^(7*topIndex-2) ≤
      (whole (wrapFn (cntTop g flag (ccCmd 6 1400)) 2)).size := by
  have h := inside g flag
  rw [indexFacts.1] at h
  exact (finalLevels topIndex indexFacts.2.1 (tabCnt 7 topIndex)).trans
    ((lastTree topIndex).trans (h.trans (compiled _)))

private theorem power (n : ℕ) (many : 2 ≤ n) (big : 2^107 < 1410 * (3*n-1)) :
    2^(7*n+105) < 1410 * (3*n-1) * 2^(7*n-2) := by
  rw [show 7*n+105 = 107 + (7*n-2) by omega, pow_add]
  exact Nat.mul_lt_mul_of_pos_right big (by positivity)

/-- An injective fixed-width code must name every declared label. -/
theorem widthOf (r : SProg) (d w : ℕ) (hs : 2^d < r.size) (code : ΛR r → Fin (2^w))
    (inj : Function.Injective code) : d + 1 ≤ w := by
  have h := Fintype.card_le_of_injective code inj
  rw [names, Fintype.card_fin] at h
  by_contra! bad
  have le : (2 : ℕ)^w ≤ 2^d := Nat.pow_le_pow_right (by decide) (by omega)
  omega

/-- Fixed-width indices for the explicit seven-letter program. No execution
or gate outcomes enter the bound. -/
theorem labelWidth (g : Cmd) (flag w : ℕ)
    (code : ΛR (whole (wrapFn (cntTop g flag (ccCmd 6 1400)) 2)) → Fin (2^w))
    (inj : Function.Injective code) : 382891053731797237903159984227 ≤ w := by
  have sz := (power topIndex indexFacts.2.1 indexFacts.2.2.1).trans_le (layout g flag)
  rw [← indexFacts.2.2.2]
  exact widthOf _ _ w sz code inj

end LiteralLayout
#print axioms LiteralLayout.layout
#print axioms LiteralLayout.labelWidth
