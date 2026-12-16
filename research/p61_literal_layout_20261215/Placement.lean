import Reads
import ECDLPv2.L132_Cc

namespace LiteralLayout
open ECDLP.L92 ECDLP.L115 ECDLP.L132 Factoring.Aux.Copied.PLib

private theorem afterFirst (s t : Cmd) : weight t ≤ weight (.seq s t) := Nat.le_add_left _ _
private theorem beforeSecond (s t : Cmd) : weight s ≤ weight (.seq s t) := Nat.le_add_right _ _
private theorem elseArm (x : ℕ) (s t : Cmd) : weight t ≤ weight (.ifZero x s t) :=
  Nat.le_add_left _ _
private theorem thenArm (x y : ℕ) (s t : Cmd) : weight s ≤ weight (.ifLt x y s t) :=
  Nat.le_add_right _ _

/-- The last tree occurs once in the top dispatch level, regardless of reachability. -/
theorem lastTree (n : ℕ) :
    weight ((dtree (probesL n) (tabCnt 7 n)).shift 1400) ≤
      weight ((lookCnt 7 (n+1)).shift 1400) := by
  rw [lookCnt, dispatch, Cmd.shift]
  refine le_trans ?_ (afterFirst _ _)
  simp only [Cmd.shift, weight]
  exact Nat.le_add_left _ _

/-- Any gate and flag. The statement is about the compiled syntax alone. -/
theorem inside (g : Cmd) (flag : ℕ) :
    weight ((lookCnt 7 (T1 6)).shift 1400) ≤
      weight (cntTop g flag (ccCmd 6 1400)) := by
  unfold cntTop ccCmd cntOra cntBr cntShort cntShortG
  rw [show (6 : ℕ) + 1 = 7 from rfl]
  refine le_trans ?_ (afterFirst _ _)
  refine le_trans ?_ (elseArm _ _ _)
  refine le_trans ?_ (afterFirst _ _)
  refine le_trans ?_ (afterFirst _ _)
  refine le_trans ?_ (elseArm _ _ _)
  refine le_trans ?_ (afterFirst _ _)
  refine le_trans ?_ (afterFirst _ _)
  refine le_trans ?_ (afterFirst _ _)
  refine le_trans ?_ (thenArm _ _ _ _)
  exact beforeSecond _ _

end LiteralLayout
#print axioms LiteralLayout.lastTree
#print axioms LiteralLayout.inside
