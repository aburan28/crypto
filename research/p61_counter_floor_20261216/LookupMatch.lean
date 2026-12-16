import Frames
import ECDLPv2.L132_Final

noncomputable section
namespace CounterFloor
open Factoring.Aux.Copied.PLib ECDLP.L92 ECDLP.L113 ECDLP.L115 ECDLP.L132

/-- The two shift operations agree on every source command, including calls. -/
theorem shiftMatch (o : ℕ) (c : Cmd) : Cmd.shift o c = CostBridge.shift o c := by
  induction c <;> simp_all only [Cmd.shift, CostBridge.shift]

/-- Compare the two recursive selectors before specializing the length. -/
theorem dispatchMatch (f : ℕ → Cmd) (n : ℕ) : dispatch f n = CostBridge.dispatch f n := by
  induction n with
  | zero => rfl
  | succ k ih => rw [dispatch, CostBridge.dispatch, ih]

def leaf (i : ℕ) : Cmd := dtree (probesL i) (tabCnt 7 i)

theorem lookupMatch (o n : ℕ) : (lookCnt 7 n).shift o = CostBridge.lookup o leaf n := by
  change Cmd.shift o (dispatch leaf n) = CostBridge.shift o (CostBridge.dispatch leaf n)
  rw [shiftMatch, dispatchMatch]

theorem thresholdMatch : T1 6 = CostBridge.threshold := by decide

def after : Cmd :=
  .seq (.copy 860 (1400+3)) (.seq (toBitsC 2 (6*CostBridge.threshold+1)) (lenC 2))

/-- The published seven-letter branch has the exact guarded form used by
the compiler cost theorem. The equality leaves the decision trees opaque. -/
theorem branchMatch : cntBr 6 1400 = CostBridge.guard 1400 CostBridge.threshold
    (CostBridge.lookup 1400 leaf) after (cntLong 6 1400) := by
  rw [cntBr, cntShort, cntShortG, thresholdMatch, CostBridge.guard, after]
  exact congrArg (fun d => Cmd.seq (.setK (1400+22) CostBridge.threshold)
    (.ifLt 1400 (1400+22) (.seq d after) (cntLong 6 1400)))
    (lookupMatch 1400 CostBridge.threshold)

end CounterFloor
#print axioms CounterFloor.shiftMatch
#print axioms CounterFloor.dispatchMatch
#print axioms CounterFloor.lookupMatch
#print axioms CounterFloor.thresholdMatch
#print axioms CounterFloor.branchMatch
