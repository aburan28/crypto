import ReadLayout
import ECDLP.L92_Look
import ECDLP.L71_Shift

namespace LiteralLayout
open ECDLP.L92 Factoring.Aux Factoring.Aux.Copied.PLib

def controlTree (offset : ℕ) (probes : List (ℕ × ℕ)) (answer : ℕ) : Cmd :=
  (dtree probes (fun _ => answer)).shift offset

def sampleSize (s : Cmd) : ℕ := SProg.size (CostBridge.whole (wrapFn s 2))

/- Closed controls use one shifted array and constant leaf values. The repeated
probe reads the same cell twice. Some paths through the
resulting tree are impossible, but those instructions still occupy space. -/
set_option maxRecDepth 20000
set_option maxHeartbeats 800000

theorem oneProbe :
    weight (controlTree 1 [(0,1)] 0) = 5 ∧
    sampleSize (controlTree 1 [(0,1)] 0) = 178369 := by decide +kernel

theorem repeatedProbe :
    weight (controlTree 1 [(0,1), (0,1)] 0) = 15 ∧
    sampleSize (controlTree 1 [(0,1), (0,1)] 0) = 182073 := by decide +kernel

/-- Increasing the second offset adds five instructions in each arm. -/
theorem twoProbes :
    weight (controlTree 1 [(0,1), (0,2)] 0) = 25 ∧
    sampleSize (controlTree 1 [(0,1), (0,2)] 0) = 182083 := by decide +kernel

/-- Changing every leaf from zero to one increases the full size at fixed weight. -/
theorem changedLeaves :
    weight (controlTree 1 [(0,1), (0,2)] 1) = 25 ∧
    sampleSize (controlTree 1 [(0,1), (0,2)] 1) = 182615 := by decide +kernel

end LiteralLayout
#print axioms LiteralLayout.oneProbe
#print axioms LiteralLayout.repeatedProbe
#print axioms LiteralLayout.twoProbes
#print axioms LiteralLayout.changedLeaves
