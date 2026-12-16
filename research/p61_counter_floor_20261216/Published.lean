import ConcreteGate
import LookupMatch
import SmallClock

noncomputable section
namespace CounterFloor
open Turing Function ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L71 ECDLP.L76 ECDLP.L77
  ECDLP.L78 ECDLP.L80 ECDLP.L92 ECDLP.L115 ECDLP.L132
open Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- This is the source command used by the published rate proof at r = 6. -/
def command : Cmd := cntTop gate 10 (ccCmd 6 1400)

def front : CostBridge.Front where
  check := gate
  reject := zeroOut
  parse := .loop 0 1 parseBody
  lengthTest := lenCmd 7
  overlong := zeroOut
  prepare := checkC 7
  frame := frameW' 1400

/-- Keep the large branch under a constructor during the substitution. -/
theorem programEq :
    wrapFn command 2 = CostBridge.program front leaf after (cntLong 6 1400) := by
  exact congrArg (fun tail => wrapFn (front.wrap tail) 2) branchMatch

/-- A transition observation for the exact recoder, compiler and simulator.
An arbitrary output is allowed here so the bound covers every halt. -/
def Stops (c : Cmd) (i : Inst) (u : ℕ) (ans : List Bool) : Prop :=
  let m := CostBridge.machine (wrapFn c 2)
  (flip Option.bind m.step)^[u] (some (initList m (ECDLP.enc i))) =
    some (haltList m ans)

def SourceSpec (c : Cmd) : Prop :=
  ∃ B : ℕ → ℕ, (∀ i : Inst,
    outOf ((srcOut c (encB i)).ar 2) = ECDLP109.encCount (ECDLP109.count 7 i) ∧
    srcCost c (encB i) ≤ B (encB i).length) ∧ Subexp B

private theorem combine (g c : Cmd)
    (good : ∃ Tg : ℕ → ℕ, GateSpec Gx g 10 Tg ∧ Subexp Tg)
    (cost : ∃ T : ℕ → ℕ, CCSpec 7 c T ∧ Subexp T) :
    SourceSpec (cntTop g 10 c) := by
  obtain ⟨Tg,okG,bG⟩ := good
  obtain ⟨T,ok,b⟩ := cost
  exact ⟨fun n => Tg n + 21*n + T n + 8, cntTop_out 7 g c 10 T Tg okG ok,
    top_bound_subexp T Tg b bG⟩

/-- Avoid any dependency on the admitted rate statement in the challenge. -/
theorem source : SourceSpec command :=
  combine gate (ccCmd 6 1400) gateSpec (cc_spec 6 (by decide) 1400 le_rfl)

end CounterFloor
#print axioms CounterFloor.programEq
#print axioms CounterFloor.source
