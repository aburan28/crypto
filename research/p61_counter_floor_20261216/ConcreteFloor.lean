import Published
import FrameLength

namespace CounterFloor
open Turing Function ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L71 ECDLP.L76 ECDLP.L77
  ECDLP.L78 ECDLP.L80 ECDLP.L92 ECDLP.L115 ECDLP.L132
open Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- Compare the register observations before instantiating the commands,
so checking the projections never requires evaluating the parser. -/
private theorem delivered (gg parse len prep frm reject failure : Cmd) (s : St) (n : ℕ)
    (ok : let t := CostBridge.next len (CostBridge.next parse (CostBridge.next gg s))
          t.sc 3 ≠ 0 ∧ (CostBridge.next frm (CostBridge.next prep t)).sc 1400 = n) :
    let f : CostBridge.Front := ⟨gg,reject,parse,len,failure,prep,frm⟩
    (f.passed s).sc 3 ≠ 0 ∧ (f.ready s).sc 1400 = n := ok

private theorem generic (gg : Cmd) (l : ℕ → Cmd) (r z c : Cmd)
    (eq : wrapFn c 2 = CostBridge.program
      ⟨gg,zeroOut,.loop 0 1 parseBody,lenCmd 7,zeroOut,checkC 7,frameW' 1400⟩ l r z)
    (a b x y : ℕ) (π : List Bool)
    (g : Gx (CostBridge.modulus,a,b,x,y,π)) (len : π.length ≤ 70)
    (pass : let i : Inst := (CostBridge.modulus,a,b,x,y,π)
            let s := CostBridge.next gg (St.init (encB i))
            s.sc 10 ≠ 0 ∧ Conf i π (CostBridge.next (.loop 0 1 parseBody) s))
    (u : ℕ) (ans : List Bool) (stop : Stops c (CostBridge.modulus,a,b,x,y,π) u ans) :
    CostBridge.minimum + (5*(enc (CostBridge.modulus,a,b,x,y,π)).length-5) ≤ u := by
  let s := CostBridge.next gg (St.init (encB (CostBridge.modulus,a,b,x,y,π)))
  have length := frameLength a b x y π (CostBridge.next (.loop 0 1 parseBody) s)
    g len pass.2
  dsimp only [s] at length
  have flags := delivered gg (.loop 0 1 parseBody) (lenCmd 7) (checkC 7) (frameW' 1400)
    zeroOut zeroOut (St.init (encB (CostBridge.modulus,a,b,x,y,π)))
    (CostBridge.lengthAt a b x y π) length
  dsimp only at flags
  unfold Stops at stop
  rw [eq] at stop
  exact (CostBridge.onWire
      ⟨gg,zeroOut,.loop 0 1 parseBody,lenCmd 7,zeroOut,checkC 7,frameW' 1400⟩ l r z
    a b x y π len pass.1 flags.1 flags.2).2 u ans stop

/-- A bound on every halt. The hypotheses only concern the input. -/
theorem lower (a b x y : ℕ) (π : List Bool)
    (g : Gx (CostBridge.modulus,a,b,x,y,π)) (len : π.length ≤ 70)
    (u : ℕ) (ans : List Bool) (stop : Stops command (CostBridge.modulus,a,b,x,y,π) u ans) :
    CostBridge.minimum + (5*(enc (CostBridge.modulus,a,b,x,y,π)).length-5) ≤ u :=
  generic gate leaf after (cntLong 6 1400) command programEq a b x y π g len
    (gatePass _ g) u ans stop

end CounterFloor
#print axioms CounterFloor.lower
