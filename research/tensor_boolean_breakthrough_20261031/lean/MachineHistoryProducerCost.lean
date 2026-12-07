import MachineHistoryProducerHeader
import MachineHistoryProducerBudget

/-! Source-execution cost contracts. Input representation and scheduling premises remain explicit; adaptive input generation and complete bit execution are separate obligations. -/

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L77 ECDLP.L78 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied Factoring.Aux.Copied.PLib
open scoped BigOperators
theorem produceHistory_uniform_cost (n stream stage history k l h N : ℕ) (c : Cmd)
    (xs : ℕ → Inst) (T : ℕ → ℕ) (hkeep : Keep c)
    (ho : ∀ j < N, Orc c (startingMemory (encB (xs j))) (encB (xs j)).length
      (Zc (n+1) (xs j)) (okInst (n+1) (xs j)) (T j))
    (hne : 2 ≠ history) (hh0 : history ≠ 0) (hs0 : stage ≠ 0)
    (hss : stream ≠ stage) (hhs : history ≠ stage)
    (hstream0 : stream ≠ 0) (hstreamh : stream ≠ history)
    (ha : (drvZ (n+1) c).narrs ≤ history) (has : (drvZ (n+1) c).narrs ≤ stream)
    (hv : (drvZ (n+1) c).nvars ≤ k+2) (hk : 9 ≤ k+2)
    (hkl : k+7 ≤ l) (hlh : l+9 < h)
    (st : St) (ino : ℕ → ℕ)
    (hcount : st.ar stream 0 = N) (hstart : ino 0 = 1)
    (htail : ∀ b, st.ar 0 0 < b → st.ar 0 b = 0)
    (hin : ∀ j < N, ino (j+1) = ino j + ((encB (xs j)).length+1))
    (hlen : ∀ j < N, st.ar stream (ino j) = (encB (xs j)).length)
    (hbits : ∀ j < N, ∀ b (hb : b < (encB (xs j)).length),
      decide (st.ar stream (ino j+(b+1)) ≠ 0) = (encB (xs j))[b])
    (M D : ℕ) (hinit : st.ar 0 0 ≤ M)
    (hL : ∀ j < N, (encB (xs j)).length ≤ M)
    (hD : ∀ j < N, drvBound (n+1) (encB (xs j)).length (T j) ≤ D) :
    (Cmd.run (produceHistory (n+1) stream stage history k l h c) st).2 ≤
      N*(2*D+31*M+83)+11 := by
  have hc := produceHistory_cost n stream stage history k l h N c xs T hkeep ho
    hne hh0 hs0 hss hhs hstream0 hstreamh ha has hv hk hkl hlh st ino
    hcount hstart htail hin hlen hbits
  have hold : ∀ j < N,
      (if j=0 then st.ar 0 0 else (encB (xs (j-1))).length) ≤ M := by
    intro j hj
    split_ifs with hz
    · exact hinit
    · exact hL (j-1) (by omega)
  have hout : ∀ j < N,
      (encodeParsedMachineOutput (parsedLexLeast n (xs j))).length ≤
        (n+1)*((encB (xs j)).length+1)+1 := by
    intro j _
    rw [encodeParsedMachineOutput_parsedLexLeast]
    exact encOut_lexLeast_length_le _ _
  exact hc.trans (producer_uniform_sum_budget (n+1) M N D
    (fun j => (encB (xs j)).length)
    (fun j => if j=0 then st.ar 0 0 else (encB (xs (j-1))).length) T
    (fun j => (encodeParsedMachineOutput (parsedLexLeast n (xs j))).length)
    hL hold hout hD)
end TensorBoundaryBounds
