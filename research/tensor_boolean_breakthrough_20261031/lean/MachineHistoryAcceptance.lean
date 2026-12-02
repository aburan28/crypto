import MachineHistoryProducerHeader
import MachineHistoryPreparedParser

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem produceHistory_accepted_count (n stream stage history k l h N : ℕ) (c : Cmd)
    (xs : ℕ → Inst) (T : ℕ → ℕ) (hkeep : Keep c)
    (ho : ∀ j < N, Orc c (startingMemory (encB (xs j))) (encB (xs j)).length
      (Zc (n+1) (xs j)) (okInst (n+1) (xs j)) (T j))
    (hne : 2 ≠ history) (hh0 : history ≠ 0) (hs0 : stage ≠ 0)
    (hss : stream ≠ stage) (hhs : history ≠ stage)
    (hstream0 : stream ≠ 0) (hstreamh : stream ≠ history)
    (ha : (drvZ (n+1) c).narrs ≤ history) (has : (drvZ (n+1) c).narrs ≤ stream)
    (hv : (drvZ (n+1) c).nvars ≤ k+2) (hk : 9 ≤ k+2)
    (hkl : k+7 ≤ l) (hlh : l+9 < h)
    (st : St) (ino outo : ℕ → ℕ)
    (hcount : st.ar stream 0 = N) (hstart : ino 0 = 1)
    (hostart : outo 0 = 1)
    (htail : ∀ b, st.ar 0 0 < b → st.ar 0 b = 0)
    (hin : ∀ j < N, ino (j+1) = ino j + ((encB (xs j)).length+1))
    (hout : ∀ j < N, outo (j+1) = outo j +
      ((encodeParsedMachineOutput (parsedLexLeast n (xs j))).length+1))
    (hlen : ∀ j < N, st.ar stream (ino j) = (encB (xs j)).length)
    (hbits : ∀ j < N, ∀ b (hb : b < (encB (xs j)).length),
      decide (st.ar stream (ino j+(b+1)) ≠ 0) = (encB (xs j))[b])
    (B input payload output flags positions pk : ℕ)
    (hpos : flags ≠ positions)
    (hsi : history ≠ input) (hsp : history ≠ payload) (hso : history ≠ output) (hsf : history ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hfi : flags ≠ input) (hfp : flags ≠ payload) (hfo : flags ≠ output)
    (hpk : 4 ≤ pk) (hpv : (taggedLabelArray input payload output).nvars ≤ pk) :
    (Cmd.run (.seq (produceHistory (n+1) stream stage history k l h c)
      (.seq (prepareHistoryParser (Nat.size B+1) (2*B) (n+1))
        (historyPositions history input payload output flags positions pk))) st).1.ar positions 0 =
      Nat.count (fun j => (machineAnswerDecoder B n (parsedLexLeast n (xs j))).isSome = true) N := by
  let t := (Cmd.run (produceHistory (n+1) stream stage history k l h c) st).1
  have hp := produceHistory_output n stream stage history k l h N c xs T hkeep ho
    hne hh0 hs0 hss hhs hstream0 hstreamh ha has hv hk hkl hlh st ino outo
    hcount hstart hostart htail hin hout hlen hbits
  have hc := prepared_historyPositions_count B n history input payload output flags positions pk N
    hpos hsi hsp hso hsf hip hpo hfi hfp hfo hpk hpv t
    (fun j => parsedLexLeast n (xs j)) outo hp.1 hostart hout
    (fun j hj => (hp.2.2.2.2.2 j hj).1)
    (fun j hj => (hp.2.2.2.2.2 j hj).2)
  simpa only [Cmd.run_seq, t] using hc
end TensorBoundaryBounds
