import MachineTaggedAnswerCost
import MachineWitnessParserRefinement
import MachineCollectorBridge

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
/-- Tuple packaging adds no rejection after the strict witness decoder succeeds. -/
theorem machineAnswerDecoder_some_isSome (B n : ℕ) (witness : ParsedMachineWitness (n+1)) :
    (machineAnswerDecoder B n (some witness)).isSome =
      (decodeMachineLabels B (Nat.size B) (n+1) witness.bits).isSome := by
  cases hd : decodeMachineLabels B (Nat.size B) (n+1) witness.bits with
  | none => simp [machineAnswerDecoder, hd]
  | some labels =>
    have hl := (decodeMachineLabels_some_lengths B (Nat.size B) (n+1) witness.bits labels hd).2
    simp [machineAnswerDecoder, hd, tupleOfList?, hl]

/-- The payload parser flag agrees with the collector decoder on a represented some-tag answer. -/
theorem guardedLabelArray_machineAnswer_decoder (B n input output : ℕ) (hne : input ≠ output)
    (st : St) (witness : ParsedMachineWitness (n+1))
    (hk : st.sc 0 = Nat.size B+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = n+1)
    (hl : st.ar input 0 = witness.bits.length)
    (hm : ∀ j (hj : j < witness.bits.length),
      decide (st.ar input (j+1) ≠ 0) = witness.bits[j]) :
    (Cmd.run (guardedLabelArray input output) st).1.sc 7 =
      (if (machineAnswerDecoder B n (some witness)).isSome then 1 else 0) := by
  rw [machineAnswerDecoder_some_isSome]
  exact guardedLabelArray_decoder B (Nat.size B) (n+1) input output hne st witness.bits hk hb hn hl hm
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem taggedLabelArray_cons_decoder (B width arity input payload output : ℕ)
    (hip : input ≠ payload) (hpo : payload ≠ output) (st : St) (bits : List Bool)
    (hk : st.sc 0 = width+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = arity)
    (hl : st.ar input 0 = bits.length+1)
    (hm : ∀ j (hj : j < (true::bits).length),
      decide (st.ar input (j+1) ≠ 0) = (true::bits)[j]) :
    (Cmd.run (taggedLabelArray input payload output) st).1.sc 7 =
      (if (decodeMachineLabels B width arity bits).isSome then 1 else 0) := by
  generalize htstate : (Cmd.run (comp (successfulAnswerTag input) 7 12) st).1 = t
  generalize hustate : (Cmd.run (copyTaggedPayload input payload) t).1 = u
  have hg := compiled_successfulAnswerTag input st
  dsimp only [Wr] at hg
  rw [htstate] at hg
  have hc := copyTaggedPayload_output input payload hip t
  dsimp only at hc
  rw [hustate] at hc
  have ha : t.ar = st.ar := hg.2.2.1
  have h0 : u.sc 0 = width+1 :=
    (hc.1 0 (by decide) (by decide) (by decide) (by decide)).trans
      ((hg.2.1 0 (by decide) (by decide)).trans hk)
  have h2 : u.sc 2 = 2*B :=
    (hc.1 2 (by decide) (by decide) (by decide) (by decide)).trans
      ((hg.2.1 2 (by decide) (by decide)).trans hb)
  have h3 : u.sc 3 = arity :=
    (hc.1 3 (by decide) (by decide) (by decide) (by decide)).trans
      ((hg.2.1 3 (by decide) (by decide)).trans hn)
  have hlen : u.ar payload 0 = bits.length := by
    have h := hc.2.1
    simpa only [ha, hl, Nat.add_sub_cancel] using h
  have hbits : ∀ j (hj : j < bits.length), decide (u.ar payload (j+1) ≠ 0) = bits[j] := by
    intro j hj
    have hj' : j < t.ar input 0-1 := by rw [ha,hl]; omega
    rw [hc.2.2.2 j hj', ha]
    have h := hm (j+1) (by simpa only [List.length_cons, Nat.add_lt_add_iff_right] using hj)
    change decide (st.ar input (j+1+1) ≠ 0) = bits[j] at h
    simpa only [Nat.add_assoc] using h
  have ht : 0 < st.ar input 1 := by
    have h := hm 0 (by simp only [List.length_cons]; omega)
    change decide (st.ar input 1 ≠ 0) = true at h
    exact Nat.pos_of_ne_zero (of_decide_eq_true h)
  have hp : 0 < st.ar input 0 := by omega
  rw [taggedLabelArray_flag, htstate, hustate]
  simp only [hp, ht, and_self, ite_true]
  exact guardedLabelArray_decoder B width arity payload output hpo u bits h0 h2 h3 hlen hbits

theorem taggedLabelArray_machineAnswer_decoder (B n input payload output : ℕ)
    (hip : input ≠ payload) (hpo : payload ≠ output) (st : St)
    (answer : MachineDecompositionAnswer n)
    (hk : st.sc 0 = Nat.size B+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = n+1)
    (hl : st.ar input 0 = (encodeParsedMachineOutput answer).length)
    (hm : ∀ j (hj : j < (encodeParsedMachineOutput answer).length),
      decide (st.ar input (j+1) ≠ 0) = (encodeParsedMachineOutput answer)[j]) :
    (Cmd.run (taggedLabelArray input payload output) st).1.sc 7 =
      (if (machineAnswerDecoder B n answer).isSome then 1 else 0) := by
  cases answer with
  | none =>
    have hz : st.ar input 1 = 0 := by
      simpa [encodeParsedMachineOutput] using hm 0 (by simp [encodeParsedMachineOutput])
    rw [taggedLabelArray_flag]
    simp [hz, machineAnswerDecoder]
  | some witness =>
    rw [machineAnswerDecoder_some_isSome]
    exact taggedLabelArray_cons_decoder B (Nat.size B) (n+1) input payload output hip hpo
      st witness.bits hk hb hn (by simpa [encodeParsedMachineOutput] using hl)
      (by simpa [encodeParsedMachineOutput] using hm)
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem copyTaggedPayload_cons_representation (input payload : ℕ) (hip : input ≠ payload)
    (st : St) (bits : List Bool) (hl : st.ar input 0 = bits.length+1)
    (hm : ∀ j (hj : j < (true::bits).length),
      decide (st.ar input (j+1) ≠ 0) = (true::bits)[j]) :
    let u := (Cmd.run (copyTaggedPayload input payload) st).1
    u.ar payload 0 = bits.length ∧
    ∀ j (hj : j < bits.length), decide (u.ar payload (j+1) ≠ 0) = bits[j] := by
  have hc := copyTaggedPayload_output input payload hip st
  refine ⟨?_, ?_⟩
  · simpa only [hl, Nat.add_sub_cancel] using hc.2.1
  · intro j hj
    rw [hc.2.2.2 j (by rw [hl]; omega)]
    have h := hm (j+1) (by simpa only [List.length_cons, Nat.add_lt_add_iff_right] using hj)
    change decide (st.ar input (j+1+1) ≠ 0) = bits[j] at h
    simpa only [Nat.add_assoc] using h

theorem taggedLabelArray_decoded_output (B width arity input payload output : ℕ)
    (hip : input ≠ payload) (hpo : payload ≠ output) (st : St)
    (bits : List Bool) (labels : List (Fin (2*B)))
    (hk : st.sc 0 = width+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = arity)
    (hl : st.ar input 0 = bits.length+1)
    (hm : ∀ j (hj : j < (true::bits).length),
      decide (st.ar input (j+1) ≠ 0) = (true::bits)[j])
    (hd : decodeMachineLabels B width arity bits = some labels) :
    let final := (Cmd.run (taggedLabelArray input payload output) st).1
    final.sc 7 = 1 ∧ final.ar output 0 = arity ∧
    (∀ a, a ≠ payload → a ≠ output → final.ar a = st.ar a) ∧
    ∀ i (hi : i < labels.length), final.ar output (i+1) = (labels[i]).val+1 := by
  generalize htstate : (Cmd.run (comp (successfulAnswerTag input) 7 12) st).1 = t
  generalize hustate : (Cmd.run (copyTaggedPayload input payload) t).1 = u
  have hg := compiled_successfulAnswerTag input st
  dsimp only [Wr] at hg
  rw [htstate] at hg
  have hc := copyTaggedPayload_output input payload hip t
  dsimp only at hc
  rw [hustate] at hc
  have ha : t.ar = st.ar := hg.2.2.1
  have h0 : u.sc 0 = width+1 :=
    (hc.1 0 (by decide) (by decide) (by decide) (by decide)).trans
      ((hg.2.1 0 (by decide) (by decide)).trans hk)
  have h2 : u.sc 2 = 2*B :=
    (hc.1 2 (by decide) (by decide) (by decide) (by decide)).trans
      ((hg.2.1 2 (by decide) (by decide)).trans hb)
  have h3 : u.sc 3 = arity :=
    (hc.1 3 (by decide) (by decide) (by decide) (by decide)).trans
      ((hg.2.1 3 (by decide) (by decide)).trans hn)
  have hrep := copyTaggedPayload_cons_representation input payload hip t bits
    (by simpa only [ha] using hl) (by simpa only [ha] using hm)
  dsimp only at hrep
  rw [hustate] at hrep
  have hout := guardedLabelArray_decoded_output B width arity payload output hpo u bits labels
    h0 h2 h3 hrep.1 hrep.2 hd
  have hpos : 0 < st.ar input 0 ∧ 0 < st.ar input 1 := by
    have h := hm 0 (by simp only [List.length_cons]; omega)
    change decide (st.ar input 1 ≠ 0) = true at h
    exact ⟨by omega, Nat.pos_of_ne_zero (of_decide_eq_true h)⟩
  rw [taggedLabelArray_success_state input payload output st hpos, htstate, hustate]
  refine ⟨hout.1, hout.2.1, ?_, hout.2.2.2⟩
  intro a hap hao
  exact (hout.2.2.1 a hao).trans ((hc.2.2.1 a hap).trans (congrFun ha a))
end TensorBoundaryBounds
