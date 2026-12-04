import MachineWitnessParserCost
import MachineWitnessBlocks

/-! Whole-array refinement: compiled parser acceptance and accepted output agree with decodeMachineLabels under explicit array representation and scalar contracts. -/

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem indexedLabel_decoder (B width input i : ℕ) (st : St) (bits : List Bool)
    (hk : st.sc 0 = width+1) (hb : st.sc 2 = 2*B)
    (hroom : i*(width+1)+(width+1) ≤ bits.length)
    (hm : ∀ j (hj : j < bits.length), decide (st.ar input (j+1) ≠ 0) = bits[j]) :
    eval (st.setSc 1 i).sc st.ar (indexedLabel 0 1 2 3 4 input 5 6) =
      ((decodeCanonicalLabel B width ((bits.drop (i*(width+1))).take (width+1))).map
        (fun z => z.val+1)).getD 0 := by
  let block := (bits.drop (i*(width+1))).take (width+1)
  have hl : ((bits.drop (i*(width+1))).take (width+1)).length = width+1 := by
    simp only [List.length_take, List.length_drop]
    omega
  change eval (Function.update (st.setSc 1 i).sc 4 (1+i*st.sc 0)) st.ar
    (checkedSizedValue 0 0 2 3 (forwardBits 0 4 input 5 6)) = _
  apply eval_checkedForwardBits_decoder B width 0 0 2 3 4 input 5 6
    (by decide) (by decide) (by decide) (by decide)
  · simpa [St.setSc] using hk
  · simpa only [Function.update_of_ne (show (0:ℕ) ≠ 4 by decide), St.setSc_sc, Function.update_of_ne (show (0:ℕ) ≠ 1 by decide), hl] using hk
  · simpa [St.setSc] using hb
  · intro j hj
    have hj' : j < width+1 := by simpa only [hl] using hj
    have hidx : i*(width+1)+j < bits.length := by omega
    simpa [St.setSc, block, List.getElem_take, List.getElem_drop, hk,
      Nat.add_assoc, Nat.add_comm, Nat.add_left_comm] using hm (i*(width+1)+j) hidx
end TensorBoundaryBounds
namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem guardedLabelArray_decoder (B width arity input output : ℕ) (hne : input ≠ output)
    (st : St) (bits : List Bool)
    (hk : st.sc 0 = width+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = arity)
    (hl : st.ar input 0 = bits.length)
    (hm : ∀ j (hj : j < bits.length), decide (st.ar input (j+1) ≠ 0) = bits[j]) :
    (Cmd.run (guardedLabelArray input output) st).1.sc 7 =
      (if (decodeMachineLabels B width arity bits).isSome then 1 else 0) := by
  classical
  have hblock (hlen : bits.length = arity*(width+1)) (i : ℕ) (hi : i < arity) :
      (0 < eval (st.setSc 1 i).sc st.ar (indexedLabel 0 1 2 3 4 input 5 6)) ↔
        ∃ label, decodeCanonicalLabel B width
          ((bits.drop (i*(width+1))).take (width+1)) = some label := by
    have hroom : i*(width+1)+(width+1) ≤ bits.length := by
      rw [hlen, ← Nat.succ_mul]
      exact Nat.mul_le_mul_right (width+1) (by omega)
    rw [indexedLabel_decoder B width input i st bits hk hb hroom hm]
    cases hd : decodeCanonicalLabel B width ((bits.drop (i*(width+1))).take (width+1)) <;> simp
  have hp : (bits.length = arity*(width+1) ∧ ∀ i < arity,
      0 < eval (st.setSc 1 i).sc st.ar (indexedLabel 0 1 2 3 4 input 5 6)) ↔
      ∃ labels, decodeMachineLabels B width arity bits = some labels := by
    rw [decodeMachineLabels_exists_iff]
    constructor
    · rintro ⟨hlen, hall⟩
      exact ⟨hlen, fun i hi => (hblock hlen i hi).mp (hall i hi)⟩
    · rintro ⟨hlen, hall⟩
      exact ⟨hlen, fun i hi => (hblock hlen i hi).mpr (hall i hi)⟩
  rw [guardedLabelArray_acceptance input output hne st]
  simp only [hl, hk, hn, hp]
  cases hd : decodeMachineLabels B width arity bits <;> simp
end TensorBoundaryBounds
namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem guardedLabelArray_decoded_output (B width arity input output : ℕ) (hne : input ≠ output)
    (st : St) (bits : List Bool) (labels : List (Fin (2*B)))
    (hk : st.sc 0 = width+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = arity)
    (hl : st.ar input 0 = bits.length)
    (hm : ∀ j (hj : j < bits.length), decide (st.ar input (j+1) ≠ 0) = bits[j])
    (hd : decodeMachineLabels B width arity bits = some labels) :
    let final := (Cmd.run (guardedLabelArray input output) st).1
    final.sc 7 = 1 ∧ final.ar output 0 = arity ∧
    (∀ a, a ≠ output → final.ar a = st.ar a) ∧
    ∀ i (hi : i < labels.length), final.ar output (i+1) = (labels[i]).val+1 := by
  have hdlen := decodeMachineLabels_some_lengths B width arity bits labels hd
  have hlen : st.ar input 0 = st.sc 3 * st.sc 0 := by rw [hl, hn, hk, hdlen.1]
  let t := (Cmd.run (comp (labelInputLength input) 7 8) st).1
  have hg := compiled_labelInputLength input st
  have ht0 : t.sc 0 = width+1 := (hg.2.1 0 (by decide) (by decide)).trans hk
  have ht2 : t.sc 2 = 2*B := (hg.2.1 2 (by decide) (by decide)).trans hb
  have ht3 : t.sc 3 = arity := (hg.2.1 3 (by decide) (by decide)).trans hn
  have hta : t.ar = st.ar := hg.2.2.1
  have harr := guardedLabelArray_arrays input output hne st hlen
  have hout := labelArrayLoop_output input output hne t
  have haccept := guardedLabelArray_decoder B width arity input output hne st bits hk hb hn hl hm
  simp only [hd, Option.isSome_some, ite_true] at haccept
  refine ⟨haccept, ?_, ?_, ?_⟩
  · rw [harr]
    exact hout.1.trans ht3
  · intro a ha
    rw [harr]
    exact (hout.2.1 a ha).trans (congrFun hta a)
  · intro i hi
    have hi' : i < arity := by omega
    have hroom : i*(width+1)+(width+1) ≤ bits.length := by
      rw [hdlen.1, ← Nat.succ_mul]
      exact Nat.mul_le_mul_right (width+1) (by omega)
    have hmt : ∀ j (hj : j < bits.length), decide (t.ar input (j+1) ≠ 0) = bits[j] := by
      simpa only [hta] using hm
    rw [harr, hout.2.2 i (by omega), indexedLabel_decoder B width input i t bits ht0 ht2 hroom hmt,
      decodeMachineLabels_some_block B width arity bits labels hd i hi']
    simp [hi]
end TensorBoundaryBounds
