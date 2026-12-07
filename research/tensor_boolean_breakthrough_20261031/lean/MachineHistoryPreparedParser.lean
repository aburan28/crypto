import MachineHistoryPositions

namespace Factoring.Aux.Copied.PLib
def prepareHistoryParser (width limit count : ℕ) : Cmd :=
  .seq (.setK 0 width) (.seq (.setK 2 limit) (.setK 3 count))

theorem prepareHistoryParser_run (width limit count : ℕ) (st : St) :
    Cmd.run (prepareHistoryParser width limit count) st =
      (((st.setSc 0 width).setSc 2 limit).setSc 3 count, 5) := by
  simp only [prepareHistoryParser, Cmd.run_seq, Cmd.run_setK]
end Factoring.Aux.Copied.PLib

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem prepared_historyPositions_count (B n source input payload output flags positions k N : ℕ)
    (hpos : flags ≠ positions)
    (hsi : source ≠ input) (hsp : source ≠ payload) (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hfi : flags ≠ input) (hfp : flags ≠ payload) (hfo : flags ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (answers : ℕ → MachineDecompositionAnswer n) (offset : ℕ → ℕ)
    (hcount : st.ar source 0 = N) (hstart : offset 0 = 1)
    (hoff : ∀ j < N, offset (j+1) = offset j + ((encodeParsedMachineOutput (answers j)).length+1))
    (hlen : ∀ j < N, st.ar source (offset j) = (encodeParsedMachineOutput (answers j)).length)
    (hbits : ∀ j < N, ∀ b (h : b < (encodeParsedMachineOutput (answers j)).length),
      decide (st.ar source (offset j+(b+1)) ≠ 0) = (encodeParsedMachineOutput (answers j))[b]) :
    (Cmd.run (.seq (prepareHistoryParser (Nat.size B+1) (2*B) (n+1))
      (historyPositions source input payload output flags positions k)) st).1.ar positions 0 =
      Nat.count (fun j => (machineAnswerDecoder B n (answers j)).isSome = true) N := by
  let t := ((st.setSc 0 (Nat.size B+1)).setSc 2 (2*B)).setSc 3 (n+1)
  have hw : t.sc 0 = Nat.size B+1 := by simp [t, St.setSc_sc, Function.update_apply]
  have hb : t.sc 2 = 2*B := by simp [t, St.setSc_sc, Function.update_apply]
  have hn : t.sc 3 = n+1 := by simp [t, St.setSc_sc, Function.update_apply]
  have result := historyPositions_count B n source input payload output flags positions k N
    hpos hsi hsp hso hsf hip hpo hfi hfp hfo hk hv t answers offset
    hw hb hn hcount hstart hoff hlen hbits
  simpa only [Cmd.run_seq, prepareHistoryParser_run, t] using result
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem prepared_historyPositions_selected (B n source input payload output flags positions k N : ℕ)
    (hpos : flags ≠ positions)
    (hsi : source ≠ input) (hsp : source ≠ payload) (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hfi : flags ≠ input) (hfp : flags ≠ payload) (hfo : flags ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (answers : ℕ → MachineDecompositionAnswer n) (offset : ℕ → ℕ)
    (hcount : st.ar source 0 = N) (hstart : offset 0 = 1)
    (hoff : ∀ j < N, offset (j+1) = offset j + ((encodeParsedMachineOutput (answers j)).length+1))
    (hlen : ∀ j < N, st.ar source (offset j) = (encodeParsedMachineOutput (answers j)).length)
    (hbits : ∀ j < N, ∀ b (h : b < (encodeParsedMachineOutput (answers j)).length),
      decide (st.ar source (offset j+(b+1)) ≠ 0) = (encodeParsedMachineOutput (answers j))[b]) :
    ∀ i < N, (machineAnswerDecoder B n (answers i)).isSome = true →
      (Cmd.run (.seq (prepareHistoryParser (Nat.size B+1) (2*B) (n+1))
      (historyPositions source input payload output flags positions k)) st).1.ar positions
        (Nat.count (fun j => (machineAnswerDecoder B n (answers j)).isSome = true) i+1) = i+1 := by
  let t := ((st.setSc 0 (Nat.size B+1)).setSc 2 (2*B)).setSc 3 (n+1)
  have hw : t.sc 0 = Nat.size B+1 := by simp [t, St.setSc_sc, Function.update_apply]
  have hb : t.sc 2 = 2*B := by simp [t, St.setSc_sc, Function.update_apply]
  have hn : t.sc 3 = n+1 := by simp [t, St.setSc_sc, Function.update_apply]
  have result := historyPositions_selected B n source input payload output flags positions k N
    hpos hsi hsp hso hsf hip hpo hfi hfp hfo hk hv t answers offset
    hw hb hn hcount hstart hoff hlen hbits
  simpa only [Cmd.run_seq, prepareHistoryParser_run, t] using result
end TensorBoundaryBounds

