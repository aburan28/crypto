import MachineHistoryRecordLoader
import MachineCommandFrame
import MachineTaggedParserFrame
import MachineTaggedAnswerRefinement

/-! Parse a stored record and write its acceptance flag. Explicit array separation and register-footprint premises preserve loop state. -/

namespace Factoring.Aux.Copied.PLib
open Factoring.Aux.Ex
def parseRecord (source input payload output k : ℕ) : Cmd :=
  .seq (nextRecord source input k) (taggedLabelArray input payload output)

theorem parseRecord_cost (source input payload output k : ℕ)
    (hsi : source ≠ input) (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (st : St) :
    let len := st.ar source (st.sc (k+2))
    (Cmd.run (parseRecord source input payload output k) st).2 ≤
      st.sc 3*(105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+
        98+31*st.sc 3+2*st.sc 0*(2*st.sc 3+6)+4*(len-1)+14*(len+1)+28 := by
  have hl := nextRecord_output source input k hsi st
  have hp := taggedLabelArray_cost input payload output hip hpo
    (Cmd.run (nextRecord source input k) st).1
  rw [hl.2.2.2.2.2 0 (by omega), hl.2.2.2.2.2 3 (by omega), hl.1] at hp
  simp only [parseRecord, Cmd.run_seq]
  rw [nextRecord_cost source input k hsi st]
  omega

theorem parseRecord_cursor (source input payload output k : ℕ)
    (hsi : source ≠ input) (hk : (taggedLabelArray input payload output).nvars ≤ k) (st : St) :
    (Cmd.run (parseRecord source input payload output k) st).1.sc (k+2) =
      st.sc (k+2)+(st.ar source (st.sc (k+2))+1) := by
  simp only [parseRecord, Cmd.run_seq]
  rw [Cmd.run_sc_frame_of_nvars_le _ _ _ (by omega)]
  exact (nextRecord_output source input k hsi st).2.2.2.1
end Factoring.Aux.Copied.PLib

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem parseRecord_machineAnswer_decoder (B n source input payload output k : ℕ)
    (hsi : source ≠ input) (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (st : St) (answer : MachineDecompositionAnswer n)
    (hwidth : st.sc 0 = Nat.size B+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = n+1)
    (hlen : st.ar source (st.sc (k+2)) = (encodeParsedMachineOutput answer).length)
    (hm : ∀ j (hj : j < (encodeParsedMachineOutput answer).length),
      decide (st.ar source (st.sc (k+2)+(j+1)) ≠ 0) = (encodeParsedMachineOutput answer)[j]) :
    (Cmd.run (parseRecord source input payload output k) st).1.sc 7 =
      (if (machineAnswerDecoder B n answer).isSome then 1 else 0) := by
  have hl := nextRecord_output source input k hsi st
  simp only [parseRecord, Cmd.run_seq]
  apply taggedLabelArray_machineAnswer_decoder B n input payload output hip hpo _ answer
  · exact (hl.2.2.2.2.2 0 (by omega)).trans hwidth
  · exact (hl.2.2.2.2.2 2 (by omega)).trans hb
  · exact (hl.2.2.2.2.2 3 (by omega)).trans hn
  · exact hl.1.trans hlen
  · intro j hj
    rw [hl.2.1 (j+1) (by rw [hlen]; omega)]
    exact hm j hj
end TensorBoundaryBounds

namespace Factoring.Aux.Copied.PLib
open Factoring.Aux.Ex
theorem parseRecord_frame (source input payload output k : ℕ)
    (hsi : source ≠ input) (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (hvars : (taggedLabelArray input payload output).nvars ≤ k) (st : St) :
    (∀ z, z = 0 ∨ z = 2 ∨ z = 3 →
      (Cmd.run (parseRecord source input payload output k) st).1.sc z = st.sc z) ∧
    (∀ a, a ≠ input → a ≠ payload → a ≠ output →
      (Cmd.run (parseRecord source input payload output k) st).1.ar a = st.ar a) ∧
    (∀ z, k+7 ≤ z → (Cmd.run (parseRecord source input payload output k) st).1.sc z = st.sc z) := by
  have hl := nextRecord_output source input k hsi st
  have hp := taggedLabelArray_frame input payload output hip hpo
    (Cmd.run (nextRecord source input k) st).1
  simp only [parseRecord, Cmd.run_seq]
  refine ⟨?_, ?_, ?_⟩
  · intro z hz
    exact (hp.1 z hz).trans (hl.2.2.2.2.2 z (by rcases hz with rfl | rfl | rfl <;> omega))
  · intro a hai hap hao
    exact (hp.2 a hap hao).trans (hl.2.2.1 a hai)
  · intro z hz
    rw [Cmd.run_sc_frame_of_nvars_le _ _ _ (by omega)]
    exact nextRecord_high_frame source input k z hz st
end Factoring.Aux.Copied.PLib
namespace Factoring.Aux.Copied.PLib
open Factoring.Aux.Ex
def flagRecord (source input payload output flags k : ℕ) : Cmd :=
  .seq (parseRecord source input payload output k) (.wr flags (k+7) 1 7)

theorem run_flagRecord (source input payload output flags k : ℕ)
    (hsi : source ≠ input) (hip : input ≠ payload) (hpo : payload ≠ output)
    (hfi : flags ≠ input) (hfp : flags ≠ payload) (hfo : flags ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k) (st : St) :
    let parsed := Cmd.run (parseRecord source input payload output k) st
    let result := Cmd.run (flagRecord source input payload output flags k) st
    result.1.sc = parsed.1.sc ∧
    result.1.ar = Function.update parsed.1.ar flags
      (Function.update (st.ar flags) (st.sc (k+7)+1) (parsed.1.sc 7)) ∧
    result.2 = parsed.2+2 := by
  have hf := parseRecord_frame source input payload output k hsi hip hpo hk hv st
  simp only [flagRecord, Cmd.run_seq, Cmd.run_wr, St.setAr_sc, St.setAr_ar]
  rw [hf.2.1 flags hfi hfp hfo, hf.2.2 (k+7) (by omega)]
  simp

theorem flagRecord_cost (source input payload output flags k : ℕ)
    (hsi : source ≠ input) (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (st : St) :
    let len := st.ar source (st.sc (k+2))
    (Cmd.run (flagRecord source input payload output flags k) st).2 ≤
      st.sc 3*(105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+
        98+31*st.sc 3+2*st.sc 0*(2*st.sc 3+6)+4*(len-1)+14*(len+1)+30 := by
  have h := parseRecord_cost source input payload output k hsi hip hpo hk st
  simp only [flagRecord, Cmd.run_seq, Cmd.run_wr]
  omega

theorem flagRecord_frame (source input payload output flags k : ℕ)
    (hsi : source ≠ input) (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k) (st : St) :
    (∀ z, z = 0 ∨ z = 2 ∨ z = 3 →
      (Cmd.run (flagRecord source input payload output flags k) st).1.sc z = st.sc z) ∧
    (∀ a, a ≠ input → a ≠ payload → a ≠ output → a ≠ flags →
      (Cmd.run (flagRecord source input payload output flags k) st).1.ar a = st.ar a) ∧
    (∀ z, k+7 ≤ z → (Cmd.run (flagRecord source input payload output flags k) st).1.sc z = st.sc z) ∧
    (Cmd.run (flagRecord source input payload output flags k) st).1.sc (k+2) =
      st.sc (k+2)+(st.ar source (st.sc (k+2))+1) := by
  have hf := parseRecord_frame source input payload output k hsi hip hpo hk hv st
  simp only [flagRecord, Cmd.run_seq, Cmd.run_wr, St.setAr_sc, St.setAr_ar]
  refine ⟨hf.1, ?_, hf.2.2, parseRecord_cursor source input payload output k hsi hv st⟩
  intro a hai hap hao haf
  simpa only [Function.update_of_ne haf] using hf.2.1 a hai hap hao
end Factoring.Aux.Copied.PLib

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem flagRecord_machineAnswer_decoder (B n source input payload output flags k : ℕ)
    (hsi : source ≠ input) (hip : input ≠ payload) (hpo : payload ≠ output)
    (hfi : flags ≠ input) (hfp : flags ≠ payload) (hfo : flags ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (answer : MachineDecompositionAnswer n)
    (hwidth : st.sc 0 = Nat.size B+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = n+1)
    (hlen : st.ar source (st.sc (k+2)) = (encodeParsedMachineOutput answer).length)
    (hm : ∀ j (hj : j < (encodeParsedMachineOutput answer).length),
      decide (st.ar source (st.sc (k+2)+(j+1)) ≠ 0) = (encodeParsedMachineOutput answer)[j]) :
    (Cmd.run (flagRecord source input payload output flags k) st).1.ar flags (st.sc (k+7)+1) =
      (if (machineAnswerDecoder B n answer).isSome then 1 else 0) := by
  have h := run_flagRecord source input payload output flags k hsi hip hpo hfi hfp hfo hk hv st
  rw [h.2.1]
  simp only [Function.update_self]
  exact parseRecord_machineAnswer_decoder B n source input payload output k hsi hip hpo hk
    st answer hwidth hb hn hlen hm
end TensorBoundaryBounds
