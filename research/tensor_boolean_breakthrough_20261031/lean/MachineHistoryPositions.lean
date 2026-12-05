import MachineHistoryFlagLoop
import MachineAcceptedPositions

/-! Compose actual history decoding with the existing accepted-position scan. Counts and selected indices refine record decoder acceptance; source costs include both commands. -/

namespace Factoring.Aux.Copied.PLib
open Factoring.Aux.Ex
def historyPositions (source input payload output flags positions k : ℕ) : Cmd :=
  .seq (historyFlags source input payload output flags k) (acceptedPositions flags positions)
end Factoring.Aux.Copied.PLib
namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem historyPositions_count (B n source input payload output flags positions k N : ℕ)
    (hpos : flags ≠ positions)
    (hsi : source ≠ input) (hsp : source ≠ payload) (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hfi : flags ≠ input) (hfp : flags ≠ payload) (hfo : flags ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (answers : ℕ → MachineDecompositionAnswer n) (offset : ℕ → ℕ)
    (hwidth : st.sc 0 = Nat.size B+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = n+1)
    (hcount : st.ar source 0 = N) (hstart : offset 0 = 1)
    (hoff : ∀ j < N, offset (j+1) = offset j + ((encodeParsedMachineOutput (answers j)).length+1))
    (hlen : ∀ j < N, st.ar source (offset j) = (encodeParsedMachineOutput (answers j)).length)
    (hbits : ∀ j < N, ∀ b (h : b < (encodeParsedMachineOutput (answers j)).length),
      decide (st.ar source (offset j+(b+1)) ≠ 0) = (encodeParsedMachineOutput (answers j))[b]) :
    (Cmd.run (historyPositions source input payload output flags positions k) st).1.ar positions 0 =
      Nat.count (fun j => (machineAnswerDecoder B n (answers j)).isSome = true) N := by
  have h := historyFlags_output B n source input payload output flags k N
    hsi hsp hso hsf hip hpo hfi hfp hfo hk hv st answers offset
    hwidth hb hn hcount hstart hoff hlen hbits
  simp only [historyPositions, Cmd.run_seq]
  rw [(acceptedPositions_output flags positions hpos
    (Cmd.run (historyFlags source input payload output flags k) st).1).2.1, h.1]
  rw [Nat.count_eq_card_filter_range, Nat.count_eq_card_filter_range]
  congr 1
  apply Finset.filter_congr
  intro j hj
  rw [h.2.1 j (Finset.mem_range.mp hj)]
  cases (machineAnswerDecoder B n (answers j)).isSome <;> simp
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem historyPositions_selected (B n source input payload output flags positions k N : ℕ)
    (hpos : flags ≠ positions)
    (hsi : source ≠ input) (hsp : source ≠ payload) (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hfi : flags ≠ input) (hfp : flags ≠ payload) (hfo : flags ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (answers : ℕ → MachineDecompositionAnswer n) (offset : ℕ → ℕ)
    (hwidth : st.sc 0 = Nat.size B+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = n+1)
    (hcount : st.ar source 0 = N) (hstart : offset 0 = 1)
    (hoff : ∀ j < N, offset (j+1) = offset j + ((encodeParsedMachineOutput (answers j)).length+1))
    (hlen : ∀ j < N, st.ar source (offset j) = (encodeParsedMachineOutput (answers j)).length)
    (hbits : ∀ j < N, ∀ b (h : b < (encodeParsedMachineOutput (answers j)).length),
      decide (st.ar source (offset j+(b+1)) ≠ 0) = (encodeParsedMachineOutput (answers j))[b]) :
    ∀ i < N, (machineAnswerDecoder B n (answers i)).isSome = true →
      (Cmd.run (historyPositions source input payload output flags positions k) st).1.ar positions
        (Nat.count (fun j => (machineAnswerDecoder B n (answers j)).isSome = true) i+1) = i+1 := by
  have h := historyFlags_output B n source input payload output flags k N
    hsi hsp hso hsf hip hpo hfi hfp hfo hk hv st answers offset
    hwidth hb hn hcount hstart hoff hlen hbits
  let t := (Cmd.run (historyFlags source input payload output flags k) st).1
  intro i hi hiacc
  have heq (j : ℕ) (hj : j < i) :
      (0 < t.ar flags (j+1)) ↔ (machineAnswerDecoder B n (answers j)).isSome = true := by
    rw [h.2.1 j (lt_trans hj hi)]
    cases (machineAnswerDecoder B n (answers j)).isSome <;> simp
  have he : Nat.count (fun j => 0 < t.ar flags (j+1)) i =
      Nat.count (fun j => (machineAnswerDecoder B n (answers j)).isSome = true) i :=
    le_antisymm (Nat.count_mono_left (fun j hj => (heq j hj).mp))
      (Nat.count_mono_left (fun j hj => (heq j hj).mpr))
  have hp : 0 < t.ar flags (i+1) := by
    rw [h.2.1 i hi, hiacc]
    decide
  have result := (acceptedPositions_output flags positions hpos t).2.2.2 i
    (by rw [h.1]; exact hi) hp
  rw [he] at result
  exact result
end TensorBoundaryBounds

namespace Factoring.Aux.Copied.PLib
open Factoring.Aux.Ex
open scoped BigOperators
theorem historyPositions_cost (source input payload output flags positions k N : ℕ)
    (hsi : source ≠ input) (hsp : source ≠ payload) (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (offset len : ℕ → ℕ)
    (hcount : st.ar source 0 = N) (hstart : offset 0 = 1)
    (hoff : ∀ j < N, offset (j+1) = offset j + (len j+1))
    (hlen : ∀ j < N, st.ar source (offset j) = len j) :
    (Cmd.run (historyPositions source input payload output flags positions k) st).2 ≤
      (∑ j ∈ Finset.range N,
        (st.sc 3*(105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+
          98+31*st.sc 3+2*st.sc 0*(2*st.sc 3+6)+4*(len j-1)+14*(len j+1)+31))+11*N+19 := by
  have hc := historyFlags_cost source input payload output flags k N hsi hsp hso hsf hip hpo hk hv
    st offset len hcount hstart hoff hlen
  have hheader : (Cmd.run (historyFlags source input payload output flags k) st).1.ar flags 0 = N := by
    rw [historyFlags_run source input payload output flags k hsi hip hpo hk hv st]
    simp only [St.setAr_ar, Function.update_self, hcount]
  have hp := acceptedPositions_cost flags positions
    (Cmd.run (historyFlags source input payload output flags k) st).1
  rw [hheader] at hp
  simp only [historyPositions, Cmd.run_seq]
  omega
end Factoring.Aux.Copied.PLib
