import MachineArrayFrame
import MachineCommandFrame
import ECDLPDriverFromState
import MachineHistoryRecordStore
import MachineCollectorBridge

/-! Execute the driver and append its output, including explicit metadata initialization. Input-array encoding and whole history production remain separate costs. -/

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem appendRecord_machineAnswer (n source history k : ℕ) (hne : source ≠ history)
    (st : St) (answer : MachineDecompositionAnswer n)
    (hcode : outOf (st.ar source) = encodeParsedMachineOutput answer) :
    let final := (Cmd.run (appendRecord source history k) st).1
    final.ar history (st.sc (k+2)) = (encodeParsedMachineOutput answer).length ∧
    (∀ b (hb : b < (encodeParsedMachineOutput answer).length),
      decide (final.ar history (st.sc (k+2)+(b+1)) ≠ 0) =
        (encodeParsedMachineOutput answer)[b]) ∧
    final.sc (k+2) = st.sc (k+2)+((encodeParsedMachineOutput answer).length+1) := by
  have hlen : st.ar source 0 = (encodeParsedMachineOutput answer).length := by
    simpa [outOf] using congrArg List.length hcode
  have h := appendRecord_output source history k hne st
  refine ⟨?_, ?_, ?_⟩
  · simpa [hlen] using h.1 0 (Nat.zero_le _)
  · intro b hb
    rw [h.1 (b+1) (by omega)]
    have hb' : b < (outOf (st.ar source)).length := by rw [hcode]; exact hb
    calc
      decide (st.ar source (b+1) ≠ 0) = (outOf (st.ar source))[b] := by simp [outOf]
      _ = (encodeParsedMachineOutput answer)[b] := by simp [hcode]
  · simpa [hlen] using h.2.2.2.1
end TensorBoundaryBounds
namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem driver_append_history (n history k : ℕ) (c : Cmd) (x : Inst) (T : ℕ)
    (hkeep : Keep c)
    (ho : Orc c (startingMemory (encB x)) (encB x).length (Zc (n+1) x) (okInst (n+1) x) T)
    (hne : 2 ≠ history) (ha : (drvZ (n+1) c).narrs ≤ history)
    (hv : (drvZ (n+1) c).nvars ≤ k+2)
    (st : St) (h0 : st.sc 0 = (encB x).length) (hA : st.ar 0 = startingMemory (encB x))
    (e2 : st.sc 2 = 0) (e5 : st.sc 5 = 0) (e7 : st.sc 7 = 0) (e8 : st.sc 8 = 0) :
    let result := Cmd.run (.seq (drvZ (n+1) c) (appendRecord 2 history k)) st
    let code := encodeParsedMachineOutput (parsedLexLeast n x)
    result.1.ar history (st.sc (k+2)) = code.length ∧
    (∀ b (hb : b < code.length),
      decide (result.1.ar history (st.sc (k+2)+(b+1)) ≠ 0) = code[b]) ∧
    result.1.sc (k+2) = st.sc (k+2)+(code.length+1) ∧
    (∀ j < st.sc (k+2), result.1.ar history j = st.ar history j) ∧
    result.2 ≤ drvBound (n+1) (encB x).length T + 14*(code.length+1)+28 := by
  have hd := driver_out_pointwise_from (n+1) c x T hkeep ho st h0 hA e2 e5 e7 e8
  let t := (Cmd.run (drvZ (n+1) c) st).1
  have hcode : outOf (t.ar 2) = encodeParsedMachineOutput (parsedLexLeast n x) :=
    hd.1.trans (encodeParsedMachineOutput_parsedLexLeast n x).symm
  have hp := appendRecord_machineAnswer n 2 history k hne t (parsedLexLeast n x) hcode
  have hc : t.sc (k+2) = st.sc (k+2) := Cmd.run_sc_frame_of_nvars_le _ st _ hv
  have hh : t.ar history = st.ar history := Cmd.run_ar_frame_of_narrs_le _ st _ ha
  have hf := appendRecord_output 2 history k hne t
  have hlen : t.ar 2 0 = (encodeParsedMachineOutput (parsedLexLeast n x)).length := by
    simpa [outOf] using congrArg List.length hcode
  have hcost := appendRecord_cost 2 history k hne t
  rw [hc] at hp
  simp only [Cmd.run_seq]
  refine ⟨hp.1, hp.2.1, hp.2.2, ?_, ?_⟩
  · intro j hj
    simpa [hc, hh] using hf.2.1 j (by simpa [hc] using hj)
  · rw [hlen] at hcost
    change (Cmd.run (drvZ (n+1) c) st).2 + (Cmd.run (appendRecord 2 history k) t).2 + 1 ≤ _
    omega
end TensorBoundaryBounds
namespace Factoring.Aux.Copied.PLib
def prepareDriver : Cmd :=
  .seqs [.setK 2 0, .rd 0 0 2 0, .setK 5 0, .setK 7 0, .setK 8 0]

theorem prepareDriver_run (st : St) :
    Cmd.run prepareDriver st =
      (((((st.setSc 2 0).setSc 0 (st.ar 0 0)).setSc 5 0).setSc 7 0).setSc 8 0, 11) := by
  simp [prepareDriver, Cmd.seqs, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd, Cmd.run_skip,
    St.setSc_ar]
end Factoring.Aux.Copied.PLib
namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem initialized_driver_append_history (n history k : ℕ) (c : Cmd) (x : Inst) (T : ℕ)
    (hkeep : Keep c)
    (ho : Orc c (startingMemory (encB x)) (encB x).length (Zc (n+1) x) (okInst (n+1) x) T)
    (hne : 2 ≠ history) (ha : (drvZ (n+1) c).narrs ≤ history)
    (hv : (drvZ (n+1) c).nvars ≤ k+2) (hk : 9 ≤ k+2)
    (st : St) (hA : st.ar 0 = startingMemory (encB x)) :
    let result := Cmd.run (.seq prepareDriver (.seq (drvZ (n+1) c) (appendRecord 2 history k))) st
    let code := encodeParsedMachineOutput (parsedLexLeast n x)
    result.1.ar history (st.sc (k+2)) = code.length ∧
    (∀ b (hb : b < code.length),
      decide (result.1.ar history (st.sc (k+2)+(b+1)) ≠ 0) = code[b]) ∧
    result.1.sc (k+2) = st.sc (k+2)+(code.length+1) ∧
    (∀ j < st.sc (k+2), result.1.ar history j = st.ar history j) ∧
    result.2 ≤ drvBound (n+1) (encB x).length T + 14*(code.length+1)+40 := by
  let t := ((((st.setSc 2 0).setSc 0 (st.ar 0 0)).setSc 5 0).setSc 7 0).setSc 8 0
  have h := driver_append_history n history k c x T hkeep ho hne ha hv t
    (by simp [t, St.setSc, hA, startingMemory])
    (by simpa [t, St.setSc] using hA)
    (by simp [t, St.setSc]) (by simp [t, St.setSc])
    (by simp [t, St.setSc]) (by simp [t, St.setSc])
  have hc : t.sc (k+2) = st.sc (k+2) := by
    have hf := Cmd.run_sc_frame prepareDriver st (k+2) (by
      simp [prepareDriver, Cmd.seqs, Cmd.wsc]
      omega)
    simpa only [prepareDriver_run] using hf
  have hh : t.ar history = st.ar history := by simp [t, St.setSc]
  rw [hc, hh] at h
  simp only [Cmd.run_seq, prepareDriver_run]
  refine ⟨h.1, h.2.1, h.2.2.1, h.2.2.2.1, ?_⟩
  have hcost := h.2.2.2.2
  change 11 + ((Cmd.run (drvZ (n+1) c) t).2 +
    (Cmd.run (appendRecord 2 history k) (Cmd.run (drvZ (n+1) c) t).1).2 + 1) + 1 ≤ _
  simp only [Cmd.run_seq] at hcost
  omega
end TensorBoundaryBounds
