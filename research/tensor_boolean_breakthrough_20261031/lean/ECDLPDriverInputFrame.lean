import MachineSemanticArrayFrame
import MachineInputReload
import MachineHistoryRecordProducer

open scoped BigOperators

namespace ECDLP.L61
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem roundBody_input_frame (c : Cmd) (hk : Keep c) (st : St) :
    (Cmd.run (roundBody c) st).1.ar 0 = st.ar 0 := by
  have hc : ∀ s, (Cmd.run c s).1.ar 0 = s.ar 0 := fun s => hk.ar s 0 (by omega)
  simp only [roundBody, innerBody, bitCmd, Cmd.run_ifZero, Cmd.run_seq,
    Cmd.run_setK, Cmd.run_wr, Cmd.run_incr, Cmd.run_decr, Cmd.run_skip]
  split_ifs <;> simp_all [St.setAr, St.setSc]
end ECDLP.L61

namespace ECDLP.L61
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem drvZ_input_frame (m : ℕ) (c : Cmd) (hk : Keep c) (st : St) :
    (Cmd.run (drvZ m c) st).1.ar 0 = st.ar 0 := by
  have hp : ∀ s, (Cmd.run (.loop 0 1 parseBody) s).1.ar 0 = s.ar 0 := by
    intro s
    apply Cmd.run_ar_frame
    simp [Cmd.war, parseBody]
  have hn : ∀ s, (Cmd.run noneOut s).1.ar 0 = s.ar 0 := by
    intro s
    apply Cmd.run_ar_frame
    simp [Cmd.war, noneOut]
  have ho : ∀ s, (Cmd.run someOut s).1.ar 0 = s.ar 0 := by
    intro s
    apply Cmd.run_ar_frame
    simp [Cmd.war, someOut, someHead, copyLoop]
  have hb : ∀ s, (Cmd.run (boundCmd m) s).1.ar 0 = s.ar 0 :=
    fun s => (boundCmd_run m s).2.2.2.1 0
  have hl : ∀ s, (Cmd.run (.loop 9 1 (roundBody c)) s).1.ar 0 = s.ar 0 :=
    Cmd.run_loop_ar_preserved 9 1 _ 0 (roundBody_input_frame c hk)
  have hc : ∀ s, (Cmd.run c s).1.ar 0 = s.ar 0 := fun s => hk.ar s 0 (by omega)
  simp only [drvZ, Cmd.run_seq, Cmd.run_ifZero]
  split_ifs <;> simp only [hn, ho, hl, hb, hc, hp]
end ECDLP.L61

namespace ECDLP.L61
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem initialized_driver_append_input_frame (m history k : ℕ) (c : Cmd)
    (hk : Keep c) (hne : 2 ≠ history) (hh : 0 ≠ history) (st : St) :
    (Cmd.run (.seq prepareDriver (.seq (drvZ m c) (appendRecord 2 history k))) st).1.ar 0 = st.ar 0 := by
  simp only [Cmd.run_seq]
  rw [(appendRecord_output 2 history k hne _).2.2.1 0 hh, drvZ_input_frame m c hk]
  simp only [prepareDriver_run, St.setSc_ar]
end ECDLP.L61

namespace ECDLP.L61
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem reloaded_driver_append_input (m source history k h : ℕ) (c : Cmd)
    (hk : Keep c) (hne : 2 ≠ history) (hh : 0 ≠ history) (hs : source ≠ 0)
    (st : St) (htail : ∀ j, st.ar 0 0 < j → st.ar 0 j = 0) :
    let final := (Cmd.run (.seq (reloadStringArray 0 source h)
      (.seq prepareDriver (.seq (drvZ m c) (appendRecord 2 history k)))) st).1
    final.ar 0 = startingMemory (outOf (st.ar source)) ∧
    (∀ j, final.ar 0 0 < j → final.ar 0 j = 0) := by
  have hA : (Cmd.run (.seq (reloadStringArray 0 source h)
      (.seq prepareDriver (.seq (drvZ m c) (appendRecord 2 history k)))) st).1.ar 0 =
      startingMemory (outOf (st.ar source)) := by
    change (Cmd.run (.seq prepareDriver (.seq (drvZ m c) (appendRecord 2 history k)))
      (Cmd.run (reloadStringArray 0 source h) st).1).1.ar 0 = _
    rw [initialized_driver_append_input_frame m history k c hk hne hh]
    exact (reloadStringArray_output 0 source h hs st htail).1
  refine ⟨hA, ?_⟩
  intro j hj
  rw [hA] at hj ⊢
  exact startingMemory_gt _ (by simpa only [startingMemory_zero_eq] using hj)
end ECDLP.L61

