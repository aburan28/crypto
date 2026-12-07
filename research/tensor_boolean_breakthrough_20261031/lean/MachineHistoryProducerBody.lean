import ECDLPDriverInputFrame
import MachineInputRecordCode

open scoped BigOperators

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem reloaded_driver_append_history (n source history k h : ℕ) (c : Cmd) (x : Inst) (T : ℕ)
    (hkeep : Keep c)
    (ho : Orc c (startingMemory (encB x)) (encB x).length (Zc (n+1) x) (okInst (n+1) x) T)
    (hne : 2 ≠ history) (ha : (drvZ (n+1) c).narrs ≤ history)
    (hv : (drvZ (n+1) c).nvars ≤ k+2) (hk : 9 ≤ k+2)
    (hs : source ≠ 0) (hh : history ≠ 0) (hkh : k+2 < h)
    (st : St) (htail : ∀ j, st.ar 0 0 < j → st.ar 0 j = 0)
    (hcode : outOf (st.ar source) = encB x) :
    let result := Cmd.run (.seq (reloadStringArray 0 source h)
      (.seq prepareDriver (.seq (drvZ (n+1) c) (appendRecord 2 history k)))) st
    let code := encodeParsedMachineOutput (parsedLexLeast n x)
    result.1.ar history (st.sc (k+2)) = code.length ∧
    (∀ b (hb : b < code.length),
      decide (result.1.ar history (st.sc (k+2)+(b+1)) ≠ 0) = code[b]) ∧
    result.1.sc (k+2) = st.sc (k+2)+(code.length+1) ∧
    (∀ j < st.sc (k+2), result.1.ar history j = st.ar history j) ∧
    result.2 ≤ 6*(st.ar 0 0+1)+11*st.ar source 0+34+
      (drvBound (n+1) (encB x).length T + 14*(code.length+1)+40) := by
  let t := (Cmd.run (reloadStringArray 0 source h) st).1
  have hr := reloadStringArray_output 0 source h hs st htail
  have hA : t.ar 0 = startingMemory (encB x) := by
    simpa only [hcode] using hr.1
  have hp := initialized_driver_append_history n history k c x T hkeep ho hne ha hv hk t hA
  have hc : t.sc (k+2) = st.sc (k+2) := hr.2.2 _ hkh
  have hf : t.ar history = st.ar history := hr.2.1 _ hh
  rw [hc, hf] at hp
  simp only [Cmd.run_seq]
  refine ⟨hp.1, hp.2.1, hp.2.2.1, hp.2.2.2.1, ?_⟩
  have hb := hp.2.2.2.2
  have hcost := reloadStringArray_cost 0 source h hs st htail
  change (Cmd.run (reloadStringArray 0 source h) st).2 +
    (Cmd.run (.seq prepareDriver (.seq (drvZ (n+1) c) (appendRecord 2 history k))) t).2 + 1 ≤ _
  omega
end TensorBoundaryBounds

namespace Factoring.Aux.Copied.PLib
theorem appendRecord_high_frame (source history k z : ℕ) (hz : k+7 ≤ z) (st : St) :
    (Cmd.run (appendRecord source history k) st).1.sc z = st.sc z := by
  apply Cmd.run_sc_frame
  simp only [appendRecord, storeRecord, copySeg, addTo, Cmd.wsc, Cmd.seqs,
    List.mem_append, List.mem_cons, List.not_mem_nil, or_false, not_or]
  repeat' apply And.intro
  all_goals first | omega | simp
end Factoring.Aux.Copied.PLib

namespace ECDLP.L61
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem reloaded_driver_append_frame (m source history k h a z : ℕ) (c : Cmd)
    (hne : 2 ≠ history) (hs : source ≠ 0) (ha0 : a ≠ 0) (hah : a ≠ history)
    (ha : (drvZ m c).narrs ≤ a) (hz : (drvZ m c).nvars ≤ z)
    (hz9 : 9 ≤ z) (hzk : k+7 ≤ z) (hzh : z < h)
    (st : St) (htail : ∀ j, st.ar 0 0 < j → st.ar 0 j = 0) :
    let final := (Cmd.run (.seq (reloadStringArray 0 source h)
      (.seq prepareDriver (.seq (drvZ m c) (appendRecord 2 history k)))) st).1
    final.sc z = st.sc z ∧ final.ar a = st.ar a := by
  have hp : ∀ s, (Cmd.run prepareDriver s).1.sc z = s.sc z := by
    intro s
    apply Cmd.run_sc_frame
    simp [prepareDriver, Cmd.seqs, Cmd.wsc]
    omega
  have hpa : ∀ s, (Cmd.run prepareDriver s).1.ar a = s.ar a := by
    intro s
    simp only [prepareDriver_run, St.setSc_ar]
  have hd : ∀ s, (Cmd.run (drvZ m c) s).1.sc z = s.sc z :=
    fun s => Cmd.run_sc_frame_of_nvars_le _ s z hz
  have hda : ∀ s, (Cmd.run (drvZ m c) s).1.ar a = s.ar a :=
    fun s => Cmd.run_ar_frame_of_narrs_le _ s a ha
  have hb : ∀ s, (Cmd.run (appendRecord 2 history k) s).1.sc z = s.sc z :=
    appendRecord_high_frame 2 history k z hzk
  have hba : ∀ s, (Cmd.run (appendRecord 2 history k) s).1.ar a = s.ar a :=
    fun s => (appendRecord_output 2 history k hne s).2.2.1 a hah
  have hr := reloadStringArray_output 0 source h hs st htail
  simp only [Cmd.run_seq, hb, hd, hp, hba, hda, hpa]
  exact ⟨hr.2.2 z hzh, hr.2.1 a ha0⟩
end ECDLP.L61

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem staged_driver_append_history (n stream stage history k l h : ℕ) (c : Cmd) (x : Inst) (T : ℕ)
    (hkeep : Keep c)
    (ho : Orc c (startingMemory (encB x)) (encB x).length (Zc (n+1) x) (okInst (n+1) x) T)
    (hne : 2 ≠ history) (ha : (drvZ (n+1) c).narrs ≤ history)
    (hv : (drvZ (n+1) c).nvars ≤ k+2) (hk : 9 ≤ k+2)
    (hs : stage ≠ 0) (hh : history ≠ 0) (hkh : k+2 < h)
    (hss : stream ≠ stage) (hhs : history ≠ stage) (hkl : k+2 < l)
    (st : St) (htail : ∀ j, st.ar 0 0 < j → st.ar 0 j = 0)
    (hlen : st.ar stream (st.sc (l+2)) = (encB x).length)
    (hbits : ∀ j (hj : j < (encB x).length),
      decide (st.ar stream (st.sc (l+2)+(j+1)) ≠ 0) = (encB x)[j]) :
    let result := Cmd.run (.seq (nextRecord stream stage l)
      (.seq (reloadStringArray 0 stage h)
        (.seq prepareDriver (.seq (drvZ (n+1) c) (appendRecord 2 history k))))) st
    let code := encodeParsedMachineOutput (parsedLexLeast n x)
    result.1.ar history (st.sc (k+2)) = code.length ∧
    (∀ b (hb : b < code.length),
      decide (result.1.ar history (st.sc (k+2)+(b+1)) ≠ 0) = code[b]) ∧
    result.1.sc (k+2) = st.sc (k+2)+(code.length+1) ∧
    (∀ j < st.sc (k+2), result.1.ar history j = st.ar history j) ∧
    result.2 ≤ 14*((encB x).length+1)+6*(st.ar 0 0+1)+11*(encB x).length+62+
      (drvBound (n+1) (encB x).length T + 14*(code.length+1)+40) := by
  let t := (Cmd.run (nextRecord stream stage l) st).1
  have hf := nextRecord_output stream stage l hss st
  have hzero : t.ar 0 = st.ar 0 := hf.2.2.1 0 (Ne.symm hs)
  have ht : ∀ j, t.ar 0 0 < j → t.ar 0 j = 0 := by simpa only [hzero] using htail
  have hc := nextRecord_code stream stage l hss st (encB x) hlen hbits
  have hp := reloaded_driver_append_history n stage history k h c x T hkeep ho hne ha hv hk
    hs hh hkh t ht hc
  have hcursor : t.sc (k+2) = st.sc (k+2) := hf.2.2.2.2.2 _ hkl
  have hhistory : t.ar history = st.ar history := hf.2.2.1 _ hhs
  have hlength : t.ar stage 0 = (encB x).length := hf.1.trans hlen
  rw [hcursor, hhistory, hzero, hlength] at hp
  simp only [Cmd.run_seq]
  refine ⟨hp.1, hp.2.1, hp.2.2.1, hp.2.2.2.1, ?_⟩
  have hb := hp.2.2.2.2
  have hcost := nextRecord_cost stream stage l hss st
  rw [hlen] at hcost
  change (Cmd.run (nextRecord stream stage l) st).2 +
    (Cmd.run (.seq (reloadStringArray 0 stage h)
      (.seq prepareDriver (.seq (drvZ (n+1) c) (appendRecord 2 history k)))) t).2 + 1 ≤ _
  omega
end TensorBoundaryBounds

namespace ECDLP.L61
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem staged_driver_frame (m stream stage history k l h z : ℕ) (c : Cmd)
    (hne : 2 ≠ history) (hs : stage ≠ 0) (hss : stream ≠ stage)
    (hs0 : stream ≠ 0) (hsh : stream ≠ history)
    (ha : (drvZ m c).narrs ≤ stream) (hv : (drvZ m c).nvars ≤ l+2)
    (hl9 : 9 ≤ l+2) (hkl : k+7 ≤ l) (hlh : l+2 < h)
    (hlz : l+7 ≤ z) (hzh : z < h)
    (st : St) (htail : ∀ j, st.ar 0 0 < j → st.ar 0 j = 0) :
    let final := (Cmd.run (.seq (nextRecord stream stage l)
      (.seq (reloadStringArray 0 stage h)
        (.seq prepareDriver (.seq (drvZ m c) (appendRecord 2 history k))))) st).1
    final.sc (l+2) = st.sc (l+2)+(st.ar stream (st.sc (l+2))+1) ∧
    final.ar stream = st.ar stream ∧ final.sc z = st.sc z := by
  let t := (Cmd.run (nextRecord stream stage l) st).1
  have hf := nextRecord_output stream stage l hss st
  have hzero : t.ar 0 = st.ar 0 := hf.2.2.1 0 (Ne.symm hs)
  have ht : ∀ j, t.ar 0 0 < j → t.ar 0 j = 0 := by simpa only [hzero] using htail
  have hr := reloaded_driver_append_frame m stage history k h stream (l+2) c
    hne hs hs0 hsh ha hv hl9 (by omega) hlh t ht
  have hz := reloaded_driver_append_frame m stage history k h stream z c
    hne hs hs0 hsh ha (by omega) (by omega) (by omega) hzh t ht
  change _ ∧ _ ∧ _
  exact ⟨hr.1.trans hf.2.2.2.1, hr.2.trans (hf.2.2.1 stream hss),
    hz.1.trans (nextRecord_high_frame stream stage l z hlz st)⟩
end ECDLP.L61

namespace ECDLP.L61
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem staged_driver_input (m stream stage history k l h : ℕ) (c : Cmd)
    (hk : Keep c) (hne : 2 ≠ history) (hh : 0 ≠ history)
    (hs : stage ≠ 0) (hss : stream ≠ stage)
    (st : St) (code : List Bool)
    (htail : ∀ j, st.ar 0 0 < j → st.ar 0 j = 0)
    (hlen : st.ar stream (st.sc (l+2)) = code.length)
    (hbits : ∀ j (hj : j < code.length),
      decide (st.ar stream (st.sc (l+2)+(j+1)) ≠ 0) = code[j]) :
    let final := (Cmd.run (.seq (nextRecord stream stage l)
      (.seq (reloadStringArray 0 stage h)
        (.seq prepareDriver (.seq (drvZ m c) (appendRecord 2 history k))))) st).1
    final.ar 0 = startingMemory code ∧
    (∀ j, final.ar 0 0 < j → final.ar 0 j = 0) := by
  let t := (Cmd.run (nextRecord stream stage l) st).1
  have hf := nextRecord_output stream stage l hss st
  have hzero : t.ar 0 = st.ar 0 := hf.2.2.1 0 (Ne.symm hs)
  have ht : ∀ j, t.ar 0 0 < j → t.ar 0 j = 0 := by simpa only [hzero] using htail
  have hc := nextRecord_code stream stage l hss st code hlen hbits
  have hr := reloaded_driver_append_input m stage history k h c hk hne hh hs t ht
  rw [hc] at hr
  exact hr
end ECDLP.L61

namespace Factoring.Aux.Copied.PLib
def stagedRecord (m stream stage history k l h : ℕ) (c : Cmd) : Cmd :=
  .seq (nextRecord stream stage l) (.seq (reloadStringArray 0 stage h)
    (.seq prepareDriver (.seq (ECDLP.L61.drvZ m c) (appendRecord 2 history k))))
end Factoring.Aux.Copied.PLib

namespace ECDLP.L61
open ECDLP ECDLP.L61 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem stagedRecord_zero_tail (m stream stage history k l h : ℕ) (c : Cmd)
    (hk : Keep c) (hne : 2 ≠ history) (hh : 0 ≠ history)
    (hs : stage ≠ 0) (hss : stream ≠ stage)
    (st : St) (htail : ∀ j, st.ar 0 0 < j → st.ar 0 j = 0) :
    let final := (Cmd.run (stagedRecord m stream stage history k l h c) st).1
    ∀ j, final.ar 0 0 < j → final.ar 0 j = 0 := by
  let t := (Cmd.run (nextRecord stream stage l) st).1
  have hzero : t.ar 0 = st.ar 0 :=
    (nextRecord_output stream stage l hss st).2.2.1 0 (Ne.symm hs)
  have ht : ∀ j, t.ar 0 0 < j → t.ar 0 j = 0 := by simpa only [hzero] using htail
  exact (reloaded_driver_append_input m stage history k h c hk hne hh hs t ht).2
end ECDLP.L61

