import FactoringAux.Copied.PlibArr

/-! Length-prefixed record loading and charged cursor advancement. Reuses existing copySeg and addTo; source-machine costs only. -/

namespace Factoring.Aux.Copied.PLib
/-- Load one length-prefixed record, including its header, into a distinct array. -/
def loadRecord (source input k : ℕ) : Cmd :=
  .seq (.rd (k+1) source (k+2) 0)
    (.seq (.incr (k+1)) (.seq (.setK k 0)
      (copySeg input k source (k+2) (k+1) (k+3) (k+4) (k+5) (k+6))))

theorem loadRecord_cost (source input k : ℕ) (hne : source ≠ input) (st : St) :
    (Cmd.run (loadRecord source input k) st).2 =
      12*(st.ar source (st.sc (k+2))+1)+21 := by
  have hn : [k,k+2,k+1,k+3,k+4,k+5,k+6].Nodup := by
    simp [List.nodup_cons]
  simp only [loadRecord, Cmd.run_seq, Cmd.run_rd, Cmd.run_incr, Cmd.run_setK]
  rw [(run_copySeg hne hn _).2]
  simp [St.setSc]
  omega

theorem loadRecord_output (source input k : ℕ) (hne : source ≠ input) (st : St) :
    let final := (Cmd.run (loadRecord source input k) st).1
    final.ar input 0 = st.ar source (st.sc (k+2)) ∧
    (∀ j ≤ st.ar source (st.sc (k+2)),
      final.ar input j = st.ar source (st.sc (k+2)+j)) ∧
    (∀ a, a ≠ input → final.ar a = st.ar a) ∧
    final.sc (k+2) = st.sc (k+2) ∧
    final.sc (k+1) = st.ar source (st.sc (k+2))+1 ∧
    (∀ z < k, final.sc z = st.sc z) := by
  have hn : [k,k+2,k+1,k+3,k+4,k+5,k+6].Nodup := by
    simp [List.nodup_cons]
  simp only [loadRecord, Cmd.run_seq, Cmd.run_rd, Cmd.run_incr, Cmd.run_setK]
  rw [(run_copySeg hne hn _).1]
  simp only [St.setSc_sc, St.setSc_ar, St.putAr_sc, St.putAr_ar]
  simp only [Function.update_apply]
  simp only [show k+2 ≠ k+1 by omega, ite_false, Nat.add_zero]
  norm_num
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [segCopy]
  · intro j hj
    simp [segCopy, show j < st.ar source (st.sc (k+2))+1 by omega]
  · intro a ha
    simp [ha]
  · intro z hz
    simp [show z ≠ k+6 by omega, show z ≠ k+5 by omega,
      show z ≠ k+4 by omega, show z ≠ k+3 by omega,
      show z ≠ k+1 by omega, show z ≠ k by omega]
end Factoring.Aux.Copied.PLib
namespace Factoring.Aux.Copied.PLib
def nextRecord (source input k : ℕ) : Cmd :=
  .seq (loadRecord source input k) (addTo (k+2) (k+1) (k+3))

theorem nextRecord_cost (source input k : ℕ) (hne : source ≠ input) (st : St) :
    (Cmd.run (nextRecord source input k) st).2 =
      14*(st.ar source (st.sc (k+2))+1)+27 := by
  have hl := loadRecord_output source input k hne st
  have ha := run_addTo (x := k+2) (y := k+1) (t := k+3)
    (by simp [List.nodup_cons]) (Cmd.run (loadRecord source input k) st).1
  simp only [nextRecord, Cmd.run_seq]
  rw [loadRecord_cost source input k hne st, ha.2, hl.2.2.2.2.1]
  omega

theorem nextRecord_output (source input k : ℕ) (hne : source ≠ input) (st : St) :
    let final := (Cmd.run (nextRecord source input k) st).1
    final.ar input 0 = st.ar source (st.sc (k+2)) ∧
    (∀ j ≤ st.ar source (st.sc (k+2)),
      final.ar input j = st.ar source (st.sc (k+2)+j)) ∧
    (∀ a, a ≠ input → final.ar a = st.ar a) ∧
    final.sc (k+2) = st.sc (k+2)+(st.ar source (st.sc (k+2))+1) ∧
    final.sc (k+1) = st.ar source (st.sc (k+2))+1 ∧
    (∀ z < k, final.sc z = st.sc z) := by
  have hl := loadRecord_output source input k hne st
  have ha := run_addTo (x := k+2) (y := k+1) (t := k+3)
    (by simp [List.nodup_cons]) (Cmd.run (loadRecord source input k) st).1
  simp only [nextRecord, Cmd.run_seq]
  rw [ha.1]
  simp only [St.setSc_ar, St.setSc_sc, Function.update_apply]
  norm_num
  refine ⟨hl.1, hl.2.1, hl.2.2.1, ?_, hl.2.2.2.2.1, ?_⟩
  · rw [hl.2.2.2.1, hl.2.2.2.2.1]
  · intro z hz
    simpa [show z ≠ k+3 by omega, show z ≠ k+2 by omega] using hl.2.2.2.2.2 z hz
end Factoring.Aux.Copied.PLib

namespace Factoring.Aux.Copied.PLib
theorem nextRecord_high_frame (source input k z : ℕ) (hz : k+7 ≤ z) (st : St) :
    (Cmd.run (nextRecord source input k) st).1.sc z = st.sc z := by
  apply Cmd.run_sc_frame
  simp only [nextRecord, loadRecord, copySeg, addTo, Cmd.wsc, Cmd.seqs,
    List.mem_append, List.mem_cons, List.not_mem_nil, or_false, not_or]
  repeat' apply And.intro
  all_goals first | omega | simp

end Factoring.Aux.Copied.PLib
