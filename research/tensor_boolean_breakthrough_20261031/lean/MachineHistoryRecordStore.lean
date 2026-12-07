import FactoringAux.Copied.PlibArr

/-! Copy actual length-prefixed output into history and advance the cursor, preserving earlier cells. Exact source costs reuse copySeg and addTo. -/

namespace Factoring.Aux.Copied.PLib
def storeRecord (source history k : ℕ) : Cmd :=
  .seq (.setK k 0) (.seq (.rd (k+1) source k 0)
    (.seq (.incr (k+1))
      (copySeg history (k+2) source k (k+1) (k+3) (k+4) (k+5) (k+6))))

theorem storeRecord_cost (source history k : ℕ) (hne : source ≠ history) (st : St) :
    (Cmd.run (storeRecord source history k) st).2 = 12*(st.ar source 0+1)+21 := by
  have hn : [k+2,k,k+1,k+3,k+4,k+5,k+6].Nodup := by
    simp [List.nodup_cons]
  simp only [storeRecord, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd, Cmd.run_incr]
  rw [(run_copySeg hne hn _).2]
  simp [St.setSc]
  omega

theorem storeRecord_output (source history k : ℕ) (hne : source ≠ history) (st : St) :
    let final := (Cmd.run (storeRecord source history k) st).1
    (∀ j ≤ st.ar source 0, final.ar history (st.sc (k+2)+j) = st.ar source j) ∧
    (∀ j < st.sc (k+2), final.ar history j = st.ar history j) ∧
    (∀ a, a ≠ history → final.ar a = st.ar a) ∧
    final.sc (k+2) = st.sc (k+2) ∧
    final.sc (k+1) = st.ar source 0+1 ∧
    (∀ z < k, final.sc z = st.sc z) := by
  have hn : [k+2,k,k+1,k+3,k+4,k+5,k+6].Nodup := by
    simp [List.nodup_cons]
  simp only [storeRecord, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd, Cmd.run_incr]
  rw [(run_copySeg hne hn _).1]
  simp only [St.setSc_sc, St.setSc_ar, St.putAr_sc, St.putAr_ar, Function.update_apply]
  norm_num
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro j hj
    simp [segCopy, show st.sc (k+2)+j < st.sc (k+2)+(st.ar source 0+1) by omega]
  · intro j hj
    simp [segCopy, show ¬st.sc (k+2) ≤ j by omega]
  · intro a ha
    simp [ha]
  · intro z hz
    simp [show z ≠ k+6 by omega, show z ≠ k+5 by omega,
      show z ≠ k+4 by omega, show z ≠ k+3 by omega,
      show z ≠ k+1 by omega, show z ≠ k by omega]
end Factoring.Aux.Copied.PLib
namespace Factoring.Aux.Copied.PLib
def appendRecord (source history k : ℕ) : Cmd :=
  .seq (storeRecord source history k) (addTo (k+2) (k+1) (k+3))

theorem appendRecord_cost (source history k : ℕ) (hne : source ≠ history) (st : St) :
    (Cmd.run (appendRecord source history k) st).2 = 14*(st.ar source 0+1)+27 := by
  have hl := storeRecord_output source history k hne st
  have ha := run_addTo (x := k+2) (y := k+1) (t := k+3)
    (by simp [List.nodup_cons]) (Cmd.run (storeRecord source history k) st).1
  simp only [appendRecord, Cmd.run_seq]
  rw [storeRecord_cost source history k hne st, ha.2, hl.2.2.2.2.1]
  omega

theorem appendRecord_output (source history k : ℕ) (hne : source ≠ history) (st : St) :
    let final := (Cmd.run (appendRecord source history k) st).1
    (∀ j ≤ st.ar source 0, final.ar history (st.sc (k+2)+j) = st.ar source j) ∧
    (∀ j < st.sc (k+2), final.ar history j = st.ar history j) ∧
    (∀ a, a ≠ history → final.ar a = st.ar a) ∧
    final.sc (k+2) = st.sc (k+2)+(st.ar source 0+1) ∧
    final.sc (k+1) = st.ar source 0+1 ∧
    (∀ z < k, final.sc z = st.sc z) := by
  have hl := storeRecord_output source history k hne st
  have ha := run_addTo (x := k+2) (y := k+1) (t := k+3)
    (by simp [List.nodup_cons]) (Cmd.run (storeRecord source history k) st).1
  simp only [appendRecord, Cmd.run_seq]
  rw [ha.1]
  simp only [St.setSc_ar, St.setSc_sc, Function.update_apply]
  norm_num
  refine ⟨hl.1, hl.2.1, hl.2.2.1, ?_, hl.2.2.2.2.1, ?_⟩
  · rw [hl.2.2.2.1, hl.2.2.2.2.1]
  · intro z hz
    simpa [show z ≠ k+3 by omega, show z ≠ k+2 by omega] using hl.2.2.2.2.2 z hz
end Factoring.Aux.Copied.PLib
