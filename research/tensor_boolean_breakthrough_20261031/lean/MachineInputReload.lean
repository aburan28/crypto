import FactoringAux.Copied.PlibArr

open scoped BigOperators

namespace Factoring.Aux.Copied.PLib
def clearStringArray (b k : ℕ) : Cmd :=
  .seq (.setK k 0) (.seq (.rd (k+1) b k 0)
    (.seq (.incr (k+1)) (.seq (.setK (k+2) 0)
      (fillSeg b k (k+1) (k+2) (k+3) (k+4)))))
end Factoring.Aux.Copied.PLib

namespace Factoring.Aux.Copied.PLib
theorem clearStringArray_cost (b k : ℕ) (st : St) :
    (Cmd.run (clearStringArray b k) st).2 = 6*(st.ar b 0+1)+17 := by
  have hn : [k,k+1,k+2,k+3,k+4].Nodup := by simp [List.nodup_cons]
  simp only [clearStringArray, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd, Cmd.run_incr]
  rw [(run_fillSeg hn _).2]
  simp [St.setSc]
  omega
end Factoring.Aux.Copied.PLib

namespace Factoring.Aux.Copied.PLib
theorem clearStringArray_output (b k : ℕ) (st : St)
    (htail : ∀ j, st.ar b 0 < j → st.ar b j = 0) :
    let final := (Cmd.run (clearStringArray b k) st).1
    final.ar b = (fun _ => 0) ∧
    (∀ a, a ≠ b → final.ar a = st.ar a) ∧
    (∀ z < k, final.sc z = st.sc z) := by
  have hn : [k,k+1,k+2,k+3,k+4].Nodup := by simp [List.nodup_cons]
  simp only [clearStringArray, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd, Cmd.run_incr]
  rw [(run_fillSeg hn _).1]
  simp only [St.setSc_sc, St.setSc_ar, St.putAr_sc, St.putAr_ar, Function.update_apply]
  norm_num
  refine ⟨?_, ?_, ?_⟩
  · funext j
    by_cases hj : j < st.ar b 0+1
    · simp [segFill, hj]
    · simp [segFill, hj, htail j (by omega)]
  · intro a ha
    simp [ha]
  · intro z hz
    simp [show z ≠ k+4 by omega, show z ≠ k+3 by omega,
      show z ≠ k+2 by omega, show z ≠ k+1 by omega, show z ≠ k by omega]
end Factoring.Aux.Copied.PLib

namespace Factoring.Aux.Copied.PLib
def reloadStringArray (b a k : ℕ) : Cmd :=
  .seq (clearStringArray b k) (cleanStr b a k (k+1) (k+2) (k+3))
end Factoring.Aux.Copied.PLib

namespace Factoring.Aux.Copied.PLib
theorem reloadStringArray_cost (b a k : ℕ) (hne : a ≠ b) (st : St)
    (htail : ∀ j, st.ar b 0 < j → st.ar b j = 0) :
    (Cmd.run (reloadStringArray b a k) st).2 =
      6*(st.ar b 0+1)+11*st.ar a 0+33 := by
  have hn : [k,k+1,k+2,k+3].Nodup := by simp [List.nodup_cons]
  have hf := clearStringArray_output b k st htail
  simp only [reloadStringArray, Cmd.run_seq]
  rw [clearStringArray_cost, (run_cleanStr hne hn _).2, hf.2.1 a hne]
  omega
end Factoring.Aux.Copied.PLib

namespace Factoring.Aux.Copied.PLib
theorem reloadStringArray_output (b a k : ℕ) (hne : a ≠ b) (st : St)
    (htail : ∀ j, st.ar b 0 < j → st.ar b j = 0) :
    let final := (Cmd.run (reloadStringArray b a k) st).1
    final.ar b = startingMemory (outOf (st.ar a)) ∧
    (∀ d, d ≠ b → final.ar d = st.ar d) ∧
    (∀ z < k, final.sc z = st.sc z) := by
  have hn : [k,k+1,k+2,k+3].Nodup := by simp [List.nodup_cons]
  have hf := clearStringArray_output b k st htail
  simp only [reloadStringArray, Cmd.run_seq]
  rw [(run_cleanStr hne hn _).1]
  simp only [St.setSc_ar, St.putAr_ar, St.setSc_sc, St.putAr_sc]
  refine ⟨?_, ?_, ?_⟩
  · simp only [Function.update_apply, ite_true]
    rw [hf.1, hf.2.1 a hne, cleanArr_zero]
  · intro d hd
    simpa [Function.update_apply, hd] using hf.2.1 d hd
  · intro z hz
    simpa [Function.update_apply, show z ≠ k by omega, show z ≠ k+1 by omega,
      show z ≠ k+2 by omega, show z ≠ k+3 by omega] using hf.2.2 z hz
end Factoring.Aux.Copied.PLib

