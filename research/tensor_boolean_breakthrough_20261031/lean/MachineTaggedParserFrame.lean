import MachineTaggedAnswerCost

/-! All-branch semantic configuration and array frames for the tagged parser. Compiler binders may write and restore low registers, so these use Wr contracts. -/

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib

theorem labelArrayLoop_config (input output : ℕ) (hne : input ≠ output) (st : St)
    (z : ℕ) (hz : z = 0 ∨ z = 2 ∨ z = 3) :
    (Cmd.run (labelArrayLoop input output) st).1.sc z = st.sc z := by
  have h := labelWriteLoop_output input output hne st
  simp only [labelArrayLoop, Cmd.run_seq, Cmd.run_setK, Cmd.run_wr,
    St.setAr_sc, St.setSc_sc, Function.update_apply]
  rcases hz with rfl | rfl | rfl
  · simpa using h.1
  · simpa using h.2.1
  · simpa using h.2.2.1

theorem checkedLabelArray_config (input output : ℕ) (hne : input ≠ output) (st : St)
    (z : ℕ) (hz : z = 0 ∨ z = 2 ∨ z = 3) :
    (Cmd.run (checkedLabelArray input output) st).1.sc z = st.sc z := by
  have h := compiled_allLabelsValid output 5 6 7 8 (by decide) (by decide)
    (by decide) (by decide) (Cmd.run (labelArrayLoop input output) st).1
  simp only [checkedLabelArray, Cmd.run_seq]
  rw [h.2.1 z (by rcases hz with rfl | rfl | rfl <;> decide)
    (by rcases hz with rfl | rfl | rfl <;> decide)]
  exact labelArrayLoop_config input output hne st z hz

theorem guardedLabelArray_frame (input output : ℕ) (hne : input ≠ output) (st : St) :
    (∀ z, z = 0 ∨ z = 2 ∨ z = 3 →
      (Cmd.run (guardedLabelArray input output) st).1.sc z = st.sc z) ∧
    (∀ a, a ≠ output → (Cmd.run (guardedLabelArray input output) st).1.ar a = st.ar a) := by
  generalize ht : (Cmd.run (comp (labelInputLength input) 7 8) st).1 = t
  have hg := compiled_labelInputLength input st
  dsimp only [Wr] at hg
  rw [ht] at hg
  have hsc (z : ℕ) (hz : z = 0 ∨ z = 2 ∨ z = 3) : t.sc z = st.sc z :=
    hg.2.1 z (by rcases hz with rfl | rfl | rfl <;> decide)
      (by rcases hz with rfl | rfl | rfl <;> decide)
  simp only [guardedLabelArray, Cmd.run_seq, ht, Cmd.run_ifZero]
  split_ifs
  · constructor
    · intro z hz
      have hz7 : z ≠ 7 := by rcases hz with rfl | rfl | rfl <;> decide
      simpa [Cmd.run_setK, St.setSc, hz7] using hsc z hz
    · intro a ha
      simpa [Cmd.run_setK] using congrFun hg.2.2.1 a
  · constructor
    · intro z hz
      exact (checkedLabelArray_config input output hne t z hz).trans (hsc z hz)
    · intro a ha
      rw [(checkedLabelArray_output input output hne t).2,
        (labelArrayLoop_output input output hne t).2.1 a ha, hg.2.2.1]

theorem taggedLabelArray_frame (input payload output : ℕ) (hip : input ≠ payload)
    (hpo : payload ≠ output) (st : St) :
    (∀ z, z = 0 ∨ z = 2 ∨ z = 3 →
      (Cmd.run (taggedLabelArray input payload output) st).1.sc z = st.sc z) ∧
    (∀ a, a ≠ payload → a ≠ output →
      (Cmd.run (taggedLabelArray input payload output) st).1.ar a = st.ar a) := by
  generalize ht : (Cmd.run (comp (successfulAnswerTag input) 7 12) st).1 = t
  generalize hu : (Cmd.run (copyTaggedPayload input payload) t).1 = u
  have hg := compiled_successfulAnswerTag input st
  dsimp only [Wr] at hg
  rw [ht] at hg
  have hc := copyTaggedPayload_output input payload hip t
  dsimp only at hc
  rw [hu] at hc
  have hb := guardedLabelArray_frame payload output hpo u
  have hsc (z : ℕ) (hz : z = 0 ∨ z = 2 ∨ z = 3) : t.sc z = st.sc z :=
    hg.2.1 z (by rcases hz with rfl | rfl | rfl <;> decide)
      (by rcases hz with rfl | rfl | rfl <;> decide)
  have hcopy (z : ℕ) (hz : z = 0 ∨ z = 2 ∨ z = 3) : u.sc z = t.sc z := by
    apply hc.1 z <;> rcases hz with rfl | rfl | rfl <;> decide
  simp only [taggedLabelArray, Cmd.run_seq, ht, Cmd.run_ifZero]
  split_ifs
  · constructor
    · intro z hz
      have hz7 : z ≠ 7 := by rcases hz with rfl | rfl | rfl <;> decide
      simpa [Cmd.run_setK, St.setSc, hz7] using hsc z hz
    · intro a hap hao
      simpa [Cmd.run_setK] using congrFun hg.2.2.1 a
  · simp only [hu]
    constructor
    · intro z hz
      exact (hb.1 z hz).trans ((hcopy z hz).trans (hsc z hz))
    · intro a hap hao
      exact (hb.2 a hao).trans ((hc.2.2.1 a hap).trans (congrFun hg.2.2.1 a))
end Factoring.Aux.Ex
