import MachineWitnessParserCost

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
/-- Copy one payload cell, skipping the input's tag bit. -/
def payloadCopyStep (input payload : ℕ) : Cmd :=
  .seq (.rd 10 input 9 2) (.wr payload 9 1 10)

theorem run_payloadCopyStep (input payload : ℕ) (st : St) :
    let final := (Cmd.run (payloadCopyStep input payload) st).1
    (∀ z, z ≠ 10 → final.sc z = st.sc z) ∧
    final.ar = Function.update st.ar payload
      (Function.update (st.ar payload) (st.sc 9+1) (st.ar input (st.sc 9+2))) ∧
    (Cmd.run (payloadCopyStep input payload) st).2 = 3 := by
  simp [payloadCopyStep, Cmd.run_seq, Cmd.run_rd, Cmd.run_wr, St.setSc, St.setAr]
  intro z hz
  simp [hz]

theorem payloadCopyLoop_cost (input payload : ℕ) (st : St) :
    (Cmd.run (.loop 8 9 (payloadCopyStep input payload)) st).2 ≤ 4*st.sc 8+1 := by
  have h := Cmd.loop_cost_le' (b := 8) (c := 9) (body := payloadCopyStep input payload)
    (st := st) 3 (fun t => le_of_eq (run_payloadCopyStep input payload t).2.2)
  simpa [Nat.mul_comm] using h

theorem payloadCopyLoop_output (input payload : ℕ) (hne : input ≠ payload) (st : St) :
    let final := (Cmd.run (.loop 8 9 (payloadCopyStep input payload)) st).1
    (∀ z, z ≠ 9 → z ≠ 10 → final.sc z = st.sc z) ∧
    (∀ a, a ≠ payload → final.ar a = st.ar a) ∧
    ∀ i < st.sc 8, final.ar payload (i+1) = st.ar input (i+2) := by
  let P (j : ℕ) (t : St) :=
    (∀ z, z ≠ 9 → z ≠ 10 → t.sc z = st.sc z) ∧
    (∀ a, a ≠ payload → t.ar a = st.ar a) ∧
    ∀ i < j, t.ar payload (i+1) = st.ar input (i+2)
  apply Cmd.loop_inv P
  · exact ⟨fun _ _ _ => rfl, fun _ _ => rfl, by intro i hi; omega⟩
  · intro j t hj hp
    obtain ⟨hsc, ha, hprefix⟩ := hp
    have hs := run_payloadCopyStep input payload (t.setSc 9 j)
    refine ⟨?_, ?_, ?_⟩
    · intro z hz9 hz10
      exact (hs.1 z hz10).trans (by simpa [St.setSc, hz9] using hsc z hz9 hz10)
    · intro a hap
      rw [hs.2.1]
      simpa [hap] using ha a hap
    · intro i hi
      rw [hs.2.1]
      by_cases hij : i = j
      · subst i
        simp [St.setSc, ha input hne]
      · have hi' : i < j := by omega
        simpa [St.setSc, hij, Nat.add_right_cancel_iff] using hprefix i hi'
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
/-- Load the stored length, skip the tag, and write a payload array header. -/
def copyTaggedPayload (input payload : ℕ) : Cmd :=
  .seq (.setK 11 0) (.seq (.rd 8 input 11 0) (.seq (.decr 8)
    (.seq (.loop 8 9 (payloadCopyStep input payload)) (.wr payload 11 0 8))))

theorem copyTaggedPayload_cost (input payload : ℕ) (st : St) :
    (Cmd.run (copyTaggedPayload input payload) st).2 ≤ 4*(st.ar input 0-1)+9 := by
  have h := payloadCopyLoop_cost input payload
    (((st.setSc 11 0).setSc 8 (st.ar input 0)).setSc 8 (st.ar input 0-1))
  simp only [copyTaggedPayload, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd, Cmd.run_decr,
    Cmd.run_wr, St.setSc_sc, St.setSc_ar, Function.update_apply] at h ⊢
  norm_num at h ⊢
  omega

theorem copyTaggedPayload_output (input payload : ℕ) (hne : input ≠ payload) (st : St) :
    let final := (Cmd.run (copyTaggedPayload input payload) st).1
    (∀ z, z ≠ 8 → z ≠ 9 → z ≠ 10 → z ≠ 11 → final.sc z = st.sc z) ∧
    final.ar payload 0 = st.ar input 0-1 ∧
    (∀ a, a ≠ payload → final.ar a = st.ar a) ∧
    ∀ i < st.ar input 0-1, final.ar payload (i+1) = st.ar input (i+2) := by
  let t := ((st.setSc 11 0).setSc 8 (st.ar input 0)).setSc 8 (st.ar input 0-1)
  have h := payloadCopyLoop_output input payload hne t
  have h8 := h.1 8 (by decide) (by decide)
  have h11 := h.1 11 (by decide) (by decide)
  simp only [copyTaggedPayload, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd, Cmd.run_decr,
    St.setSc_sc, St.setSc_ar, Function.update_apply]
  norm_num
  change (let u := (Cmd.run (.loop 8 9 (payloadCopyStep input payload)) t).1
    let final := (Cmd.run (.wr payload 11 0 8) u).1
    (∀ z, z ≠ 8 → z ≠ 9 → z ≠ 10 → z ≠ 11 → final.sc z = st.sc z) ∧
    final.ar payload 0 = st.ar input 0-1 ∧
    (∀ a, a ≠ payload → final.ar a = st.ar a) ∧
    ∀ i < st.ar input 0-1, final.ar payload (i+1) = st.ar input (i+2))
  simp only [Cmd.run_wr, St.setAr_sc, St.setAr_ar, h8, h11]
  simp only [t, St.setSc_sc, St.setSc_ar, Function.update_apply] at h ⊢
  norm_num at h ⊢
  refine ⟨?_, ?_, ?_⟩
  · intro z hz8 hz9 hz10 hz11
    simpa [hz8, hz11] using h.1 z hz9 hz10
  · intro a ha
    simpa [ha] using h.2.1 a ha
  · intro i hi
    simpa using h.2.2 i hi
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
def successfulAnswerTag (input : ℕ) : Ex :=
  .ifLt (.lit 0) (.rd input (.lit 0))
    (.ifLt (.lit 0) (.rd input (.lit 1)) (.lit 1) (.lit 0)) (.lit 0)

theorem eval_successfulAnswerTag (input : ℕ) (st : St) :
    eval st.sc st.ar (successfulAnswerTag input) =
      if 0 < st.ar input 0 ∧ 0 < st.ar input 1 then 1 else 0 := by
  by_cases h0 : 0 < st.ar input 0 <;> by_cases h1 : 0 < st.ar input 1 <;>
    simp [successfulAnswerTag, eval, h0, h1]

theorem cost_successfulAnswerTag (input : ℕ) (st : St) :
    cost st.sc st.ar (successfulAnswerTag input) ≤ 21 := by
  by_cases h0 : 0 < st.ar input 0 <;> by_cases h1 : 0 < st.ar input 1 <;>
    simp [successfulAnswerTag, cost, eval, h0, h1]

theorem compiled_successfulAnswerTag (input : ℕ) (st : St) :
    Wr (comp (successfulAnswerTag input) 7 12) st 7 12
      (if 0 < st.ar input 0 ∧ 0 < st.ar input 1 then 1 else 0) 21 := by
  have hv : VB 12 (successfulAnswerTag input) := by simp [successfulAnswerTag, VB]
  have h := comp_spec (successfulAnswerTag input) 7 12 st hv (by decide)
  rw [eval_successfulAnswerTag] at h
  exact ⟨h.1,h.2.1,h.2.2.1,h.2.2.2.trans (cost_successfulAnswerTag input st)⟩

def taggedLabelArray (input payload output : ℕ) : Cmd :=
  .seq (comp (successfulAnswerTag input) 7 12)
    (.ifZero 7 (.setK 7 0)
      (.seq (copyTaggedPayload input payload) (guardedLabelArray payload output)))

theorem taggedLabelArray_flag (input payload output : ℕ) (st : St) :
    let t := (Cmd.run (comp (successfulAnswerTag input) 7 12) st).1
    let u := (Cmd.run (copyTaggedPayload input payload) t).1
    (Cmd.run (taggedLabelArray input payload output) st).1.sc 7 =
      if 0 < st.ar input 0 ∧ 0 < st.ar input 1 then
        (Cmd.run (guardedLabelArray payload output) u).1.sc 7 else 0 := by
  have h := (compiled_successfulAnswerTag input st).1
  simp only [taggedLabelArray, Cmd.run_seq, Cmd.run_ifZero, h]
  by_cases ht : 0 < st.ar input 0 ∧ 0 < st.ar input 1 <;>
    simp [ht, Cmd.run_setK]

theorem taggedLabelArray_cost (input payload output : ℕ) (hip : input ≠ payload)
    (hpo : payload ≠ output) (st : St) :
    (Cmd.run (taggedLabelArray input payload output) st).2 ≤
      st.sc 3*(105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+
        98+31*st.sc 3+2*st.sc 0*(2*st.sc 3+6)+4*(st.ar input 0-1) := by
  let t := (Cmd.run (comp (successfulAnswerTag input) 7 12) st).1
  let u := (Cmd.run (copyTaggedPayload input payload) t).1
  have hg := compiled_successfulAnswerTag input st
  have hf := copyTaggedPayload_output input payload hip t
  have h0 : u.sc 0 = st.sc 0 := (hf.1 0 (by decide) (by decide) (by decide) (by decide)).trans
    (hg.2.1 0 (by decide) (by decide))
  have h3 : u.sc 3 = st.sc 3 := (hf.1 3 (by decide) (by decide) (by decide) (by decide)).trans
    (hg.2.1 3 (by decide) (by decide))
  have hcp := copyTaggedPayload_cost input payload t
  have ha : t.ar = st.ar := hg.2.2.1
  rw [ha] at hcp
  have hp := guardedLabelArray_cost payload output hpo u
  rw [h0,h3] at hp
  have hc := hg.2.2.2
  simp only [taggedLabelArray, Cmd.run_seq, Cmd.run_ifZero]
  change (Cmd.run (comp (successfulAnswerTag input) 7 12) st).2 +
    ((if t.sc 7 = 0 then Cmd.run (.setK 7 0) t else
      ((Cmd.run (guardedLabelArray payload output) u).1,
       (Cmd.run (copyTaggedPayload input payload) t).2 +
         (Cmd.run (guardedLabelArray payload output) u).2+1)).2+1)+1 ≤ _
  split_ifs
  · simp only [Cmd.run_setK]
    omega
  · omega
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem taggedLabelArray_success_state (input payload output : ℕ) (st : St)
    (hpos : 0 < st.ar input 0 ∧ 0 < st.ar input 1) :
    (Cmd.run (taggedLabelArray input payload output) st).1 =
      (Cmd.run (guardedLabelArray payload output)
        (Cmd.run (copyTaggedPayload input payload)
          (Cmd.run (comp (successfulAnswerTag input) 7 12) st).1).1).1 := by
  have h := (compiled_successfulAnswerTag input st).1
  simp only [taggedLabelArray, Cmd.run_seq, Cmd.run_ifZero, h, hpos, and_self, ite_true,
    Nat.one_ne_zero, ite_false]
end Factoring.Aux.Ex

