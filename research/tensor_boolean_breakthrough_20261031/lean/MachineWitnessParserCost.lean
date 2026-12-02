import MachineLabelParserCost

/-! Compiled indexed block parsing, output loop, rejection scan and strict framing. Generic Ex/Cmd laws are upstream candidates. Costs use the existing source-machine model. -/

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
def indexedLabel (k index limit v offset a x y : ℕ) : Ex :=
  .lett offset (.add (.lit 1) (.mul (.var index) (.var k)))
    (checkedSizedValue k k limit v (forwardBits k offset a x y))

theorem eval_indexedLabel (k index limit v offset a x y : ℕ)
    (hko : k ≠ offset) (hbo : limit ≠ offset)
    (hlim : limit ≠ v) (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    eval σ A (indexedLabel k index limit v offset a x y) =
      let value := Factoring.Aux.Trial.valFrom 0 ((List.range (σ k)).map
        (fun j => decide (A a (1+σ index*σ k+j) ≠ 0)))
      if value < σ limit then value+1 else 0 := by
  change eval (Function.update σ offset (1+σ index*σ k)) A
    (checkedSizedValue k k limit v (forwardBits k offset a x y)) = _
  rw [eval_checkedForwardBits k k limit v offset a x y hlim hxy hox hoy]
  simp [Function.update, hko, hbo]

theorem cost_indexedLabel (k index limit v offset a x y : ℕ)
    (hko : k ≠ offset) (hlim : limit ≠ v) (hxy : x ≠ y)
    (hox : offset ≠ x) (hoy : offset ≠ y)
    (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    cost σ A (indexedLabel k index limit v offset a x y) ≤
      103+σ k*(10*2^(σ k)+2*σ k+59+4*σ index) := by
  have hc := cost_checkedSizedValue k k limit v (forwardBits k offset a x y)
    hlim (Function.update σ offset (1+σ index*σ k)) A
  have hf := cost_forwardBits k offset a x y hxy hox hoy
    (Function.update σ offset (1+σ index*σ k)) A
  simp only [Function.update_apply, hko, ite_false] at hf
  change (1+(1+1+σ k*(2*σ index+6)+8)+2*(σ index*σ k)+12)+
    cost (Function.update σ offset (1+σ index*σ k)) A
      (checkedSizedValue k k limit v (forwardBits k offset a x y))+12 ≤ _
  nlinarith
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem compiled_indexedLabel_spec (k index limit v offset a x y d tmp : ℕ)
    (hko : k ≠ offset) (hbo : limit ≠ offset)
    (hlim : limit ≠ v) (hxy : x ≠ y) (hox : offset ≠ x) (hoy : offset ≠ y)
    (hVB : VB tmp (indexedLabel k index limit v offset a x y)) (hd : d < tmp) (st : St) :
    Wr (comp (indexedLabel k index limit v offset a x y) d tmp) st d tmp
      (let value := Factoring.Aux.Trial.valFrom 0 ((List.range (st.sc k)).map
        (fun j => decide (st.ar a (1+st.sc index*st.sc k+j) ≠ 0)))
       if value < st.sc limit then value+1 else 0)
      (103+st.sc k*(10*2^(st.sc k)+2*st.sc k+59+4*st.sc index)) := by
  have h := comp_spec (indexedLabel k index limit v offset a x y) d tmp st hVB hd
  rw [eval_indexedLabel k index limit v offset a x y hko hbo hlim hxy hox hoy] at h
  exact ⟨h.1,h.2.1,h.2.2.1,h.2.2.2.trans
    (cost_indexedLabel k index limit v offset a x y hko hlim hxy hox hoy st.sc st.ar)⟩
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem Wr.seq_write {c : Cmd} {st : St} {d tmp value C : ℕ}
    (hw : Wr c st d tmp value C) (out index offset : ℕ)
    (hi : index < tmp) (hid : index ≠ d) :
    let result := Cmd.run (.seq c (.wr out index offset d)) st
    result.1.sc d = value ∧
    (∀ z < tmp, z ≠ d → result.1.sc z = st.sc z) ∧
    result.1.ar = Function.update st.ar out
      (Function.update (st.ar out) (st.sc index+offset) value) ∧
    result.2 ≤ C+2 := by
  dsimp only
  simp only [Cmd.run_seq, Cmd.run_wr, St.setAr_sc, St.setAr_ar]
  rw [hw.1, hw.2.1 index hi hid, hw.2.2.1]
  refine ⟨rfl,hw.2.1,rfl,?_⟩
  have hc := hw.2.2.2
  omega
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
def labelWriteStep (input output : ℕ) : Cmd :=
  .seq (comp (indexedLabel 0 1 2 3 4 input 5 6) 7 8) (.wr output 1 1 7)

theorem run_labelWriteStep (input output : ℕ) (st : St) :
    let result := Cmd.run (labelWriteStep input output) st
    result.1.sc 7 = eval st.sc st.ar (indexedLabel 0 1 2 3 4 input 5 6) ∧
    (∀ z < 8, z ≠ 7 → result.1.sc z = st.sc z) ∧
    result.1.ar = Function.update st.ar output
      (Function.update (st.ar output) (st.sc 1+1)
        (eval st.sc st.ar (indexedLabel 0 1 2 3 4 input 5 6))) ∧
    result.2 ≤ 105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 1) := by
  have hVB : VB 8 (indexedLabel 0 1 2 3 4 input 5 6) := by
    simp [indexedLabel, checkedSizedValue, ifEq, forwardBits, bitRd, VB]
  have h := comp_spec (indexedLabel 0 1 2 3 4 input 5 6) 7 8 st hVB (by decide)
  have hc := cost_indexedLabel 0 1 2 3 4 input 5 6
    (by decide) (by decide) (by decide) (by decide) (by decide) st.sc st.ar
  have hw := h.seq_write output 1 1 (by decide) (by decide)
  exact ⟨hw.1,hw.2.1,hw.2.2.1,hw.2.2.2.trans (by omega)⟩
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem labelWriteLoop_cost (input output : ℕ) (st : St) :
    (Cmd.run (.loop 3 1 (labelWriteStep input output)) st).2 ≤
      st.sc 3 * (105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+1 := by
  apply Cmd.loop_cost_le (fun _ t => t.sc 0 = st.sc 0)
    (105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)) rfl
  · intro j t hj hp
    have h := (run_labelWriteStep input output (t.setSc 1 j)).2.1 0 (by decide) (by decide)
    exact h.trans (by simpa using hp)
  · intro j t hj hp
    have h := (run_labelWriteStep input output (t.setSc 1 j)).2.2.2
    simp only [St.setSc_sc, Function.update_apply] at h
    norm_num at h
    rw [hp] at h
    apply h.trans
    apply Nat.add_le_add_left
    apply Nat.mul_le_mul_left
    omega
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem labelWriteLoop_output (input output : ℕ) (hne : input ≠ output) (st : St) :
    let final := (Cmd.run (.loop 3 1 (labelWriteStep input output)) st).1
    final.sc 0 = st.sc 0 ∧ final.sc 2 = st.sc 2 ∧ final.sc 3 = st.sc 3 ∧
    (∀ a, a ≠ output → final.ar a = st.ar a) ∧
    ∀ i < st.sc 3, final.ar output (i+1) =
      eval (st.setSc 1 i).sc st.ar (indexedLabel 0 1 2 3 4 input 5 6) := by
  let P : ℕ → St → Prop := fun j t =>
    t.sc 0 = st.sc 0 ∧ t.sc 2 = st.sc 2 ∧ t.sc 3 = st.sc 3 ∧
    (∀ a, a ≠ output → t.ar a = st.ar a) ∧
    ∀ i < j, t.ar output (i+1) =
      eval (st.setSc 1 i).sc st.ar (indexedLabel 0 1 2 3 4 input 5 6)
  apply Cmd.loop_inv P
  · exact ⟨rfl,rfl,rfl,fun _ _ => rfl,by intro i hi; omega⟩
  · intro j t hj hp
    obtain ⟨h0,h2,h3,ha,hprefix⟩ := hp
    have hs := run_labelWriteStep input output (t.setSc 1 j)
    have hv : eval (t.setSc 1 j).sc (t.setSc 1 j).ar (indexedLabel 0 1 2 3 4 input 5 6) =
        eval (st.setSc 1 j).sc st.ar (indexedLabel 0 1 2 3 4 input 5 6) := by
      rw [eval_indexedLabel _ _ _ _ _ _ _ _ (by decide) (by decide) (by decide)
          (by decide) (by decide) (by decide),
        eval_indexedLabel _ _ _ _ _ _ _ _ (by decide) (by decide) (by decide)
          (by decide) (by decide) (by decide)]
      simp [St.setSc, h0, h2, ha input hne]
    refine ⟨?_,?_,?_,?_,?_⟩
    · exact (hs.2.1 0 (by decide) (by decide)).trans (by simpa using h0)
    · exact (hs.2.1 2 (by decide) (by decide)).trans (by simpa using h2)
    · exact (hs.2.1 3 (by decide) (by decide)).trans (by simpa using h3)
    · intro a hao
      rw [hs.2.2.1]
      simpa [hao] using ha a hao
    · intro i hi
      rw [hs.2.2.1]
      by_cases hij : i = j
      · subst i
        simpa using hv
      · have hlt : i < j := by omega
        simpa [St.setSc, hij, Nat.add_right_cancel_iff] using hprefix i hlt
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
def labelArrayLoop (input output : ℕ) : Cmd :=
  .seq (.loop 3 1 (labelWriteStep input output))
    (.seq (.setK 7 0) (.wr output 7 0 3))

theorem labelArrayLoop_output (input output : ℕ) (hne : input ≠ output) (st : St) :
    let final := (Cmd.run (labelArrayLoop input output) st).1
    final.ar output 0 = st.sc 3 ∧
    (∀ a, a ≠ output → final.ar a = st.ar a) ∧
    ∀ i < st.sc 3, final.ar output (i+1) =
      eval (st.setSc 1 i).sc st.ar (indexedLabel 0 1 2 3 4 input 5 6) := by
  have h := labelWriteLoop_output input output hne st
  simp only [labelArrayLoop, Cmd.run_seq, Cmd.run_setK, Cmd.run_wr,
    St.setSc_sc, St.setSc_ar, St.setAr_ar]
  norm_num
  rw [h.2.2.1]
  refine ⟨rfl,?_,?_⟩
  · intro a ha
    simpa [ha] using h.2.2.2.1 a ha
  · intro i hi
    simpa using h.2.2.2.2 i hi

theorem labelArrayLoop_cost (input output : ℕ) (st : St) :
    (Cmd.run (labelArrayLoop input output) st).2 ≤
      st.sc 3*(105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+5 := by
  have h := labelWriteLoop_cost input output st
  simp only [labelArrayLoop, Cmd.run_seq, Cmd.run_setK, Cmd.run_wr]
  omega
end Factoring.Aux.Ex

namespace Factoring.Aux
theorem iterF_all_positive (f : ℕ → ℕ) (n : ℕ) :
    iterF (fun j s => if 0 < f j then s else 0) 1 n =
      if ∀ j < n, 0 < f j then 1 else 0 := by
  induction n with
  | zero => simp [iterF]
  | succ n ih =>
    simp only [iterF, ih, Nat.forall_lt_succ_right]
    split_ifs <;> simp_all
namespace Ex
def allLabelsValid (a x y : ℕ) : Ex :=
  .iter x y (.rd a (.lit 0)) (.lit 1)
    (.ifLt (.lit 0) (.rd a (.add (.var x) (.lit 1))) (.var y) (.lit 0))

theorem eval_allLabelsValid (a x y : ℕ) (hxy : x ≠ y)
    (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    eval σ A (allLabelsValid a x y) =
      if ∀ j < A a 0, 0 < A a (j+1) then 1 else 0 := by
  have body (j s : ℕ) :
      eval (Function.update (Function.update σ x j) y s) A
        (.ifLt (.lit 0) (.rd a (.add (.var x) (.lit 1))) (.var y) (.lit 0)) =
      if 0 < A a (j+1) then s else 0 := by
    simp [eval, Function.update, hxy]
  change iterF _ 1 (A a 0) = _
  simp_rw [body]
  exact iterF_all_positive _ _

theorem cost_allLabelsValid (a x y : ℕ) (σ : ℕ → ℕ) (A : ℕ → ℕ → ℕ) :
    cost σ A (allLabelsValid a x y) = 18+31*A a 0 := by
  simp [allLabelsValid, cost, eval, Finset.sum_const, Nat.mul_comm]
end Ex
end Factoring.Aux

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem compiled_allLabelsValid (a x y d tmp : ℕ) (hxy : x ≠ y)
    (hx : x < tmp) (hy : y < tmp) (hd : d < tmp) (st : St) :
    Wr (comp (allLabelsValid a x y) d tmp) st d tmp
      (if ∀ j < st.ar a 0, 0 < st.ar a (j+1) then 1 else 0)
      (18+31*st.ar a 0) := by
  have hVB : VB tmp (allLabelsValid a x y) := by simp [allLabelsValid, VB, hx, hy]
  have h := comp_spec (allLabelsValid a x y) d tmp st hVB hd
  rw [eval_allLabelsValid a x y hxy, cost_allLabelsValid] at h
  exact h
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
def checkedLabelArray (input output : ℕ) : Cmd :=
  .seq (labelArrayLoop input output) (comp (allLabelsValid output 5 6) 7 8)

theorem checkedLabelArray_output (input output : ℕ) (hne : input ≠ output) (st : St) :
    let final := (Cmd.run (checkedLabelArray input output) st).1
    final.sc 7 = (if ∀ i < st.sc 3,
      0 < eval (st.setSc 1 i).sc st.ar (indexedLabel 0 1 2 3 4 input 5 6)
      then 1 else 0) ∧
    final.ar = (Cmd.run (labelArrayLoop input output) st).1.ar := by
  have hl := labelArrayLoop_output input output hne st
  have hs := compiled_allLabelsValid output 5 6 7 8 (by decide) (by decide)
    (by decide) (by decide) (Cmd.run (labelArrayLoop input output) st).1
  have hp : (∀ i < (Cmd.run (labelArrayLoop input output) st).1.ar output 0,
      0 < (Cmd.run (labelArrayLoop input output) st).1.ar output (i+1)) ↔
      (∀ i < st.sc 3, 0 < eval (st.setSc 1 i).sc st.ar
        (indexedLabel 0 1 2 3 4 input 5 6)) := by
    rw [hl.1]
    constructor <;> intro h i hi
    · simpa only [hl.2.2 i hi] using h i hi
    · simpa only [hl.2.2 i hi] using h i hi
  simp only [checkedLabelArray, Cmd.run_seq]
  exact ⟨hs.1.trans (by simp only [hp]), hs.2.2.1⟩

theorem checkedLabelArray_cost (input output : ℕ) (hne : input ≠ output) (st : St) :
    (Cmd.run (checkedLabelArray input output) st).2 ≤
      st.sc 3*(105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+24+31*st.sc 3 := by
  have hl := labelArrayLoop_output input output hne st
  have hc := labelArrayLoop_cost input output st
  have hs := compiled_allLabelsValid output 5 6 7 8 (by decide) (by decide)
    (by decide) (by decide) (Cmd.run (labelArrayLoop input output) st).1
  have hsc := hs.2.2.2
  rw [hl.1] at hsc
  simp only [checkedLabelArray, Cmd.run_seq]
  omega
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
def labelInputLength (input : ℕ) : Ex :=
  ifEq (.rd input (.lit 0)) (.mul (.var 3) (.var 0)) (.lit 1) (.lit 0)
theorem eval_labelInputLength (input : ℕ) (st : St) :
    eval st.sc st.ar (labelInputLength input) =
      if st.ar input 0 = st.sc 3 * st.sc 0 then 1 else 0 := by
  by_cases h : st.ar input 0 = st.sc 3 * st.sc 0
  · simp [labelInputLength, eval_ifEq, eval, h]
  · simp [labelInputLength, eval_ifEq, eval, h]
theorem cost_labelInputLength (input : ℕ) (st : St) :
    cost st.sc st.ar (labelInputLength input) ≤ 39+2*st.sc 0*(2*st.sc 3+6) := by
  by_cases h₁ : st.ar input 0 < st.sc 3 * st.sc 0 <;>
    by_cases h₂ : st.sc 3 * st.sc 0 < st.ar input 0 <;>
    simp [labelInputLength, ifEq, cost, eval, h₁, h₂, Nat.mul_assoc] <;> omega
theorem compiled_labelInputLength (input : ℕ) (st : St) :
    Wr (comp (labelInputLength input) 7 8) st 7 8
      (if st.ar input 0 = st.sc 3 * st.sc 0 then 1 else 0)
      (39+2*st.sc 0*(2*st.sc 3+6)) := by
  have hv : VB 8 (labelInputLength input) := by simp [labelInputLength, ifEq, VB]
  have h := comp_spec (labelInputLength input) 7 8 st hv (by decide)
  rw [eval_labelInputLength] at h
  exact ⟨h.1, h.2.1, h.2.2.1, h.2.2.2.trans (cost_labelInputLength input st)⟩

def guardedLabelArray (input output : ℕ) : Cmd :=
  .seq (comp (labelInputLength input) 7 8)
    (.ifZero 7 (.setK 7 0) (checkedLabelArray input output))
end Factoring.Aux.Ex

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem guardedLabelArray_acceptance (input output : ℕ) (hne : input ≠ output) (st : St) :
    (Cmd.run (guardedLabelArray input output) st).1.sc 7 =
      if st.ar input 0 = st.sc 3 * st.sc 0 ∧
        ∀ i < st.sc 3, 0 < eval (st.setSc 1 i).sc st.ar
          (indexedLabel 0 1 2 3 4 input 5 6) then 1 else 0 := by
  let t := (Cmd.run (comp (labelInputLength input) 7 8) st).1
  have hg := compiled_labelInputLength input st
  have h0 : t.sc 0 = st.sc 0 := hg.2.1 0 (by decide) (by decide)
  have h2 : t.sc 2 = st.sc 2 := hg.2.1 2 (by decide) (by decide)
  have h3 : t.sc 3 = st.sc 3 := hg.2.1 3 (by decide) (by decide)
  have ha : t.ar = st.ar := hg.2.2.1
  have hv (i : ℕ) : eval (t.setSc 1 i).sc t.ar (indexedLabel 0 1 2 3 4 input 5 6) =
      eval (st.setSc 1 i).sc st.ar (indexedLabel 0 1 2 3 4 input 5 6) := by
    rw [eval_indexedLabel _ _ _ _ _ _ _ _ (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide),
      eval_indexedLabel _ _ _ _ _ _ _ _ (by decide) (by decide) (by decide)
        (by decide) (by decide) (by decide)]
    simp [St.setSc, h0, h2, ha]
  have hb := (checkedLabelArray_output input output hne t).1
  simp only [guardedLabelArray, Cmd.run_seq, Cmd.run_ifZero]
  change (if t.sc 7 = 0 then Cmd.run (.setK 7 0) t
    else Cmd.run (checkedLabelArray input output) t).1.sc 7 = _
  have h7 : t.sc 7 = (if st.ar input 0 = st.sc 3 * st.sc 0 then 1 else 0) := hg.1
  by_cases hlen : st.ar input 0 = st.sc 3 * st.sc 0
  · simp only [hlen, ite_true] at h7
    simp only [h7, Nat.one_ne_zero, ite_false]
    rw [hb]
    simp only [h3, hv, hlen, true_and]
  · simp only [hlen, ite_false] at h7
    simp [h7, Cmd.run_setK, hlen]

theorem guardedLabelArray_cost (input output : ℕ) (hne : input ≠ output) (st : St) :
    (Cmd.run (guardedLabelArray input output) st).2 ≤
      st.sc 3*(105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+
        65+31*st.sc 3+2*st.sc 0*(2*st.sc 3+6) := by
  let t := (Cmd.run (comp (labelInputLength input) 7 8) st).1
  have hg := compiled_labelInputLength input st
  have h0 : t.sc 0 = st.sc 0 := hg.2.1 0 (by decide) (by decide)
  have h3 : t.sc 3 = st.sc 3 := hg.2.1 3 (by decide) (by decide)
  have hc := checkedLabelArray_cost input output hne t
  rw [h0, h3] at hc
  have hgc := hg.2.2.2
  simp only [guardedLabelArray, Cmd.run_seq, Cmd.run_ifZero]
  change (Cmd.run (comp (labelInputLength input) 7 8) st).2 +
    ((if t.sc 7 = 0 then Cmd.run (.setK 7 0) t
      else Cmd.run (checkedLabelArray input output) t).2 + 1) + 1 ≤ _
  split_ifs
  · simp only [Cmd.run_setK]
    omega
  · omega
end Factoring.Aux.Ex
namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
theorem guardedLabelArray_arrays (input output : ℕ) (hne : input ≠ output) (st : St)
    (hlen : st.ar input 0 = st.sc 3 * st.sc 0) :
    (Cmd.run (guardedLabelArray input output) st).1.ar =
      (Cmd.run (labelArrayLoop input output)
        (Cmd.run (comp (labelInputLength input) 7 8) st).1).1.ar := by
  have hg := compiled_labelInputLength input st
  have h7 := hg.1
  simp only [hlen, ite_true] at h7
  simp only [guardedLabelArray, Cmd.run_seq, Cmd.run_ifZero, h7, Nat.one_ne_zero, ite_false]
  exact (checkedLabelArray_output input output hne _).2
end Factoring.Aux.Ex
