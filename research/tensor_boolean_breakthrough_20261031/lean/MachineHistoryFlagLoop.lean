import MachineHistoryRecordParser

/-! Sequential history decoding with actual stored headers, cursor updates, flags, metadata and summed source costs. Input-history representation is explicit; oracle output production is excluded. -/

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem historyFlagLoop_output (B n source input payload output flags k N : ℕ)
    (hsi : source ≠ input) (hsp : source ≠ payload) (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hfi : flags ≠ input) (hfp : flags ≠ payload) (hfo : flags ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (answers : ℕ → MachineDecompositionAnswer n) (offset : ℕ → ℕ)
    (hwidth : st.sc 0 = Nat.size B+1) (hb : st.sc 2 = 2*B) (hn : st.sc 3 = n+1)
    (hbound : st.sc (k+8) = N) (hstart : st.sc (k+2) = offset 0)
    (hoff : ∀ j < N, offset (j+1) = offset j + ((encodeParsedMachineOutput (answers j)).length+1))
    (hlen : ∀ j < N, st.ar source (offset j) = (encodeParsedMachineOutput (answers j)).length)
    (hbits : ∀ j < N, ∀ b (h : b < (encodeParsedMachineOutput (answers j)).length),
      decide (st.ar source (offset j+(b+1)) ≠ 0) = (encodeParsedMachineOutput (answers j))[b]) :
    let final := (Cmd.run (.loop (k+8) (k+7) (flagRecord source input payload output flags k)) st).1
    final.sc (k+2) = offset N ∧
    (∀ z, z = 0 ∨ z = 2 ∨ z = 3 → final.sc z = st.sc z) ∧
    (∀ a, a ≠ input → a ≠ payload → a ≠ output → a ≠ flags → final.ar a = st.ar a) ∧
    (∀ i < N, final.ar flags (i+1) = if (machineAnswerDecoder B n (answers i)).isSome then 1 else 0) := by
  let P (j : ℕ) (t : St) :=
    t.sc (k+2) = offset j ∧
    (∀ z, z = 0 ∨ z = 2 ∨ z = 3 → t.sc z = st.sc z) ∧
    (∀ a, a ≠ input → a ≠ payload → a ≠ output → a ≠ flags → t.ar a = st.ar a) ∧
    (∀ i < j, t.ar flags (i+1) = if (machineAnswerDecoder B n (answers i)).isSome then 1 else 0)
  have hloop : P (st.sc (k+8))
      (Cmd.run (.loop (k+8) (k+7) (flagRecord source input payload output flags k)) st).1 := by
    apply Cmd.loop_inv P
    · exact ⟨hstart, fun _ _ => rfl, fun _ _ _ _ _ => rfl, by intro i hi; omega⟩
    · intro j t hj hp
      obtain ⟨hcur,hsc,ha,hprefix⟩ := hp
      have hjN : j < N := by simpa only [hbound] using hj
      let q := t.setSc (k+7) j
      have hqcur : q.sc (k+2) = offset j := by
        simpa [q, St.setSc, show k+2 ≠ k+7 by omega] using hcur
      have hqidx : q.sc (k+7) = j := by simp [q, St.setSc]
      have hqsource : q.ar source = st.ar source := ha source hsi hsp hso hsf
      have hqsc (z : ℕ) (hz : z = 0 ∨ z = 2 ∨ z = 3) : q.sc z = st.sc z := by
        have hzi : z ≠ k+7 := by rcases hz with rfl | rfl | rfl <;> omega
        simpa [q, St.setSc, hzi] using hsc z hz
      have hqlen : q.ar source (q.sc (k+2)) = (encodeParsedMachineOutput (answers j)).length := by
        rw [hqsource, hqcur]
        exact hlen j hjN
      have hf := flagRecord_frame source input payload output flags k hsi hip hpo hk hv q
      have hr := run_flagRecord source input payload output flags k hsi hip hpo hfi hfp hfo hk hv q
      have hnew := flagRecord_machineAnswer_decoder B n source input payload output flags k
        hsi hip hpo hfi hfp hfo hk hv q (answers j)
        ((hqsc 0 (Or.inl rfl)).trans hwidth)
        ((hqsc 2 (Or.inr (Or.inl rfl))).trans hb)
        ((hqsc 3 (Or.inr (Or.inr rfl))).trans hn) hqlen
        (by intro b h; rw [hqsource, hqcur]; exact hbits j hjN b h)
      rw [hqidx] at hnew
      refine ⟨?_, ?_, ?_, ?_⟩
      · rw [hf.2.2.2, hqlen, hqcur]
        exact (hoff j hjN).symm
      · intro z hz
        exact (hf.1 z hz).trans (hqsc z hz)
      · intro a hai hap hao haf
        exact (hf.2.1 a hai hap hao haf).trans (ha a hai hap hao haf)
      · intro i hi
        by_cases hij : i = j
        · simpa only [hij] using hnew
        · have hiold : i < j := by omega
          have hne : i+1 ≠ q.sc (k+7)+1 := by rw [hqidx]; omega
          rw [hr.2.1]
          simpa only [Function.update_self, Function.update_of_ne hne, q, St.setSc_ar] using hprefix i hiold
  simpa only [hbound] using hloop
end TensorBoundaryBounds
namespace Factoring.Aux.Copied.PLib
open Factoring.Aux Factoring.Aux.Ex
open scoped BigOperators
theorem historyFlagLoop_cost (source input payload output flags k N : ℕ)
    (hsi : source ≠ input) (hsp : source ≠ payload) (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (offset len : ℕ → ℕ)
    (hbound : st.sc (k+8) = N) (hstart : st.sc (k+2) = offset 0)
    (hoff : ∀ j < N, offset (j+1) = offset j + (len j+1))
    (hlen : ∀ j < N, st.ar source (offset j) = len j) :
    (Cmd.run (.loop (k+8) (k+7) (flagRecord source input payload output flags k)) st).2 ≤
      (∑ j ∈ Finset.range N,
        (st.sc 3*(105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+
          98+31*st.sc 3+2*st.sc 0*(2*st.sc 3+6)+4*(len j-1)+14*(len j+1)+31))+1 := by
  let P (j : ℕ) (t : St) := t.sc (k+2) = offset j ∧ t.sc 0 = st.sc 0 ∧
    t.sc 3 = st.sc 3 ∧ t.ar source = st.ar source
  let K (j : ℕ) := st.sc 3*(105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+
    98+31*st.sc 3+2*st.sc 0*(2*st.sc 3+6)+4*(len j-1)+14*(len j+1)+30
  have hloop := loop_cost_sum (b := k+8) (c := k+7)
    (body := flagRecord source input payload output flags k) (st := st) P K
    ⟨hstart,rfl,rfl,rfl⟩
  have hstep : ∀ j t, j < st.sc (k+8) → P j t →
      P (j+1) (Cmd.run (flagRecord source input payload output flags k) (t.setSc (k+7) j)).1 := by
    intro j t hj hp
    obtain ⟨hc,h0,h3,ha⟩ := hp
    have hjN : j < N := by simpa only [hbound] using hj
    let q := t.setSc (k+7) j
    have hf := flagRecord_frame source input payload output flags k hsi hip hpo hk hv q
    have hqcur : q.sc (k+2) = offset j := by simpa [q, St.setSc] using hc
    have hq0 : q.sc 0 = st.sc 0 := by simpa [q, St.setSc, show 0 ≠ k+7 by omega] using h0
    have hq3 : q.sc 3 = st.sc 3 := by simpa [q, St.setSc, show 3 ≠ k+7 by omega] using h3
    refine ⟨?_, (hf.1 0 (Or.inl rfl)).trans hq0,
      (hf.1 3 (Or.inr (Or.inr rfl))).trans hq3,
      (hf.2.1 source hsi hsp hso hsf).trans ha⟩
    rw [hf.2.2.2, hqcur]
    change offset j+(t.ar source (offset j)+1) = offset (j+1)
    rw [ha, hlen j hjN]
    exact (hoff j hjN).symm
  have hcost : ∀ j t, j < st.sc (k+8) → P j t →
      (Cmd.run (flagRecord source input payload output flags k) (t.setSc (k+7) j)).2 ≤ K j := by
    intro j t hj hp
    obtain ⟨hc,h0,h3,ha⟩ := hp
    have h := flagRecord_cost source input payload output flags k hsi hip hpo hk (t.setSc (k+7) j)
    have hjN : j < N := by simpa only [hbound] using hj
    simpa [K, St.setSc, show 0 ≠ k+7 by omega, show 3 ≠ k+7 by omega,
      hc,h0,h3,ha,hlen j hjN] using h
  have result := hloop hstep hcost
  simpa only [hbound, K, Nat.add_assoc] using result
end Factoring.Aux.Copied.PLib
namespace Factoring.Aux.Copied.PLib
open Factoring.Aux.Ex
theorem historyFlagLoop_high_frame (source input payload output flags k z : ℕ)
    (hsi : source ≠ input) (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (hz : k+8 ≤ z) (st : St) :
    (Cmd.run (.loop (k+8) (k+7) (flagRecord source input payload output flags k)) st).1.sc z = st.sc z := by
  apply Cmd.loop_inv (fun _ t => t.sc z = st.sc z) rfl
  intro j t hj hp
  have hf := (flagRecord_frame source input payload output flags k hsi hip hpo hk hv
    (t.setSc (k+7) j)).2.2.1 z (by omega)
  exact hf.trans (by simpa [St.setSc, show z ≠ k+7 by omega] using hp)

def historyFlags (source input payload output flags k : ℕ) : Cmd :=
  .seq (.setK (k+9) 0) (.seq (.rd (k+8) source (k+9) 0)
    (.seq (.setK (k+2) 1)
      (.seq (.loop (k+8) (k+7) (flagRecord source input payload output flags k))
        (.wr flags (k+9) 0 (k+8)))))

theorem historyFlags_run (source input payload output flags k : ℕ)
    (hsi : source ≠ input) (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k) (st : St) :
    let t := ((st.setSc (k+9) 0).setSc (k+8) (st.ar source 0)).setSc (k+2) 1
    let result := Cmd.run (.loop (k+8) (k+7) (flagRecord source input payload output flags k)) t
    Cmd.run (historyFlags source input payload output flags k) st =
      (result.1.setAr flags 0 (st.ar source 0), result.2+8) := by
  let t := ((st.setSc (k+9) 0).setSc (k+8) (st.ar source 0)).setSc (k+2) 1
  have h8 := historyFlagLoop_high_frame source input payload output flags k (k+8)
    hsi hip hpo hk hv (by omega) t
  have h9 := historyFlagLoop_high_frame source input payload output flags k (k+9)
    hsi hip hpo hk hv (by omega) t
  simp only [historyFlags, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd, St.setSc_sc,
    St.setSc_ar, Function.update_self, Nat.add_zero]
  change ((Cmd.run (.wr flags (k+9) 0 (k+8))
    (Cmd.run (.loop (k+8) (k+7) (flagRecord source input payload output flags k)) t).1).1,
    1+(1+(1+((Cmd.run (.loop (k+8) (k+7) (flagRecord source input payload output flags k)) t).2+
      (Cmd.run (.wr flags (k+9) 0 (k+8))
        (Cmd.run (.loop (k+8) (k+7) (flagRecord source input payload output flags k)) t).1).2+1)+1)+1)+1) = _
  simp only [Cmd.run_wr, h8, h9]
  simp [t, St.setSc, Nat.add_assoc]
  omega
end Factoring.Aux.Copied.PLib
namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib
theorem historyFlags_output (B n source input payload output flags k N : ℕ)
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
    let final := (Cmd.run (historyFlags source input payload output flags k) st).1
    final.ar flags 0 = N ∧
    (∀ i < N, final.ar flags (i+1) = if (machineAnswerDecoder B n (answers i)).isSome then 1 else 0) ∧
    final.sc (k+2) = offset N ∧
    (∀ z, z = 0 ∨ z = 2 ∨ z = 3 → final.sc z = st.sc z) ∧
    (∀ a, a ≠ input → a ≠ payload → a ≠ output → a ≠ flags → final.ar a = st.ar a) := by
  let t := ((st.setSc (k+9) 0).setSc (k+8) (st.ar source 0)).setSc (k+2) 1
  have ht (z : ℕ) (hz : z < k) : t.sc z = st.sc z := by
    simp [t, St.setSc, show z ≠ k+9 by omega, show z ≠ k+8 by omega, show z ≠ k+2 by omega]
  have h := historyFlagLoop_output B n source input payload output flags k N
    hsi hsp hso hsf hip hpo hfi hfp hfo hk hv t answers offset
    ((ht 0 (by omega)).trans hwidth) ((ht 2 (by omega)).trans hb) ((ht 3 (by omega)).trans hn)
    (by simp [t, St.setSc, hcount]) (by simp [t, St.setSc, hstart]) hoff hlen hbits
  rw [historyFlags_run source input payload output flags k hsi hip hpo hk hv st]
  change ((Cmd.run (.loop (k+8) (k+7) (flagRecord source input payload output flags k)) t).1.setAr
    flags 0 (st.ar source 0)).ar flags 0 = N ∧ _
  simp only [St.setAr_sc, St.setAr_ar, Function.update_self]
  refine ⟨hcount, ?_, h.1, ?_, ?_⟩
  · intro i hi
    simpa using h.2.2.2 i hi
  · intro z hz
    exact (h.2.1 z hz).trans (ht z (by rcases hz with rfl | rfl | rfl <;> omega))
  · intro a hai hap hao haf
    simpa only [Function.update_of_ne haf, t, St.setSc_ar] using h.2.2.1 a hai hap hao haf
end TensorBoundaryBounds

namespace Factoring.Aux.Copied.PLib
open Factoring.Aux.Ex
open scoped BigOperators
theorem historyFlags_cost (source input payload output flags k N : ℕ)
    (hsi : source ≠ input) (hsp : source ≠ payload) (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (offset len : ℕ → ℕ)
    (hcount : st.ar source 0 = N) (hstart : offset 0 = 1)
    (hoff : ∀ j < N, offset (j+1) = offset j + (len j+1))
    (hlen : ∀ j < N, st.ar source (offset j) = len j) :
    (Cmd.run (historyFlags source input payload output flags k) st).2 ≤
      (∑ j ∈ Finset.range N,
        (st.sc 3*(105+st.sc 0*(10*2^(st.sc 0)+2*st.sc 0+59+4*st.sc 3)+1)+
          98+31*st.sc 3+2*st.sc 0*(2*st.sc 3+6)+4*(len j-1)+14*(len j+1)+31))+9 := by
  let t := ((st.setSc (k+9) 0).setSc (k+8) (st.ar source 0)).setSc (k+2) 1
  have ht (z : ℕ) (hz : z < k) : t.sc z = st.sc z := by
    simp [t, St.setSc, show z ≠ k+9 by omega, show z ≠ k+8 by omega, show z ≠ k+2 by omega]
  have h := historyFlagLoop_cost source input payload output flags k N hsi hsp hso hsf hip hpo hk hv
    t offset len (by simp [t, St.setSc, hcount]) (by simp [t, St.setSc, hstart]) hoff hlen
  rw [ht 0 (by omega), ht 3 (by omega)] at h
  rw [historyFlags_run source input payload output flags k hsi hip hpo hk hv st]
  change (Cmd.run (.loop (k+8) (k+7) (flagRecord source input payload output flags k)) t).2+8 ≤ _
  omega
end Factoring.Aux.Copied.PLib
