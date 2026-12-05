import MachineAcceptedFlagCount
namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
def acceptedPositionStep (flags positions : ℕ) : Cmd :=
  .seq (.rd 10 flags 9 1) (.ifZero 10 .skip
    (.seq (.copy 13 9) (.seq (.incr 13) (.seq (.wr positions 11 1 13) (.incr 11)))))

theorem run_acceptedPositionStep (flags positions : ℕ) (st : St) :
    let final := (Cmd.run (acceptedPositionStep flags positions) st).1
    final.sc 11 = (if st.ar flags (st.sc 9+1) = 0 then st.sc 11 else st.sc 11+1) ∧
    (∀ z, z ≠ 10 → z ≠ 11 → z ≠ 13 → final.sc z = st.sc z) ∧
    final.ar = (if st.ar flags (st.sc 9+1) = 0 then st.ar else
      Function.update st.ar positions
        (Function.update (st.ar positions) (st.sc 11+1) (st.sc 9+1))) ∧
    (Cmd.run (acceptedPositionStep flags positions) st).2 ≤ 10 := by
  by_cases hz : st.ar flags (st.sc 9+1) = 0 <;>
    simp [acceptedPositionStep, Cmd.run_seq, Cmd.run_rd, Cmd.run_ifZero, Cmd.run_skip,
      Cmd.run_copy, Cmd.run_incr, Cmd.run_wr, St.setSc, St.setAr, hz]
  all_goals intro z hz10 hz11 hz13; simp [hz10, hz11, hz13]

theorem acceptedPositionLoop_cost (flags positions : ℕ) (st : St) :
    (Cmd.run (.loop 8 9 (acceptedPositionStep flags positions)) st).2 ≤ 11*st.sc 8+1 := by
  have h := Cmd.loop_cost_le' (b := 8) (c := 9) (body := acceptedPositionStep flags positions)
    (st := st) 10 (fun t => (run_acceptedPositionStep flags positions t).2.2.2)
  simpa [Nat.mul_comm] using h

theorem acceptedPositionLoop_output (flags positions : ℕ) (hne : flags ≠ positions)
    (st : St) (hzero : st.sc 11 = 0) :
    let final := (Cmd.run (.loop 8 9 (acceptedPositionStep flags positions)) st).1
    final.sc 11 = Nat.count (fun i => 0 < st.ar flags (i+1)) (st.sc 8) ∧
    (∀ z, z ≠ 9 → z ≠ 10 → z ≠ 11 → z ≠ 13 → final.sc z = st.sc z) ∧
    (∀ a, a ≠ positions → final.ar a = st.ar a) ∧
    ∀ i < st.sc 8, 0 < st.ar flags (i+1) →
      final.ar positions (Nat.count (fun j => 0 < st.ar flags (j+1)) i+1) = i+1 := by
  let p := fun i => 0 < st.ar flags (i+1)
  let P (j : ℕ) (t : St) :=
    t.sc 11 = Nat.count p j ∧
    (∀ z, z ≠ 9 → z ≠ 10 → z ≠ 11 → z ≠ 13 → t.sc z = st.sc z) ∧
    (∀ a, a ≠ positions → t.ar a = st.ar a) ∧
    ∀ i < j, p i → t.ar positions (Nat.count p i+1) = i+1
  apply Cmd.loop_inv P
  · exact ⟨by simpa using hzero, fun _ _ _ _ _ => rfl, fun _ _ => rfl, by intro i hi; omega⟩
  · intro j t hj hp
    obtain ⟨hcount,hsc,ha,hprefix⟩ := hp
    have hs := run_acceptedPositionStep flags positions (t.setSc 9 j)
    simp only [St.setSc_sc, St.setSc_ar, Function.update_apply] at hs
    norm_num at hs
    rw [ha flags hne] at hs
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [hs.1, hcount, Nat.count_succ]
      by_cases hz : st.ar flags (j+1) = 0 <;> simp [p, hz, Nat.pos_iff_ne_zero]
    · intro z hz9 hz10 hz11 hz13
      exact (hs.2.1 z hz10 hz11 hz13).trans (by simpa [hz9] using hsc z hz9 hz10 hz11 hz13)
    · intro a hap
      rw [hs.2.2.1]
      split_ifs <;> simpa [hap] using ha a hap
    · intro i hi hpi
      rw [hs.2.2.1, hcount]
      by_cases hij : i = j
      · subst i
        have hn : st.ar flags (j+1) ≠ 0 := Nat.ne_of_gt hpi
        simp [hn]
      · have hij' : i < j := by omega
        have hc : Nat.count p i < Nat.count p j := Nat.count_strict_mono hpi hij'
        have hne' : Nat.count p i+1 ≠ Nat.count p j+1 := by omega
        split_ifs <;> simpa only [Function.update_self, Function.update_of_ne hne'] using hprefix i hij' hpi
end Factoring.Aux.Ex

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib ECDLP.L116
theorem acceptedPositionLoop_posAlg {O : Type*} {m f s Nd : ℕ} [NeZero Nd]
    (dec : O → Option (Fin m → Fin f)) (w : List O)
    (hA : AccAlg (Nd := Nd) (s := s) dec w) (r : Fin f ⊕ Fin s)
    (flags positions : ℕ) (hne : flags ≠ positions) (st : St)
    (hzero : st.sc 11 = 0) (hlen : st.sc 8 = Nd)
    (hm : ∀ j < w.length, (0 < st.ar flags (j+1)) ↔ accD dec w j) :
    (Cmd.run (.loop 8 9 (acceptedPositionStep flags positions)) st).1.ar positions (rowIdx r+1) =
      (posAlg (Nd := Nd) dec w r).val+1 := by
  let d := posAlg (Nd := Nd) dec w r
  have hle : d.val ≤ w.length := by rw [hA.1]; exact Nat.le_of_lt d.isLt
  have hd : d.val < w.length := by rw [hA.1]; exact d.isLt
  have hr : Nat.count (fun j => 0 < st.ar flags (j+1)) d.val = rowIdx r :=
    (count_flags_eq_nColl_take dec w st.ar flags d.val hle hm).trans (nColl_pos dec w hA r)
  have hp : 0 < st.ar flags (d.val+1) := (hm d.val hd).mpr (posAlg_acc dec w hA r)
  have h := (acceptedPositionLoop_output flags positions hne st hzero).2.2.2 d.val
    (by rw [hlen]; exact d.isLt) hp
  rw [hr] at h
  exact h
end TensorBoundaryBounds

namespace Factoring.Aux.Ex
open Factoring.Aux.Copied.PLib
def acceptedPositions (flags positions : ℕ) : Cmd :=
  .seq (.setK 12 0) (.seq (.rd 8 flags 12 0) (.seq (.setK 11 0)
    (.seq (.loop 8 9 (acceptedPositionStep flags positions)) (.wr positions 12 0 11))))

theorem acceptedPositions_cost (flags positions : ℕ) (st : St) :
    (Cmd.run (acceptedPositions flags positions) st).2 ≤ 11*st.ar flags 0+9 := by
  have h := acceptedPositionLoop_cost flags positions
    (((st.setSc 12 0).setSc 8 (st.ar flags 0)).setSc 11 0)
  simp only [acceptedPositions, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd, Cmd.run_wr,
    St.setSc_sc, St.setSc_ar, Function.update_apply] at h ⊢
  norm_num at h ⊢
  omega

theorem acceptedPositions_output (flags positions : ℕ) (hne : flags ≠ positions) (st : St) :
    let final := (Cmd.run (acceptedPositions flags positions) st).1
    (∀ z < 8, final.sc z = st.sc z) ∧
    final.ar positions 0 = Nat.count (fun j => 0 < st.ar flags (j+1)) (st.ar flags 0) ∧
    (∀ a, a ≠ positions → final.ar a = st.ar a) ∧
    ∀ i < st.ar flags 0, 0 < st.ar flags (i+1) →
      final.ar positions (Nat.count (fun j => 0 < st.ar flags (j+1)) i+1) = i+1 := by
  let t := ((st.setSc 12 0).setSc 8 (st.ar flags 0)).setSc 11 0
  have h := acceptedPositionLoop_output flags positions hne t (by simp [t, St.setSc])
  have h12 := h.2.1 12 (by decide) (by decide) (by decide) (by decide)
  simp only [acceptedPositions, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd,
    St.setSc_sc, St.setSc_ar, Function.update_apply]
  norm_num
  change (let u := (Cmd.run (.loop 8 9 (acceptedPositionStep flags positions)) t).1
    let final := (Cmd.run (.wr positions 12 0 11) u).1
    (∀ z < 8, final.sc z = st.sc z) ∧
    final.ar positions 0 = Nat.count (fun j => 0 < st.ar flags (j+1)) (st.ar flags 0) ∧
    (∀ a, a ≠ positions → final.ar a = st.ar a) ∧
    ∀ i < st.ar flags 0, 0 < st.ar flags (i+1) →
      final.ar positions (Nat.count (fun j => 0 < st.ar flags (j+1)) i+1) = i+1)
  simp only [Cmd.run_wr, St.setAr_sc, St.setAr_ar, h12, h.1]
  simp only [t, St.setSc_sc, St.setSc_ar, Function.update_apply] at h ⊢
  norm_num at h ⊢
  refine ⟨?_, ?_, ?_⟩
  · intro z hz
    simpa [show z ≠ 8 by omega, show z ≠ 11 by omega, show z ≠ 12 by omega] using
      h.2.1 z (by omega) (by omega) (by omega) (by omega)
  · intro a ha
    simpa [ha] using h.2.2.1 a ha
  · intro i hi hp
    convert h.2.2.2 i hi hp using 1
    congr 2
end Factoring.Aux.Ex

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied.PLib ECDLP.L116
-- Instantiates the already proved array contract at the collector's history predicate.
theorem acceptedPositions_nColl {O : Type*} {m f : ℕ}
    (dec : O → Option (Fin m → Fin f)) (w : List O)
    (flags positions : ℕ) (hne : flags ≠ positions) (st : St)
    (hlen : st.ar flags 0 = w.length)
    (hm : ∀ j < w.length, (0 < st.ar flags (j+1)) ↔ accD dec w j) :
    (Cmd.run (acceptedPositions flags positions) st).1.ar positions 0 = nColl dec w := by
  rw [(acceptedPositions_output flags positions hne st).2.1, hlen]
  simpa only [List.take_length] using
    count_flags_eq_nColl_take dec w st.ar flags w.length (le_refl _) hm

theorem acceptedPositions_posAlg {O : Type*} {m f s Nd : ℕ} [NeZero Nd]
    (dec : O → Option (Fin m → Fin f)) (w : List O)
    (hA : AccAlg (Nd := Nd) (s := s) dec w) (r : Fin f ⊕ Fin s)
    (flags positions : ℕ) (hne : flags ≠ positions) (st : St)
    (hlen : st.ar flags 0 = Nd)
    (hm : ∀ j < w.length, (0 < st.ar flags (j+1)) ↔ accD dec w j) :
    (Cmd.run (acceptedPositions flags positions) st).1.ar positions (rowIdx r+1) =
      (posAlg (Nd := Nd) dec w r).val+1 := by
  let t := ((st.setSc 12 0).setSc 8 (st.ar flags 0)).setSc 11 0
  have hp := acceptedPositionLoop_posAlg dec w hA r flags positions hne t
    (by simp [t, St.setSc]) (by simpa [t, St.setSc] using hlen) hm
  have h12 := (acceptedPositionLoop_output flags positions hne t
    (by simp [t, St.setSc])).2.1 12 (by decide) (by decide) (by decide) (by decide)
  simp only [acceptedPositions, Cmd.run_seq, Cmd.run_setK, Cmd.run_rd,
    St.setSc_sc, St.setSc_ar, Function.update_apply]
  norm_num
  change (Cmd.run (.wr positions 12 0 11)
    (Cmd.run (.loop 8 9 (acceptedPositionStep flags positions)) t).1).1.ar positions _ = _
  simp only [Cmd.run_wr, St.setAr_ar, h12]
  simpa [t, St.setSc] using hp
end TensorBoundaryBounds
