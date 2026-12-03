import ECDLPWholeEngineResources
import FactoringAux.Simulate.Defs

/-! Register-index bounds for the original compiler and complete machine wrapper.
These do not count constructor execution or supply one uniform machine. -/

namespace Factoring.Aux.Copied.Aux
open Factoring.Aux Factoring.Aux.Copied
/-- Repetition does not introduce a new literal register. -/
theorem lits_seqs_replicate_le (p : Program) (k : Nat) :
    Sim.lits (seqs (List.replicate k p)) ≤ Sim.lits p := by
  induction k with
  | zero => simp [seqs, Sim.lits]
  | succ k ih => simp [List.replicate_succ, seqs, Sim.lits, ih]
theorem lits_setK (d k : Nat) : Sim.lits (setK d k) = d := by
  change max d (Sim.lits (seqs (List.replicate k (.incr d)))) = d
  exact max_eq_left (lits_seqs_replicate_le (.incr d) k)

theorem lits_seqs_le (ps : List Program) (B : Nat)
    (h : ∀ p ∈ ps, Sim.lits p ≤ B) : Sim.lits (seqs ps) ≤ B := by
  induction ps with
  | nil => simp [seqs, Sim.lits]
  | cons p ps ih =>
    change max (Sim.lits p) (Sim.lits (seqs ps)) ≤ B
    exact max_le (h p (by simp)) (ih (fun q hq => h q (by simp [hq])))

end Factoring.Aux.Copied.Aux

namespace Factoring.Aux.Copied.PLib
open Factoring.Aux Factoring.Aux.Copied.Aux
theorem lits_rep_le (k : Nat) (p : Program) : Sim.lits (rep k p) ≤ Sim.lits p := by
  induction k with
  | zero => simp [rep, Sim.lits]
  | succ k ih => simp [rep, Sim.lits, ih]
theorem lits_mulTo_le (A src : Nat) : Sim.lits (mulTo A src) ≤ src+3 := by
  have h := lits_rep_le A (.incr 1)
  simp only [Sim.lits] at h
  simp only [mulTo, Sim.lits]
  omega

theorem lits_relocA_le (L : Lay) (a : Nat) (p : Program) :
    Sim.lits (relocA L a p) ≤ 10 + L.nv + a + L.na * sizeOf p := by
  have hm := lits_mulTo_le L.na 2
  induction p <;>
    simp only [relocA, Aux.seqs, Sim.lits,
      Lay.cell, Lay.B, Program.skip.sizeOf_spec, Program.seq.sizeOf_spec,
      Program.zero.sizeOf_spec, Program.incr.sizeOf_spec, Program.decr.sizeOf_spec,
      Program.copy.sizeOf_spec, Program.load.sizeOf_spec, Program.store.sizeOf_spec,
      Program.ifLt.sizeOf_spec, Program.ifZero.sizeOf_spec, Program.loop.sizeOf_spec,
      sizeOf_nat, max_le_iff] <;>
    (repeat' apply And.intro) <;> nlinarith

namespace Cmd
theorem nvars_le_sizeOf (s : Cmd) : s.nvars ≤ sizeOf s := by
  induction s <;> simp_all [nvars] <;> omega
theorem narrs_le_sizeOf (s : Cmd) : s.narrs ≤ sizeOf s := by
  induction s <;> simp_all [narrs] <;> omega
end Cmd

theorem lits_compile_le (L : Lay) (s : Cmd) :
    Sim.lits (compile L s) ≤ 10 + L.nv + (L.na+1)*sizeOf s := by
  induction s with
  | call M a =>
    have h := lits_relocA_le L a M
    simp only [compile, Cmd.call.sizeOf_spec, sizeOf_nat]
    nlinarith
  | rd x a i o =>
    have h := lits_mulTo_le L.na (4+i)
    simp only [compile, Sim.lits, Lay.cell, Lay.B, Cmd.rd.sizeOf_spec, sizeOf_nat, max_le_iff]
    (repeat' apply And.intro) <;> nlinarith
  | wr a i o y =>
    have h := lits_mulTo_le L.na (4+i)
    simp only [compile, Sim.lits, Lay.cell, Lay.B, Cmd.wr.sizeOf_spec, sizeOf_nat, max_le_iff]
    (repeat' apply And.intro) <;> nlinarith
  | _ =>
    simp_all only [compile, Sim.lits, lits_setK,
      Cmd.skip.sizeOf_spec, Cmd.seq.sizeOf_spec, Cmd.setK.sizeOf_spec,
      Cmd.copy.sizeOf_spec, Cmd.incr.sizeOf_spec, Cmd.decr.sizeOf_spec,
      Cmd.ifLt.sizeOf_spec, Cmd.ifZero.sizeOf_spec, Cmd.loop.sizeOf_spec,
      sizeOf_nat, max_le_iff]
    all_goals (repeat' apply And.intro) <;> nlinarith
end Factoring.Aux.Copied.PLib

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Copied.PLib
/-- Includes constant array offsets and original called-program relocation. -/
theorem decompositionDriverCode_compile_lits_le (r : Nat) :
    let s := decompositionDriverCode r
    Sim.lits (compile (layOf s 2) s) ≤ 11 + sizeOf s + (sizeOf s+4)*sizeOf s := by
  dsimp only
  have h := lits_compile_le (layOf (decompositionDriverCode r) 2) (decompositionDriverCode r)
  have hv := Cmd.nvars_le_sizeOf (decompositionDriverCode r)
  have ha := Cmd.narrs_le_sizeOf (decompositionDriverCode r)
  simp only [layOf] at h ⊢
  nlinarith
end TensorBoundaryBounds

namespace Factoring.Aux.Copied.PLib
open Factoring.Aux Factoring.Aux.Copied.Aux

theorem lits_stABody_le (L : Lay) : Sim.lits (stABody L) ≤ 4+L.nv := by
  have h := lits_rep_le L.na (.decr 1)
  simp only [Sim.lits] at h
  simp only [stABody, Aux.seqs, Sim.lits, Lay.cell, Lay.B, max_le_iff]
  (repeat' apply And.intro) <;> nlinarith

theorem lits_stA_le (L : Lay) : Sim.lits (stA L) ≤ 7+L.nv := by
  have hb := lits_stABody_le L
  have hm := lits_mulTo_le L.na 4
  have hr := lits_rep_le 4 (.decr 0)
  simp only [Sim.lits] at hr
  simp only [stA, Aux.seqs, Sim.lits, max_le_iff]
  (repeat' apply And.intro) <;> omega

theorem lits_stB_le (L : Lay) (ls : List Nat) (k : Nat) :
    Sim.lits (stB L ls k) ≤ 4+L.nv+L.na*k := by
  induction k with
  | zero => simp [stB, Sim.lits]
  | succ k ih =>
    simp only [stB, Aux.seqs, Sim.lits, lits_setK, Lay.cell, Lay.B, max_le_iff]
    (repeat' apply And.intro) <;> nlinarith

theorem lits_zeroRegs_le (k : Nat) : Sim.lits (zeroRegs k) ≤ k+4 := by
  induction k with
  | zero => simp [zeroRegs, Sim.lits]
  | succ k ih => simp only [zeroRegs, Sim.lits]; omega

theorem lits_stC_le (L : Lay) : Sim.lits (stC L) ≤ 5+L.nv := by
  have h := lits_zeroRegs_le (L.nv-1)
  simp only [stC, Aux.seqs, Sim.lits, Lay.cell, Lay.B]
  omega

theorem lits_clrStores_le (L : Lay) (k : Nat) :
    Sim.lits (clrStores L k) ≤ 4+L.nv+k := by
  induction k with
  | zero => simp [clrStores, Sim.lits]
  | succ k ih =>
    simp only [clrStores, Sim.lits, Lay.cell, Lay.B]
    omega

theorem lits_clrBody_le (L : Lay) : Sim.lits (clrBody L) ≤ 4+L.nv+L.na := by
  have hc := lits_clrStores_le L (L.na-1)
  have hr := lits_rep_le L.na (.incr 1)
  simp only [Sim.lits] at hr
  simp only [clrBody, Sim.lits]
  omega

theorem lits_stD_le (L : Lay) : Sim.lits (stD L) ≤ 4+L.nv+L.na := by
  have h := lits_clrBody_le L
  simp only [stD, Aux.seqs, Sim.lits]
  omega

theorem lits_proLeaf_le (L : Lay) (ls : List Nat) :
    Sim.lits (proLeaf L ls) ≤ 7+L.nv+5*L.na := by
  have hA := lits_stA_le L
  have hB := lits_stB_le L ls 4
  have hC := lits_stC_le L
  have hD := lits_stD_le L
  simp only [proLeaf, Aux.seqs, Sim.lits]
  omega

theorem lits_proTree_le (L : Lay) (k : Nat) (ls : List Nat) :
    Sim.lits (proTree L k ls) ≤ 7+L.nv+5*L.na+k := by
  induction k generalizing ls with
  | zero => simpa only [proTree, Nat.add_zero] using lits_proLeaf_le L ls
  | succ k ih =>
    have h0 := ih (0::ls)
    have h1 := ih (1::ls)
    simp only [proTree, Sim.lits]
    omega

theorem lits_pro_le (L : Lay) : Sim.lits (pro L) ≤ 11+L.nv+5*L.na := by
  have h := lits_proTree_le L 4 []
  simpa only [pro] using (show Sim.lits (proTree L 4 []) ≤ 11+L.nv+5*L.na by omega)

theorem lits_saveLow_le (L : Lay) (out k : Nat) :
    Sim.lits (saveLow L out k) ≤ 4+L.nv+out+L.na*k := by
  induction k with
  | zero => simp [saveLow, Sim.lits]
  | succ k ih =>
    simp only [saveLow, Aux.seqs, Sim.lits, Lay.cell, Lay.B, max_le_iff]
    (repeat' apply And.intro) <;> nlinarith

theorem lits_epiBody_le (L : Lay) (out : Nat) :
    Sim.lits (epiBody L out) ≤ 4+L.nv+out := by
  have h := lits_rep_le L.na (.incr 1)
  simp only [Sim.lits] at h
  simp only [epiBody, Aux.seqs, Sim.lits, Lay.cell, Lay.B]
  omega

theorem lits_epiFn_le (L : Lay) (out : Nat) :
    Sim.lits (epiFn L out) ≤ 10+L.nv+out+5*L.na := by
  have hs := lits_saveLow_le L out 5
  have hb := lits_epiBody_le L out
  have hm := lits_mulTo_le L.na 4
  have hr := lits_rep_le 4 (.decr 3)
  simp only [Sim.lits] at hr
  unfold epiFn
  apply lits_seqs_le
  intro p hp
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hp
  rcases hp with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · simp only [Sim.lits]; omega
  · simp only [Sim.lits, Lay.cell, Lay.B]; omega
  · exact hm.trans (by omega)
  · exact hs.trans (by omega)
  · simp only [Sim.lits]; omega
  · exact hr.trans (by omega)
  · rw [lits_setK]; omega
  · rw [lits_setK]; omega
  · simp only [Sim.lits]; omega
  · exact hm.trans (by omega)
  · simp only [Sim.lits, Lay.cell, Lay.B]; omega
  · simp only [Sim.lits, Lay.cell, Lay.B]; omega
  · simp only [Sim.lits, Lay.cell, Lay.B]; omega
  · simp only [Sim.lits, Lay.cell, Lay.B]; omega
  · simp only [Sim.lits, Lay.cell, Lay.B]; omega

theorem lits_wrapFn_le (s : Cmd) (out : Nat) :
    let L := layOf s out
    Sim.lits (wrapFn s out) ≤ 34+L.nv+out+5*L.na+(L.na+1)*sizeOf s := by
  dsimp only
  have hp := lits_pro_le (layOf s out)
  have hc := lits_compile_le (layOf s out) s
  have he := lits_epiFn_le (layOf s out) out
  simp only [wrapFn, Sim.lits]
  omega
end Factoring.Aux.Copied.PLib

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Copied.PLib
/-- Original compiled driver including its prologue and output epilogue. -/
theorem decompositionDriverCode_wrapFn_lits_le (r : Nat) :
    let s := decompositionDriverCode r
    Sim.lits (wrapFn s 2) ≤ 60+6*sizeOf s+(sizeOf s+4)*sizeOf s := by
  dsimp only
  have h := lits_wrapFn_le (decompositionDriverCode r) 2
  have hv := Cmd.nvars_le_sizeOf (decompositionDriverCode r)
  have ha := Cmd.narrs_le_sizeOf (decompositionDriverCode r)
  simp only [layOf] at h ⊢
  nlinarith
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Copied.PLib
/-- A uniform register-index envelope for the original full compiled driver. -/
theorem decompositionDriverCode_wrapFn_lits_quartic :
    ∃ K : Nat, ∀ r : Nat,
      Sim.lits (wrapFn (decompositionDriverCode r) 2) ≤ K*(r+1)^4 := by
  obtain ⟨C, hC⟩ := decompositionDriverCode_sizeOf_quadratic
  refine ⟨C^2+10*C+60, ?_⟩
  intro r
  have h := decompositionDriverCode_wrapFn_lits_le r
  dsimp only at h
  have hs := hC r
  have hs2 : sizeOf (decompositionDriverCode r)^2 ≤ C^2*(r+1)^4 := by
    calc
      _ ≤ (C*(r+1)^2)^2 := Nat.pow_le_pow_left hs 2
      _ = _ := by ring
  have hp : (r+1)^2 ≤ (r+1)^4 := Nat.pow_le_pow_right (by omega) (by norm_num)
  have hs4 := le_trans hs (Nat.mul_le_mul_left C hp)
  have h60 : 60 ≤ 60*(r+1)^4 := Nat.le_mul_of_pos_right 60 (by positivity)
  nlinarith
end TensorBoundaryBounds

namespace Factoring.Aux.Copied.PLib.Cmd
/-- Numeric source literals are included in the existing syntax-size measure. -/
theorem kmax_le_sizeOf (s : Cmd) : s.kmax ≤ sizeOf s := by
  induction s <;> simp_all [kmax] <;> omega
end Factoring.Aux.Copied.PLib.Cmd

namespace TensorBoundaryBounds
open Factoring.Aux.Copied.PLib
/-- One envelope for the actual driver's scalar, array and source-literal bounds. -/
theorem decompositionDriverCode_resources_quadratic :
    ∃ C : Nat, ∀ r : Nat,
      let s := decompositionDriverCode r
      s.nvars ≤ C*(r+1)^2 ∧ s.narrs ≤ C*(r+1)^2 ∧ s.kmax ≤ C*(r+1)^2 := by
  obtain ⟨C, hC⟩ := decompositionDriverCode_sizeOf_quadratic
  exact ⟨C, fun r => ⟨(Cmd.nvars_le_sizeOf _).trans (hC r),
    (Cmd.narrs_le_sizeOf _).trans (hC r), (Cmd.kmax_le_sizeOf _).trans (hC r)⟩⟩
end TensorBoundaryBounds
