import MachineRuntimeStream

/-! Fixed runtime components. See FLAT_RUNTIME_PROOF_MAP_20261203.md for
input domain, cost conventions, dependencies, and verification status. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

theorem encodedFlat_length (a : ℕ) (gs : List Gate) :
    (gs.flatMap (encodeGateBits a)).length = (2*a+2)*gs.length := by
  induction gs with
  | nil => simp
  | cons g gs ih =>
    simp only [List.flatMap_cons,List.length_append,encodeGateBits_length,ih,List.length_cons,Nat.mul_add,Nat.mul_one]
    omega

def runtimeNetlist : SProg := .loop 15 streamGateStep streamGateStep

theorem runtimeNetlist_invariant (a W N : ℕ) (control : List Bool) :
    ∀ (gs : List Gate) (s : Stacks), s 15 = control → control.length = gs.length →
      (s 11).length = a → s 14 = gs.flatMap (encodeGateBits a) →
      (∀ g ∈ gs, g.left < 2^a ∧ g.right < 2^a) →
      (∀ i ∈ [1,2,3,4,5,6,7,8,9,12], s i = []) →
      (s 0).length+gs.length ≤ W → gs.length ≤ N →
      loopExec 15 (fun b => bif b then streamGateStep.exec else streamGateStep.exec) control s =
        update (update (update s 15 []) 14 []) 0 (eval gs (s 0)) ∧
      loopCost 15 (fun b => bif b then streamGateStep.exec else streamGateStep.exec)
        (fun b => bif b then streamGateStep.cost else streamGateStep.cost) control s ≤
        gs.length*((12*a+24)*W+8*(2*a+2)*N+42*a+56)+1 := by
  induction control with
  | nil =>
    intro gs s h15 hlen hw hs href hz hW hN
    have hgs : gs = [] := List.eq_nil_of_length_eq_zero (by simpa using hlen.symm)
    subst gs
    simp only [List.flatMap_nil] at hs
    constructor
    · rw [loopExec_nil]
      have h15u : update s 15 [] = s := by rw [←h15,update_eq_self]
      have h14u : update s 14 [] = s := by rw [←hs,update_eq_self]
      simp only [TensorBoundaryBounds.BooleanNetlist.eval,h15u,h14u,update_eq_self]
    · simp [loopCost_nil]
  | cons b control ih =>
    intro gs s h15 hlen hw hs href hz hW hN
    cases gs with
    | nil => simp at hlen
    | cons g gs =>
      let u := update s 15 control
      let tail := gs.flatMap (encodeGateBits a)
      have hzu : ∀ i ∈ [1,2,3,4,5,6,7,8,9,12], u i = [] := by
        intro i hi
        have hn : i ≠ 15 := by intro h; subst i; norm_num at hi
        simpa [u,update_of_ne hn] using hz i hi
      obtain ⟨se,sc⟩ := streamGateStep_spec u g tail
        (by simpa [u,tail,hw,List.flatMap_cons] using hs)
        (by simpa [u,hw] using (href g (by simp)).1)
        (by simpa [u,hw] using (href g (by simp)).2) hzu
      let t := update (update (update s 15 control) 14 tail) 0 (evalGate g (s 0)::s 0)
      have he : (bif b then streamGateStep.exec else streamGateStep.exec) (update s 15 control) = t := by
        cases b <;> simpa [u,t] using se
      have hcost : (bif b then streamGateStep.cost else streamGateStep.cost) (update s 15 control) = streamGateStep.cost u := by
        cases b <;> rfl
      have hzt : ∀ i ∈ [1,2,3,4,5,6,7,8,9,12], t i = [] := by
        intro i hi
        have h0 : i ≠ 0 := by intro h; subst i; norm_num at hi
        have h14 : i ≠ 14 := by intro h; subst i; norm_num at hi
        have h15 : i ≠ 15 := by intro h; subst i; norm_num at hi
        simpa [t,update_of_ne h0,update_of_ne h14,update_of_ne h15] using hz i hi
      obtain ⟨ie,ic⟩ := ih gs t (by simp [t]) (by simpa using hlen)
        (by simpa [t] using hw) (by simp [t,tail])
        (fun g' hg' => href g' (List.mem_cons_of_mem g hg')) hzt
        (by simpa [t,List.length_cons,Nat.add_assoc,Nat.add_comm,Nat.add_left_comm] using hW)
        (by simpa only [List.length_cons] using (Nat.le_trans (Nat.le_succ gs.length) hN))
      constructor
      · rw [loopExec_cons,he,ie]
        dsimp only [t]
        funext j
        by_cases h0 : j = 0
        · subst j; simp [TensorBoundaryBounds.BooleanNetlist.eval]
        by_cases h14 : j = 14
        · subst j; simp
        by_cases h15j : j = 15
        · subst j; simp
        simp [update_of_ne h0,update_of_ne h14,update_of_ne h15j]
      · have hstream : (s 14).length = (2*a+2)*(g::gs).length := by
          rw [hs,encodedFlat_length]
        have hwb := Nat.mul_le_mul_left (12*a+24)
          (show (s 0).length ≤ W from (Nat.le_add_right _ _).trans hW)
        have hrb := Nat.mul_le_mul_left 8 (Nat.mul_le_mul_left (2*a+2) hN)
        simp only [u,update_of_ne (show (0:ℕ) ≠ 15 by decide),
          update_of_ne (show (11:ℕ) ≠ 15 by decide),update_of_ne (show (14:ℕ) ≠ 15 by decide),hw,hstream] at sc
        change streamGateStep.cost u ≤ _ at sc
        have hb : streamGateStep.cost u+1 ≤ (12*a+24)*W+8*(2*a+2)*N+42*a+56 := by
          simpa only [Nat.mul_assoc] using (show streamGateStep.cost u+1 ≤ (12*a+24)*W+8*((2*a+2)*N)+42*a+56 by omega)
        rw [loopCost_cons,hcost,he]
        rw [List.length_cons,Nat.succ_mul]
        omega

theorem runtimeNetlist_spec (s : Stacks) (gs : List Gate)
    (hn : (s 15).length = gs.length)
    (hs : s 14 = gs.flatMap (encodeGateBits (s 11).length))
    (href : ∀ g ∈ gs, g.left < 2^(s 11).length ∧ g.right < 2^(s 11).length)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,8,9,12], s i = []) :
    runtimeNetlist.exec s = update (update (update s 15 []) 14 []) 0 (eval gs (s 0)) ∧
    runtimeNetlist.cost s ≤ gs.length*((12*(s 11).length+24)*((s 0).length+gs.length)+
      8*(2*(s 11).length+2)*gs.length+42*(s 11).length+56)+1 := by
  exact runtimeNetlist_invariant (s 11).length ((s 0).length+gs.length) gs.length
    (s 15) gs s rfl hn rfl hs href hz le_rfl le_rfl

theorem runtimeNetlist_source (s : Stacks) (gs : List Gate)
    (hn : (s 15).length = gs.length)
    (hs : s 14 = gs.flatMap (encodeGateBits (s 11).length))
    (href : ∀ g ∈ gs, g.left < 2^(s 11).length ∧ g.right < 2^(s 11).length)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,8,9,12], s i = []) :
    (runBinaryGates ((s 11).map (fun _ => ()))
      (gs.map (encodeGateBits (s 11).length)) (s 0)).value = some (runtimeNetlist.exec s 0) := by
  have hv := runBinaryGates_value ((s 11).map (fun _ => ())) gs (s 0)
    (by simpa only [List.length_map] using href)
  simp only [List.length_map] at hv
  rw [hv,(runtimeNetlist_spec s gs hn hs href hz).1,update_self]

theorem runtimeNetlist_wf : runtimeNetlist.WF = true := by decide

theorem runtimeNetlist_stacks : runtimeNetlist.StacksBelow 16 = true := by decide

end Factoring.Aux.SProg
