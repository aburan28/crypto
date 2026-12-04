import MachineRuntimeTransfer
import MachineRuntimeOperand

/-! Fixed runtime components. See FLAT_RUNTIME_PROOF_MAP_20261203.md for
input domain, cost conventions, dependencies, and verification status. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def outputStep : SProg := .seq (transfer 14 9 8)
  (.seq runtimeOperand (.seq (transfer 8 9 14) (move 6 16)))

theorem outputStep_spec (s : Stacks) (i : ℕ) (tail : List Bool)
    (hs : s 14 = TensorBoundaryBounds.PrimeModularGates.encode (s 11).length i ++ tail)
    (hi : i < 2^(s 11).length)
    (hz : ∀ j ∈ [1,2,3,4,5,6,7,8,9], s j = []) :
    outputStep.exec s = update (update s 14 tail) 16 ((s 0).getD i false :: s 16) ∧
    outputStep.cost s ≤ (6*(s 11).length+12)*(s 0).length+
      8*(s 14).length+11*(s 11).length+17 := by
  let t := update (update s 14 []) 8 (s 14)
  have he : (transfer 14 9 8).exec s = t := by
    simpa [t,hz 8 (by simp)] using transfer_exec (src := 14) (tmp := 9) (dst := 8)
      (by decide) (by decide) (by decide) s (hz 9 (by simp))
  have incl : ([1,2,3,4,5,6,7,9] : List ℕ) ⊆ [1,2,3,4,5,6,7,8,9] := by decide
  have ht : ∀ j ∈ [1,2,3,4,5,6,7,9], t j = [] := by
    intro j hj
    have hn8 : j ≠ 8 := by intro h; subst j; norm_num at hj
    have hn14 : j ≠ 14 := by intro h; subst j; norm_num at hj
    simpa [t,update_of_ne hn8,update_of_ne hn14] using hz j (incl hj)
  have e := runtimeOperand_exec t (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length i) tail
    (by simp [t,TensorBoundaryBounds.PrimeModularGates.encode_length]) (by simpa [t] using hs)
    (ht 1 (by simp)) (ht 2 (by simp)) (ht 3 (by simp)) (ht 4 (by simp))
    (ht 5 (by simp)) (ht 6 (by simp)) (ht 7 (by simp)) (ht 9 (by simp))
  have c := runtimeOperand_cost_le t (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length i) tail
    (by simp [t,TensorBoundaryBounds.PrimeModularGates.encode_length]) (by simpa [t] using hs)
    (ht 1 (by simp)) (ht 2 (by simp)) (ht 3 (by simp)) (ht 4 (by simp))
    (ht 5 (by simp)) (ht 6 (by simp)) (ht 7 (by simp)) (ht 9 (by simp))
  have hc0 := transfer_cost (src := 14) (tmp := 9) (dst := 8) (by decide) (by decide) s (hz 9 (by simp))
  have eback := transfer_exec (src := 8) (tmp := 9) (dst := 14) (by decide) (by decide) (by decide)
    (runtimeOperand.exec t) (by simp [e,t,hz 9 (by simp)])
  have cback := transfer_cost (src := 8) (tmp := 9) (dst := 14) (by decide) (by decide)
    (runtimeOperand.exec t) (by simp [e,t,hz 9 (by simp)])
  have cmove : (move 6 16).cost ((transfer 8 9 14).exec (runtimeOperand.exec t)) = 3 := by
    rw [cost_move 6 16 (by decide),eback,e]; simp
  constructor
  · rw [outputStep,exec_seq,he,exec_seq,exec_seq,eback,e,exec_move (by decide)]
    have h6 := hz 6 (by simp)
    have h8 := hz 8 (by simp)
    dsimp only [t]
    funext j
    by_cases h6j : j = 6
    · subst j; simp [h6]
    by_cases h8j : j = 8
    · subst j; simp [h8]
    by_cases h14 : j = 14
    · subst j; simp
    by_cases h16 : j = 16
    · subst j; simp [readBinaryWire_encode (s 0) (s 11).length i hi]
    simp [update_of_ne h6j,update_of_ne h8j,update_of_ne h14,update_of_ne h16]
  · rw [outputStep,cost_seq,he,cost_seq,cost_seq,hc0,cmove,cback,e]
    simp only [update_self,update_of_ne (show (8:ℕ) ≠ 6 by decide)]
    have htail : tail.length ≤ (s 14).length := by rw [hs,List.length_append]; omega
    simp only [t,update_of_ne (show (0:ℕ) ≠ 8 by decide),
      update_of_ne (show (0:ℕ) ≠ 14 by decide),update_of_ne (show (11:ℕ) ≠ 8 by decide),
      update_of_ne (show (11:ℕ) ≠ 14 by decide)] at c
    change runtimeOperand.cost t ≤ _ at c
    omega

theorem outputStep_wf : outputStep.WF = true := by decide

theorem outputStep_stacks : outputStep.StacksBelow 17 = true := by decide

theorem outputStep_control : outputStep.uses 17 = false := by decide

theorem encodedRefs_length (a : ℕ) (gs : List ℕ) :
    (gs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode a)).length = a*gs.length := by
  induction gs with
  | nil => simp
  | cons g gs ih =>
    simp only [List.flatMap_cons,List.length_append,TensorBoundaryBounds.PrimeModularGates.encode_length,ih,List.length_cons,Nat.mul_add,Nat.mul_one]
    omega

def runtimeOutputs : SProg := .loop 17 outputStep outputStep

theorem runtimeOutputs_invariant (a W N : ℕ) (control : List Bool) :
    ∀ (gs : List ℕ) (s : Stacks), s 17 = control → control.length = gs.length →
      (s 11).length = a → s 14 = gs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode a) →
      (∀ g ∈ gs, g < 2^a) →
      (∀ i ∈ [1,2,3,4,5,6,7,8,9], s i = []) →
      (s 0).length ≤ W → gs.length ≤ N →
      loopExec 17 (fun b => bif b then outputStep.exec else outputStep.exec) control s =
        update (update (update s 17 []) 14 []) 16 ((readOutputs (s 0) gs).reverse ++ s 16) ∧
      loopCost 17 (fun b => bif b then outputStep.exec else outputStep.exec)
        (fun b => bif b then outputStep.cost else outputStep.cost) control s ≤
        gs.length*((6*a+12)*W+8*a*N+11*a+18)+1 := by
  induction control with
  | nil =>
    intro gs s h15 hlen hw hs href hz hW hN
    have hgs : gs = [] := List.eq_nil_of_length_eq_zero (by simpa using hlen.symm)
    subst gs
    simp only [List.flatMap_nil] at hs
    constructor
    · rw [loopExec_nil]
      have h15u : update s 17 [] = s := by rw [←h15,update_eq_self]
      have h14u : update s 14 [] = s := by rw [←hs,update_eq_self]
      simp only [readOutputs,List.map_nil,List.reverse_nil,List.nil_append,h15u,h14u,update_eq_self]
    · simp [loopCost_nil]
  | cons b control ih =>
    intro gs s h15 hlen hw hs href hz hW hN
    cases gs with
    | nil => simp at hlen
    | cons g gs =>
      let u := update s 17 control
      let tail := gs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode a)
      have hzu : ∀ i ∈ [1,2,3,4,5,6,7,8,9], u i = [] := by
        intro i hi
        have hn : i ≠ 17 := by intro h; subst i; norm_num at hi
        simpa [u,update_of_ne hn] using hz i hi
      obtain ⟨se,sc⟩ := outputStep_spec u g tail
        (by simpa [u,tail,hw,List.flatMap_cons] using hs)
        (by simpa [u,hw] using (href g (by simp)))
        hzu
      let t := update (update (update s 17 control) 14 tail) 16 ((s 0).getD g false::s 16)
      have he : (bif b then outputStep.exec else outputStep.exec) (update s 17 control) = t := by
        cases b <;> simpa [u,t] using se
      have hcost : (bif b then outputStep.cost else outputStep.cost) (update s 17 control) = outputStep.cost u := by
        cases b <;> rfl
      have hzt : ∀ i ∈ [1,2,3,4,5,6,7,8,9], t i = [] := by
        intro i hi
        have h0 : i ≠ 16 := by intro h; subst i; norm_num at hi
        have h14 : i ≠ 14 := by intro h; subst i; norm_num at hi
        have h15 : i ≠ 17 := by intro h; subst i; norm_num at hi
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
        by_cases h0 : j = 16
        · subst j; simp [readOutputs,List.reverse_cons,List.append_assoc]
        by_cases h14 : j = 14
        · subst j; simp
        by_cases h15j : j = 17
        · subst j; simp
        simp [update_of_ne h0,update_of_ne h14,update_of_ne h15j]
      · have hstream : (s 14).length = a*(g::gs).length := by
          rw [hs,encodedRefs_length]
        have hwb := Nat.mul_le_mul_left (6*a+12) hW
        have hrb := Nat.mul_le_mul_left 8 (Nat.mul_le_mul_left a hN)
        simp only [u,update_of_ne (show (0:ℕ) ≠ 17 by decide),
          update_of_ne (show (11:ℕ) ≠ 17 by decide),update_of_ne (show (14:ℕ) ≠ 17 by decide),hw,hstream] at sc
        change outputStep.cost u ≤ _ at sc
        have hb : outputStep.cost u+1 ≤ (6*a+12)*W+8*a*N+11*a+18 := by
          simpa only [Nat.mul_assoc] using (show outputStep.cost u+1 ≤ (6*a+12)*W+8*(a*N)+11*a+18 by omega)
        rw [loopCost_cons,hcost,he]
        rw [List.length_cons,Nat.succ_mul]
        omega

theorem runtimeOutputs_spec (s : Stacks) (refs : List ℕ)
    (hn : (s 17).length = refs.length)
    (hs : s 14 = refs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length))
    (href : ∀ i ∈ refs, i < 2^(s 11).length)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,8,9], s i = []) :
    runtimeOutputs.exec s = update (update (update s 17 []) 14 []) 16
      ((readOutputs (s 0) refs).reverse ++ s 16) ∧
    runtimeOutputs.cost s ≤ refs.length*((6*(s 11).length+12)*(s 0).length+
      8*(s 11).length*refs.length+11*(s 11).length+18)+1 := by
  exact runtimeOutputs_invariant (s 11).length (s 0).length refs.length
    (s 17) refs s rfl hn rfl hs href hz le_rfl le_rfl

def runtimeGather : SProg := .seq runtimeOutputs (move 16 6)

theorem runtimeGather_spec (s : Stacks) (refs : List ℕ)
    (hn : (s 17).length = refs.length)
    (hs : s 14 = refs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length))
    (href : ∀ i ∈ refs, i < 2^(s 11).length)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,8,9], s i = []) (h16 : s 16 = []) :
    runtimeGather.exec s = update (update (update s 17 []) 14 []) 6
      (readOutputs (s 0) refs) ∧
    runtimeGather.cost s ≤ refs.length*((6*(s 11).length+12)*(s 0).length+
      8*(s 11).length*refs.length+11*(s 11).length+18)+2*refs.length+2 := by
  obtain ⟨he,hc⟩ := runtimeOutputs_spec s refs hn hs href hz
  constructor
  · rw [runtimeGather,exec_seq,he,exec_move (by decide)]
    have h6 := hz 6 (by simp)
    funext j
    by_cases h6j : j = 6
    · subst j; simp [h16,h6]
    by_cases h16j : j = 16
    · subst j; simp [h16]
    simp [update_of_ne h6j,update_of_ne h16j]
  · rw [runtimeGather,cost_seq,cost_move 16 6 (by decide),he]
    simp only [update_self,h16,List.append_nil,List.length_reverse,readOutputs,List.length_map]
    omega

theorem runtimeGather_source (s : Stacks) (refs : List ℕ)
    (hn : (s 17).length = refs.length)
    (hs : s 14 = refs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length))
    (href : ∀ i ∈ refs, i < 2^(s 11).length)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,8,9], s i = []) (h16 : s 16 = []) :
    (gatherBinaryOutputs ((s 11).map (fun _ => ())) (s 0)
      (refs.map (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length))).value =
      some (runtimeGather.exec s 6) := by
  have hv := gatherBinaryOutputs_value ((s 11).map (fun _ => ())) (s 0) refs
    (by simpa only [List.length_map] using href)
  simp only [List.length_map] at hv
  rw [hv,(runtimeGather_spec s refs hn hs href hz h16).1,update_self]

theorem runtimeGather_wf : runtimeGather.WF = true := by decide

theorem runtimeGather_stacks : runtimeGather.StacksBelow 18 = true := by decide

end Factoring.Aux.SProg
