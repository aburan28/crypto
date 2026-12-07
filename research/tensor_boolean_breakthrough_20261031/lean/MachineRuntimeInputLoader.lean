import MachineRuntimeBlockReader

/-! Fixed runtime components. See FLAT_RUNTIME_PROOF_MAP_20261203.md for
input domain, cost conventions, dependencies, and verification status. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def loadRuntimeField (dst : ℕ) : SProg :=
  .seq readRuntimeBlock (.seq (move 24 20) (move 20 dst))

theorem loadRuntimeField_exec (dst : ℕ) (hd : dst < 19) (xs tail : List Bool) (s : Stacks)
    (hs : s 19 = ECDLP.L61.block xs ++ tail)
    (hz : ∀ i ∈ [20,21,22,23,24], s i = []) :
    (loadRuntimeField dst).exec s = update (update s 19 tail) dst (xs ++ s dst) := by
  have h20 : (20:ℕ) ≠ dst := by omega
  have h24 : (24:ℕ) ≠ dst := by omega
  have hd19 : dst ≠ 19 := by omega
  have hd24 : dst ≠ 24 := by omega
  have hd20 : dst ≠ 20 := by omega
  rw [loadRuntimeField,exec_seq,readRuntimeBlock_exec xs tail s hs hz,
    exec_seq,exec_move h20,exec_move (show (24:ℕ) ≠ 20 by decide)]
  have hz20 := hz 20 (by simp)
  have hz24 := hz 24 (by simp)
  funext j
  by_cases hjd : j = dst
  · subst j; simp [hd19,hd24,hd20,hz20]
  by_cases hj20 : j = 20
  · subst j; simp [h20,hz20]
  by_cases hj24 : j = 24
  · subst j; simp [h24,hz24]
  simp [update_of_ne hjd,update_of_ne hj20,update_of_ne hj24]

theorem loadRuntimeField_cost (dst : ℕ) (hd : dst < 19) (xs tail : List Bool) (s : Stacks)
    (hs : s 19 = ECDLP.L61.block xs ++ tail)
    (hz : ∀ i ∈ [20,21,22,23,24], s i = []) :
    (loadRuntimeField dst).cost s ≤ 4*(s 19).length+6*xs.length+2*tail.length+7 := by
  have hc := readRuntimeBlock_cost xs tail s hs hz
  rw [loadRuntimeField,cost_seq,readRuntimeBlock_exec xs tail s hs hz,
    cost_seq,cost_move 24 20 (by decide),exec_move (by decide),cost_move 20 dst (by omega)]
  simp only [update_self,update_of_ne (show (20:ℕ) ≠ 24 by decide),
    update_of_ne (show (20:ℕ) ≠ 19 by decide),hz 20 (by simp),
    List.append_nil,List.length_reverse]
  omega

theorem loadRuntimeField_cost_linear (dst : ℕ) (hd : dst < 19) (xs tail : List Bool) (s : Stacks)
    (hs : s 19 = ECDLP.L61.block xs ++ tail)
    (hz : ∀ i ∈ [20,21,22,23,24], s i = []) :
    (loadRuntimeField dst).cost s ≤ 10*(s 19).length+7 := by
  have hc := loadRuntimeField_cost dst hd xs tail s hs hz
  have hl : (s 19).length = 2*xs.length+1+tail.length := by
    rw [hs,List.length_append,ECDLP.L61.block_length]
  omega

theorem loadRuntimeField_wf (dst : ℕ) (hd : dst < 19) : (loadRuntimeField dst).WF = true := by
  simp [loadRuntimeField,readRuntimeBlock_wf,WF,move,uses,show dst ≠ 20 by omega]

def loadRuntimeFields (dsts : List ℕ) : SProg := seqs (dsts.map loadRuntimeField)

theorem loadRuntimeFields_invariant (R : ℕ) (fields : List (ℕ × List Bool)) :
    ∀ (tail : List Bool) (s : Stacks),
    (∀ f ∈ fields, f.1 < 19) →
    s 19 = (fields.flatMap (fun f => ECDLP.L61.block f.2)) ++ tail →
    (∀ i ∈ [20,21,22,23,24], s i = []) → (s 19).length ≤ R →
    (loadRuntimeFields (fields.map Prod.fst)).exec s =
      fields.foldl (fun t f => update t f.1 (f.2 ++ t f.1)) (update s 19 tail) ∧
    (loadRuntimeFields (fields.map Prod.fst)).cost s ≤ fields.length*(10*R+7) := by
  induction fields with
  | nil =>
    intro tail s hd hs hz hR
    have hs0 : s 19 = tail := by simpa using hs
    constructor
    · simp only [loadRuntimeFields,List.map_nil,exec_seqs_nil,List.foldl_nil]
      rw [←hs0,update_eq_self]
    · simp [loadRuntimeFields]
  | cons f fields ih =>
    intro tail s hd hs hz hR
    let rest := fields.flatMap (fun f => ECDLP.L61.block f.2) ++ tail
    have hdst : f.1 < 19 := hd f (by simp)
    have hs' : s 19 = ECDLP.L61.block f.2 ++ rest := by
      simpa [rest,List.flatMap_cons,List.append_assoc] using hs
    have he := loadRuntimeField_exec f.1 hdst f.2 rest s hs' hz
    have hc := loadRuntimeField_cost_linear f.1 hdst f.2 rest s hs' hz
    let t := update (update s 19 rest) f.1 (f.2 ++ s f.1)
    have ht19 : t 19 = rest := by simp [t,show (19:ℕ) ≠ f.1 by omega]
    have hzt : ∀ i ∈ [20,21,22,23,24], t i = [] := by
      intro i hi
      have hn19 : i ≠ 19 := by intro h; subst i; norm_num at hi
      have hndi : i ≠ f.1 := by
        have hge : 20 ≤ i := by norm_num at hi; omega
        omega
      simpa [t,update_of_ne hn19,update_of_ne hndi] using hz i hi
    have hrest : rest.length ≤ (s 19).length := by
      have heq : (s 19).length = (ECDLP.L61.block f.2).length + rest.length := by
        simpa only [List.length_append] using congrArg List.length hs'
      omega
    obtain ⟨ie,ic⟩ := ih tail t (fun g hg => hd g (List.mem_cons_of_mem f hg))
      ht19 hzt (by rw [ht19]; exact hrest.trans hR)
    have hupdate : update t 19 tail = update (update s 19 tail) f.1
        (f.2 ++ (update s 19 tail) f.1) := by
      funext j
      by_cases hj19 : j = 19
      · subst j; simp [t,show (19:ℕ) ≠ f.1 by omega]
      by_cases hjdst : j = f.1
      · subst j; simp [t,show f.1 ≠ 19 by omega]
      simp [t,update_of_ne hj19,update_of_ne hjdst]
    constructor
    · change (loadRuntimeFields (fields.map Prod.fst)).exec ((loadRuntimeField f.1).exec s) = _
      rw [he,ie,hupdate,List.foldl_cons]
    · change (loadRuntimeField f.1).cost s +
        (loadRuntimeFields (fields.map Prod.fst)).cost ((loadRuntimeField f.1).exec s) ≤ _
      rw [he,List.length_cons,Nat.succ_mul]
      change (loadRuntimeField f.1).cost s + (loadRuntimeFields (fields.map Prod.fst)).cost t ≤ _
      have hb := Nat.mul_le_mul_left 10 hR
      omega

def runtimeInputLoader : SProg := .seq (move 0 20)
  (.seq (move 20 19) (loadRuntimeFields [11,15,17,14,18,0]))

theorem runtimeInputLoader_spec (width gateControl outputControl gates outputs wires : List Bool) :
    let input := [width,gateControl,outputControl,gates,outputs,wires].flatMap ECDLP.L61.block
    runtimeInputLoader.exec (initStacks input) =
      update (update (update (update (update (update (fun _ => []) 11 width)
        15 gateControl) 17 outputControl) 14 gates) 18 outputs) 0 wires ∧
    runtimeInputLoader.cost (initStacks input) ≤ 64*input.length+44 := by
  intro input
  let fields : List (ℕ × List Bool) :=
    [(11,width),(15,gateControl),(17,outputControl),(14,gates),(18,outputs),(0,wires)]
  let s : Stacks := update (fun _ => []) 19 input
  have hload := loadRuntimeFields_invariant input.length fields [] s
    (by
      intro f hf
      simp [fields] at hf
      rcases hf with rfl|rfl|rfl|rfl|rfl|rfl <;> norm_num)
    (by simp [s,fields,input])
    (by
      intro i hi
      have hn : i ≠ 19 := by intro h; subst i; norm_num at hi
      simp [s,update_of_ne hn])
    (by simp [s])
  have he : (move 20 19).exec ((move 0 20).exec (initStacks input)) = s := by
    rw [exec_move (show (20:ℕ) ≠ 19 by decide),exec_move (show (0:ℕ) ≠ 20 by decide)]
    funext j
    simp [s,initStacks,update_apply]
  have hc : (move 0 20).cost (initStacks input) +
      (move 20 19).cost ((move 0 20).exec (initStacks input)) = 4*input.length+2 := by
    rw [cost_move 0 20 (by decide),cost_move 20 19 (by decide),exec_move (by decide)]
    simp [initStacks]; omega
  constructor
  · rw [runtimeInputLoader,exec_seq,exec_seq,he]
    have hev := hload.1
    change (loadRuntimeFields [11,15,17,14,18,0]).exec s = _ at hev
    rw [hev]
    simp only [fields,List.foldl_cons,List.foldl_nil]
    funext j
    simp [s,update_apply]
  · rw [runtimeInputLoader,cost_seq,cost_seq,he]
    have hcv := hload.2
    change (loadRuntimeFields [11,15,17,14,18,0]).cost s ≤ 6*(10*input.length+7) at hcv
    omega

theorem runtimeInputLoader_wf : runtimeInputLoader.WF = true := by decide

theorem runtimeInputLoader_stacks : runtimeInputLoader.StacksBelow 25 = true := by decide

end Factoring.Aux.SProg
