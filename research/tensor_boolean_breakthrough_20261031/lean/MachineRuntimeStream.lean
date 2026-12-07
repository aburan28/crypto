import MachineRuntimeTransfer
import MachineRuntimeGate

/-! Fixed runtime components. See FLAT_RUNTIME_PROOF_MAP_20261203.md for
input domain, cost conventions, dependencies, and verification status. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def runtimeGateWidth : SProg := .seq (copy 11 7 9)
  (.seq (copy 11 7 9) (.seq (.push 7 false) (.push 7 false)))

theorem runtimeGateWidth_exec (s : Stacks) (h7 : s 7 = []) (h9 : s 9 = []) :
    runtimeGateWidth.exec s = update s 7 (false::false::(s 11++s 11)) := by
  rw [runtimeGateWidth,exec_seq,exec_copy (by decide) (by decide) (by decide) s h9]
  rw [exec_seq,exec_copy (by decide) (by decide) (by decide) _ (by simpa using h9)]
  simp [h7,exec_seq,exec_push,update_idem]

theorem runtimeGateWidth_cost (s : Stacks) (h9 : s 9 = []) :
    runtimeGateWidth.cost s = 10*(s 11).length+6 := by
  rw [runtimeGateWidth,cost_seq,cost_copy (by decide) (by decide) (by decide) s h9,
    exec_copy (by decide) (by decide) (by decide) s h9,cost_seq,
    cost_copy (by decide) (by decide) (by decide) _ (by simpa using h9)]
  simp [cost_seq]
  omega

def loadGatePrefix : SProg := .seq (transfer 14 9 8) (.seq runtimeGateWidth runtimePrefix)

theorem loadGatePrefix_exec (s : Stacks) (block tail : List Bool)
    (hl : block.length = 2*(s 11).length+2) (hs : s 14 = block++tail)
    (h3 : s 3 = []) (h7 : s 7 = []) (h8 : s 8 = []) (h9 : s 9 = []) :
    loadGatePrefix.exec s = update (update (update s 14 []) 8 tail) 3 block := by
  rw [loadGatePrefix,exec_seq,transfer_exec (by decide) (by decide) (by decide) s h9]
  simp only [h8,List.append_nil]
  rw [exec_seq,runtimeGateWidth_exec _ (by simpa using h7) (by simpa using h9)]
  rw [runtimePrefix_exec _ block tail (by simp [hl]; omega) (by simpa using hs)
    (by simpa using h9) (by simpa using h3)]
  stacks_ext

theorem loadGatePrefix_cost_le (s : Stacks) (h7 : s 7 = []) (h8 : s 8 = []) (h9 : s 9 = []) :
    loadGatePrefix.cost s ≤ 4*(s 14).length+20*(s 11).length+20 := by
  let t := update (update s 14 []) 8 (s 14)
  have he : (transfer 14 9 8).exec s = t := by
    simpa [t,h8] using transfer_exec (src := 14) (tmp := 9) (dst := 8)
      (by decide) (by decide) (by decide) s h9
  have hw := runtimeGateWidth_exec t (by simpa [t] using h7) (by simpa [t] using h9)
  have hp := runtimePrefix_cost_all (runtimeGateWidth.exec t) (by simp [hw,t,h9])
  rw [loadGatePrefix,cost_seq,he,cost_seq,transfer_cost (by decide) (by decide) s h9,
    runtimeGateWidth_cost t (by simpa [t] using h9)]
  simp [hw,t] at hp ⊢
  omega

def loadGateBlock : SProg := .seq loadGatePrefix (.seq (transfer 8 9 14) (transfer 3 9 8))

theorem loadGateBlock_exec (s : Stacks) (block tail : List Bool)
    (hl : block.length = 2*(s 11).length+2) (hs : s 14 = block++tail)
    (h3 : s 3 = []) (h7 : s 7 = []) (h8 : s 8 = []) (h9 : s 9 = []) :
    loadGateBlock.exec s = update (update s 14 tail) 8 block := by
  rw [loadGateBlock,exec_seq,loadGatePrefix_exec s block tail hl hs h3 h7 h8 h9,
    exec_seq,transfer_exec (src := 8) (tmp := 9) (dst := 14) (by decide) (by decide) (by decide) _ (by simpa using h9),
    transfer_exec (src := 3) (tmp := 9) (dst := 8) (by decide) (by decide) (by decide) _ (by simpa using h9)]
  funext j
  by_cases hA : j = 3
  · subst j; simp [h3]
  by_cases hB : j = 8
  · subst j; simp
  by_cases hC : j = 14
  · subst j; simp
  simp [update_of_ne hA,update_of_ne hB,update_of_ne hC]

theorem loadGateBlock_cost_le (s : Stacks) (block tail : List Bool)
    (hl : block.length = 2*(s 11).length+2) (hs : s 14 = block++tail)
    (h3 : s 3 = []) (h7 : s 7 = []) (h8 : s 8 = []) (h9 : s 9 = []) :
    loadGateBlock.cost s ≤ 8*(s 14).length+20*(s 11).length+24 := by
  have hc := loadGatePrefix_cost_le s h7 h8 h9
  rw [loadGateBlock,cost_seq,cost_seq,loadGatePrefix_exec s block tail hl hs h3 h7 h8 h9,
    transfer_cost (by decide) (by decide) _ (by simpa using h9),
    transfer_exec (by decide) (by decide) (by decide) _ (by simpa using h9),
    transfer_cost (by decide) (by decide) _ (by simpa using h9)]
  simp only [update_self,update_of_ne (show (8:ℕ) ≠ 3 by decide),
    update_of_ne (show (3:ℕ) ≠ 14 by decide),update_of_ne (show (3:ℕ) ≠ 8 by decide)]
  rw [hs,List.length_append] at hc ⊢
  omega

theorem loadGateBlock_wf : loadGateBlock.WF = true := by decide

theorem loadGateBlock_stacks : loadGateBlock.StacksBelow 15 = true := by decide

def streamGateStep : SProg := .seq loadGateBlock (.seq runtimeGate (move 6 0))

theorem streamGateStep_spec (s : Stacks) (g : Gate) (tail : List Bool)
    (hs : s 14 = encodeGateBits (s 11).length g ++ tail)
    (hl : g.left < 2^(s 11).length) (hr : g.right < 2^(s 11).length)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,8,9,12], s i = []) :
    streamGateStep.exec s = update (update s 14 tail) 0 (evalGate g (s 0)::s 0) ∧
    streamGateStep.cost s ≤ (12*(s 11).length+24)*(s 0).length+
      8*(s 14).length+42*(s 11).length+55 := by
  have hlen : (encodeGateBits (s 11).length g).length = 2*(s 11).length+2 := by
    simpa only [Nat.add_comm] using encodeGateBits_length (s 11).length g
  have he := loadGateBlock_exec s _ tail hlen hs
    (hz 3 (by simp)) (hz 7 (by simp)) (hz 8 (by simp)) (hz 9 (by simp))
  have hc := loadGateBlock_cost_le s _ tail hlen hs
    (hz 3 (by simp)) (hz 7 (by simp)) (hz 8 (by simp)) (hz 9 (by simp))
  let t := update (update s 14 tail) 8 (encodeGateBits (s 11).length g)
  have ht : loadGateBlock.exec s = t := he
  have incl : ([1,2,3,4,5,6,7,9,12] : List ℕ) ⊆ [1,2,3,4,5,6,7,8,9,12] := by decide
  have htz : ∀ i ∈ [1,2,3,4,5,6,7,9,12], t i = [] := by
    intro i hi
    have hn8 : i ≠ 8 := by intro h; subst i; norm_num at hi
    have hn14 : i ≠ 14 := by intro h; subst i; norm_num at hi
    simpa [t,update_of_ne hn8,update_of_ne hn14] using hz i (incl hi)
  obtain ⟨hg,cg⟩ := runtimeGate_encoded t g (by simp [t]) htz
  have hge : runtimeGate.exec t = update (update t 8 []) 6 [evalGate g (t 0)] := by
    simpa only [evalGate,
      readBinaryWire_encode (t 0) (t 11).length g.left (by simpa [t] using hl),
      readBinaryWire_encode (t 0) (t 11).length g.right (by simpa [t] using hr)] using hg
  have hmove : (move 6 0).cost (runtimeGate.exec t) = 3 := by
    rw [cost_move 6 0 (by decide),hge]; rfl
  constructor
  · rw [streamGateStep,exec_seq,exec_seq,ht,hge,exec_move (by decide)]
    have h6 := hz 6 (by simp)
    have h8 := hz 8 (by simp)
    dsimp only [t]
    funext j
    by_cases h0 : j = 0
    · subst j; simp
    by_cases h6j : j = 6
    · subst j; simp [h6]
    by_cases h8j : j = 8
    · subst j; simp [h8]
    by_cases h14 : j = 14
    · subst j; simp
    simp [update_of_ne h0,update_of_ne h6j,update_of_ne h8j,update_of_ne h14]
  · rw [streamGateStep,cost_seq,cost_seq,ht,hmove]
    simp only [t,update_of_ne (show (0:ℕ) ≠ 8 by decide),
      update_of_ne (show (0:ℕ) ≠ 14 by decide),update_of_ne (show (11:ℕ) ≠ 8 by decide),
      update_of_ne (show (11:ℕ) ≠ 14 by decide)] at cg
    change runtimeGate.cost t ≤ _ at cg
    omega

theorem streamGateStep_wf : streamGateStep.WF = true := by decide

theorem streamGateStep_stacks : streamGateStep.StacksBelow 15 = true := by decide

theorem streamGateStep_control : streamGateStep.uses 15 = false := by decide

end Factoring.Aux.SProg
