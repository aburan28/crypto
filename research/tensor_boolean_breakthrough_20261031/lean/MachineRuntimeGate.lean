import MachineRuntimeOperand

/-! Runtime stack implementation bridges. Inputs and workspace assumptions are explicit.
This module does not establish a complete ECDLP algorithm or a subexponential bound.
Generic SProg components are upstream candidates; these bridges also depend on the
project counted interpreter/encoding contracts. See RUNTIME_STACK_PROOF_MAP_20261203.md. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def runtimePair : SProg := .seq runtimeOperand (.seq (move 6 12) runtimeOperand)

theorem runtimePair_spec (s : Stacks) (left right : List Bool)
    (hl : left.length = (s 11).length) (hr : right.length = (s 11).length)
    (hs : s 8 = left++right)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,9,12], s i = []) :
    runtimePair.exec s = update (update (update s 8 []) 12 [(readBinaryWire (s 0) left).value])
      6 [(readBinaryWire (s 0) right).value] ∧
    runtimePair.cost s ≤ (12*(s 11).length+24)*(s 0).length+22*(s 11).length+23 := by
  have e1 := runtimeOperand_exec s left right hl hs
    (hz 1 (by simp)) (hz 2 (by simp)) (hz 3 (by simp)) (hz 4 (by simp))
    (hz 5 (by simp)) (hz 6 (by simp)) (hz 7 (by simp)) (hz 9 (by simp))
  have c1 := runtimeOperand_cost_le s left right hl hs
    (hz 1 (by simp)) (hz 2 (by simp)) (hz 3 (by simp)) (hz 4 (by simp))
    (hz 5 (by simp)) (hz 6 (by simp)) (hz 7 (by simp)) (hz 9 (by simp))
  let t := update (update s 8 right) 12 [(readBinaryWire (s 0) left).value]
  have em : (move 6 12).exec (runtimeOperand.exec s) = t := by
    rw [e1,exec_move (by decide)]
    have h6 := hz 6 (by simp)
    have h12 := hz 12 (by simp)
    dsimp [t]
    stacks_ext
  have htz : ∀ i ∈ [1,2,3,4,5,6,7,9], t i = [] := by
    intro i hi
    have hi' : i ∈ [1,2,3,4,5,6,7,9,12] := List.mem_append_left [12] hi
    have hn8 : i ≠ 8 := by intro he; subst i; norm_num at hi
    have hn12 : i ≠ 12 := by intro he; subst i; norm_num at hi
    simpa [t,update_of_ne hn8,update_of_ne hn12] using hz i hi'
  have e2 := runtimeOperand_exec t right [] (by simpa [t] using hr) (by simp [t])
    (htz 1 (by simp)) (htz 2 (by simp)) (htz 3 (by simp)) (htz 4 (by simp))
    (htz 5 (by simp)) (htz 6 (by simp)) (htz 7 (by simp)) (htz 9 (by simp))
  have c2 := runtimeOperand_cost_le t right [] (by simpa [t] using hr) (by simp [t])
    (htz 1 (by simp)) (htz 2 (by simp)) (htz 3 (by simp)) (htz 4 (by simp))
    (htz 5 (by simp)) (htz 6 (by simp)) (htz 7 (by simp)) (htz 9 (by simp))
  have cm : (move 6 12).cost (runtimeOperand.exec s) = 3 := by
    rw [cost_move 6 12 (by decide),e1]; rfl
  constructor
  · rw [runtimePair,exec_seq,exec_seq,em,e2]
    dsimp [t]
    stacks_ext
  · rw [runtimePair,cost_seq,cost_seq,em,cm]
    simp only [t,update_of_ne (show (0:ℕ) ≠ 12 by decide),
      update_of_ne (show (0:ℕ) ≠ 8 by decide),update_of_ne (show (11:ℕ) ≠ 12 by decide),
      update_of_ne (show (11:ℕ) ≠ 8 by decide)] at c2
    nlinarith

def applyRuntimeOp (op : Op) : SProg :=
  .read 12
    (.read 6 (.push 6 (op.apply true true)) (.push 6 (op.apply true false)) .skip)
    (.read 6 (.push 6 (op.apply false true)) (.push 6 (op.apply false false)) .skip) .skip

theorem applyRuntimeOp_spec (op : Op) (s : Stacks) (l r : Bool)
    (hl : s 12 = [l]) (hr : s 6 = [r]) :
    (applyRuntimeOp op).exec s = update (update s 12 []) 6 [op.apply l r] ∧
    (applyRuntimeOp op).cost s = 3 := by
  cases l <;> cases r <;> simp [applyRuntimeOp,exec,cost,hl,hr,update_idem]

def runtimeGateBody (op : Op) : SProg := .seq runtimePair (applyRuntimeOp op)

theorem runtimeGateBody_spec (op : Op) (s : Stacks) (left right : List Bool)
    (hl : left.length = (s 11).length) (hr : right.length = (s 11).length)
    (hs : s 8 = left++right)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,9,12], s i = []) :
    (runtimeGateBody op).exec s = update (update s 8 []) 6
      [op.apply (readBinaryWire (s 0) left).value (readBinaryWire (s 0) right).value] ∧
    (runtimeGateBody op).cost s ≤ (12*(s 11).length+24)*(s 0).length+22*(s 11).length+26 := by
  obtain ⟨he,hc⟩ := runtimePair_spec s left right hl hr hs hz
  obtain ⟨oe,oc⟩ := applyRuntimeOp_spec op (runtimePair.exec s)
    (readBinaryWire (s 0) left).value (readBinaryWire (s 0) right).value
    (by simp [he]) (by simp [he])
  constructor
  · rw [runtimeGateBody,exec_seq,oe,he]
    have h12 := hz 12 (by simp)
    stacks_ext
  · rw [runtimeGateBody,cost_seq,oc]; omega

def runtimeGate : SProg :=
  .read 8 (.read 8 .skip (runtimeGateBody .and) .skip)
    (.read 8 (runtimeGateBody .or) (runtimeGateBody .xor) .skip) .skip

theorem runtimeGate_encoded (s : Stacks) (g : Gate)
    (hs : s 8 = encodeGateBits (s 11).length g)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,9,12], s i = []) :
    runtimeGate.exec s = update (update s 8 []) 6
      [g.op.apply (readBinaryWire (s 0) (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length g.left)).value
        (readBinaryWire (s 0) (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length g.right)).value] ∧
    runtimeGate.cost s ≤ (12*(s 11).length+24)*(s 0).length+22*(s 11).length+28 := by
  let payload := TensorBoundaryBounds.PrimeModularGates.encode (s 11).length g.left ++
    TensorBoundaryBounds.PrimeModularGates.encode (s 11).length g.right
  have hb := runtimeGateBody_spec g.op (update s 8 payload)
    (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length g.left)
    (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length g.right)
    (by simp [TensorBoundaryBounds.PrimeModularGates.encode_length])
    (by simp [TensorBoundaryBounds.PrimeModularGates.encode_length]) (by rfl)
    (by intro i hi; have hn : i ≠ 8 := by simp at hi; omega
        simpa [update_of_ne hn] using hz i hi)
  simp only [update_of_ne (show (11:ℕ) ≠ 8 by decide),
    update_of_ne (show (0:ℕ) ≠ 8 by decide),update_idem] at hb
  rcases g with ⟨op,l,r⟩
  cases op with
  | xor =>
    simp only [encodeGateBits,List.cons_append,List.nil_append] at hs
    rw [runtimeGate,exec_read_false hs,exec_read_false (l := payload) (by simp [payload]),
      cost_read_false hs,cost_read_false (l := payload) (by simp [payload])]
    simp only [update_idem]
    exact ⟨hb.1, by have hc := hb.2; change (runtimeGateBody Op.xor).cost (update s 8 payload) ≤ _ at hc; omega⟩
  | and =>
    simp only [encodeGateBits,List.cons_append,List.nil_append] at hs
    rw [runtimeGate,exec_read_true hs,exec_read_false (l := payload) (by simp [payload]),
      cost_read_true hs,cost_read_false (l := payload) (by simp [payload])]
    simp only [update_idem]
    exact ⟨hb.1, by have hc := hb.2; change (runtimeGateBody Op.and).cost (update s 8 payload) ≤ _ at hc; omega⟩
  | or =>
    simp only [encodeGateBits,List.cons_append,List.nil_append] at hs
    rw [runtimeGate,exec_read_false hs,exec_read_true (l := payload) (by simp [payload]),
      cost_read_false hs,cost_read_true (l := payload) (by simp [payload])]
    simp only [update_idem]
    exact ⟨hb.1, by have hc := hb.2; change (runtimeGateBody Op.or).cost (update s 8 payload) ≤ _ at hc; omega⟩

theorem runtimeGate_wf : runtimeGate.WF = true := by decide

theorem runtimeGate_stacks : runtimeGate.StacksBelow 13 = true := by decide

theorem runtimeGate_source (s : Stacks) (g : Gate)
    (hs : s 8 = encodeGateBits (s 11).length g)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,9,12], s i = []) :
    runtimeGate.exec s 6 =
      (runBinaryGate ((s 11).map (fun _ => ())) (s 8) (s 0)).value.toList := by
  have he := (runtimeGate_encoded s g hs hz).1
  have hv := congrArg Counted.value
    (runBinaryGate_encode ((s 11).map (fun _ => ())) g (s 0))
  simp only [List.length_map] at hv
  rw [he,update_self,hs,hv]
  rfl

theorem runtimeGate_evalGate (s : Stacks) (g : Gate)
    (hs : s 8 = encodeGateBits (s 11).length g)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,9,12], s i = [])
    (hl : g.left < 2^(s 11).length) (hr : g.right < 2^(s 11).length) :
    runtimeGate.exec s 6 = [evalGate g (s 0)] := by
  rw [runtimeGate_source s g hs hz,hs]
  have hv := runBinaryGate_value ((s 11).map (fun _ => ())) g (s 0)
    (by simpa using hl) (by simpa using hr)
  simp only [List.length_map] at hv
  rw [hv]
  rfl

end Factoring.Aux.SProg
