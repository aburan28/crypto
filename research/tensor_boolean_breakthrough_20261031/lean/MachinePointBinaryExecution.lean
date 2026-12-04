import MachinePointAddition

/-! Prepared binary point execution contracts. Source-word acquisition, constant
generation, compilation, encoding/templates and physical allocation remain excluded. -/

namespace TensorBoundaryBounds.BooleanNetlist

theorem flattenRows_reference_fit {rows : ℕ} (p : CompiledRows rows) (n : ℕ)
    (hg : WellFormed n p.gates) (ho : ∀ r, ∀ i ∈ p.outputs r, i < n+p.gates.length) :
    (∀ g ∈ p.gates, g.left < 2^Nat.size (n+p.gates.length) ∧ g.right < 2^Nat.size (n+p.gates.length)) ∧
      ∀ i ∈ (flattenRows p).outputs, i < 2^Nat.size (n+p.gates.length) := by
  apply valid_netlist_reference_fit n (flattenRows p) hg
  intro i hi
  simp only [flattenRows,List.mem_flatten,List.mem_ofFn] at hi
  obtain ⟨xs,⟨r,rfl⟩,hi⟩ := hi
  exact ho r i hi

theorem compilePointAddition_binary_value (f t a b N : ℕ) (xa xb ya yb a4 ones mi : List ℕ) (wires : List Bool)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length) (hyb : yb.length = xa.length)
    (ha4 : a4.length = xa.length) (ho : ones.length = xa.length) (hmi : mi.length = xa.length)
    (hf : f < wires.length) (ht : t < wires.length) (ha : a < wires.length) (hb : b < wires.length)
    (hxa : ∀ i ∈ xa, i < wires.length) (hxbs : ∀ i ∈ xb, i < wires.length)
    (hyas : ∀ i ∈ ya, i < wires.length) (hybs : ∀ i ∈ yb, i < wires.length)
    (ha4s : ∀ i ∈ a4, i < wires.length) (hones : ∀ i ∈ ones, i < wires.length) (hmis : ∀ i ∈ mi, i < wires.length) :
    let p := compilePointAddition f t a b N xa xb ya yb a4 ones mi
    (runEncodedNetlist (encodeNetlistBits (Nat.size (wires.length+p.gates.length)) (flattenRows p)) wires).value =
      some ((List.ofFn (fun r => readOutputs (eval p.gates wires) (p.outputs r))).flatten) := by
  let p := compilePointAddition f t a b N xa xb ya yb a4 ones mi
  have hv := compilePointAddition_valid f t a b N wires.length xa xb ya yb a4 ones mi
    hxb hya hyb ha4 ho hmi hf ht ha hb hxa hxbs hyas hybs ha4s hones hmis
  have hfit := flattenRows_reference_fit p wires.length hv.1 hv.2
  have h := runEncodedNetlist_encode_value (Nat.size (wires.length+p.gates.length))
    (flattenRows p) wires hfit.1 hfit.2
  simpa only [flattenRows_value] using h

theorem compilePointAddition_binary_steps_le (f t a b N : ℕ) (xa xb ya yb a4 ones mi : List ℕ) (wires : List Bool)
    (hxb : xb.length = xa.length) (hya : ya.length = xa.length) (hyb : yb.length = xa.length)
    (ha4 : a4.length = xa.length) (ho : ones.length = xa.length) (hmi : mi.length = xa.length)
    (hf : f < wires.length) (ht : t < wires.length) (ha : a < wires.length) (hb : b < wires.length)
    (hxa : ∀ i ∈ xa, i < wires.length) (hxbs : ∀ i ∈ xb, i < wires.length)
    (hyas : ∀ i ∈ ya, i < wires.length) (hybs : ∀ i ∈ yb, i < wires.length)
    (ha4s : ∀ i ∈ a4, i < wires.length) (hones : ∀ i ∈ ones, i < wires.length) (hmis : ∀ i ∈ mi, i < wires.length) :
    let p := compilePointAddition f t a b N xa xb ya yb a4 ones mi
    let g := 2*(58*xa.length*xa.length+3*xa.length)*Nat.size (N-2)+203*xa.length*xa.length+360*xa.length+23
    let k := Nat.size (wires.length+g)
    (runEncodedNetlist (encodeNetlistBits k (flattenRows p)) wires).steps ≤
      3+g*(4*k+10+2*(5*k+3)*(wires.length+g+1))+
        (1+2*xa.length)*(2*k+5+(5*k+3)*(wires.length+g+1)) := by
  let p := compilePointAddition f t a b N xa xb ya yb a4 ones mi
  have hv := compilePointAddition_valid f t a b N wires.length xa xb ya yb a4 ones mi
    hxb hya hyb ha4 ho hmi hf ht ha hb hxa hxbs hyas hybs ha4s hones hmis
  have hfit := flattenRows_reference_fit p wires.length hv.1 hv.2
  have hl := compilePointAddition_lengths f t a b N xa xb ya yb a4 ones mi hxb hya hyb ha4 ho hmi
  have hflat : (flattenRows p).outputs.length = 1+2*xa.length := by
    simp only [flattenRows,p,List.length_flatten,List.map_ofFn,Function.comp_def,List.sum_ofFn,
      Fin.sum_univ_three,hl.2.1,hl.2.2.1,hl.2.2.2]
    omega
  have h := runEncodedNetlist_encode_steps (Nat.size (wires.length+p.gates.length))
    (flattenRows p) wires hfit.1 hfit.2
  rw [hflat] at h
  simpa only [flattenRows,p,hl.1] using h

end TensorBoundaryBounds.BooleanNetlist
