import MachineChordSlope
import MachineAffineCoordinates

/-!
Compiled chord arithmetic contracts. These are generic upstream candidates.
The point endpoint covers active, finite, distinct-X inputs; cost contracts count
the existing list-backed evaluator, not construction or bit-level execution.
See PRODUCTION_EXPONENT_PROOF_MAP_20261202.md in the parent study.
-/

namespace TensorBoundaryBounds.BooleanNetlist
open WeierstrassCurve WeierstrassCurve.Affine

def compileChordPoint (f t select N : ℕ) (xa xb ya yb ones mi : List ℕ) : CompiledRows 2 :=
  let slope := compileChordSlope f t select N xa xb ya yb ones mi
  let coords := compileAffineCoordinates (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xa slope.gates.length) (shiftRefs xb slope.gates.length)
    (shiftRefs ya slope.gates.length) (shiftRefs mi slope.gates.length)
  ⟨slope.gates ++ coords.gates,coords.outputs⟩

theorem compileChordPoint_point_add {width N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (f t select : ℕ) (xa xb ya yb ones mi : List ℕ) (wires : List Bool)
    (XA XB YA YB : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ha : readOutputs wires xa = XA.val) (hb : readOutputs wires xb = XB.val)
    (hy : readOutputs wires ya = YA.val) (hz : readOutputs wires yb = YB.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width)
    (har : PrimeModularGates.wordNat XA < N) (hbr : PrimeModularGates.wordNat XB < N)
    (hyr : PrimeModularGates.wordNat YA < N) (hzr : PrimeModularGates.wordNat YB < N)
    (hA : W.Nonsingular (PrimeModularGates.wordValueMod N XA) (PrimeModularGates.wordValueMod N YA))
    (hB : W.Nonsingular (PrimeModularGates.wordValueMod N XB) (PrimeModularGates.wordValueMod N YB))
    (hsel : wires.getD select false = true)
    (hne : PrimeModularGates.wordValueMod N XA ≠ PrimeModularGates.wordValueMod N XB) :
    let out := fun r => (PrimeModularGates.decode
      (readOutputs (eval (compileChordPoint f t select N xa xb ya yb ones mi).gates wires)
        ((compileChordPoint f t select N xa xb ya yb ones mi).outputs r)) : ZMod N)
    ∃ hS : W.Nonsingular (out 0) (out 1),
      Point.some (out 0) (out 1) hS = Point.some _ _ hA + Point.some _ _ hB := by
  let slope := compileChordSlope f t select N xa xb ya yb ones mi
  have hal : xa.length = width := by simpa only [readOutputs,List.length_map,XA.property] using congrArg List.length ha
  have hbl : xb.length = width := by simpa only [readOutputs,List.length_map,XB.property] using congrArg List.length hb
  have hyl : ya.length = width := by simpa only [readOutputs,List.length_map,YA.property] using congrArg List.length hy
  have hzl : yb.length = width := by simpa only [readOutputs,List.length_map,YB.property] using congrArg List.length hz
  have hol : ones.length = width := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width 1).property] using congrArg List.length ho
  have hml : mi.length = width := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width N).property] using congrArg List.length hm
  have hlen : slope.outputs.length = width :=
    (compileChordSlope_lengths f t select N xa xb ya yb ones mi
      (by omega) (by omega) (by omega) (by omega) (by omega)).2.trans hal
  let l : PrimeModularGates.Word width := ⟨(runCompiled slope wires).value, by
    rw [runCompiled_value]
    simpa only [readOutputs,List.length_map] using hlen⟩
  have hl : readOutputs (eval slope.gates wires) slope.outputs = l.val :=
    (runCompiled_value slope wires).symm
  have hlr : PrimeModularGates.wordNat l < N :=
    compileChordSlope_reduced f t select N xa xb ya yb ones mi wires YA YB hf ht hy hz hm
      (NeZero.pos N) hc hyr hzr
  have hsl : PrimeModularGates.wordValueMod N l = W.slope
      (PrimeModularGates.wordValueMod N XA) (PrimeModularGates.wordValueMod N XB)
      (PrimeModularGates.wordValueMod N YA) (PrimeModularGates.wordValueMod N YB) :=
    compileChordSlope_affine_slope f t select xa xb ya yb ones mi wires XA XB YA YB W
      hf ht ha hb hy hz ho hm hc har hbr hyr hzr hsel hne
  have hp := compileAffineCoordinates_point_add W hW (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xa slope.gates.length) (shiftRefs xb slope.gates.length)
    (shiftRefs ya slope.gates.length) (shiftRefs mi slope.gates.length) (eval slope.gates wires)
    l XA XB YA (PrimeModularGates.wordValueMod N YB)
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht) hl
    (by rw [read_shiftRefs]; exact ha) (by rw [read_shiftRefs]; exact hb)
    (by rw [read_shiftRefs]; exact hy) (by rw [read_shiftRefs]; exact hm)
    hc hlr har hbr hyr hA hB hne hsl
  simpa only [compileChordPoint,eval_append,slope] using hp

theorem compileChordPoint_lengths (f t select N : ℕ) (xa xb ya yb ones mi : List ℕ)
    (hb : xb.length = xa.length) (hy : ya.length = xa.length) (hz : yb.length = xa.length)
    (ho : ones.length = xa.length) (hm : mi.length = xa.length) :
    (compileChordPoint f t select N xa xb ya yb ones mi).gates.length =
      (58*xa.length*xa.length+3*xa.length)*Nat.size (N-2)+87*xa.length*xa.length+147*xa.length+6 ∧
      ∀ r, ((compileChordPoint f t select N xa xb ya yb ones mi).outputs r).length = xa.length := by
  let slope := compileChordSlope f t select N xa xb ya yb ones mi
  let coords := compileAffineCoordinates (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xa slope.gates.length) (shiftRefs xb slope.gates.length)
    (shiftRefs ya slope.gates.length) (shiftRefs mi slope.gates.length)
  have hs := compileChordSlope_lengths f t select N xa xb ya yb ones mi hb hy hz ho hm
  have hsl : slope.outputs.length = xa.length := hs.2
  have hc := compileAffineCoordinates_lengths (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xa slope.gates.length) (shiftRefs xb slope.gates.length)
    (shiftRefs ya slope.gates.length) (shiftRefs mi slope.gates.length)
    (by simp only [shiftRefs_length,hsl]) (by simp only [shiftRefs_length,hb,hsl])
    (by simp only [shiftRefs_length,hy,hsl]) (by simp only [shiftRefs_length,hm,hsl])
  have hg : (slope.gates ++ coords.gates).length =
      (58*xa.length*xa.length+3*xa.length)*Nat.size (N-2)+87*xa.length*xa.length+147*xa.length+6 := by
    rw [List.length_append,hs.1,hc.1,hsl]
    ring
  have hout : ∀ r, (coords.outputs r).length = xa.length := by
    intro r
    exact (hc.2 r).trans hsl
  simpa only [compileChordPoint,slope,coords] using And.intro hg hout

theorem compileChordPoint_steps_le (f t select N : ℕ) (xa xb ya yb ones mi : List ℕ) (wires : List Bool)
    (hb : xb.length = xa.length) (hy : ya.length = xa.length) (hz : yb.length = xa.length)
    (ho : ones.length = xa.length) (hm : mi.length = xa.length) :
    let w := xa.length
    let g := (58*w*w+3*w)*Nat.size (N-2)+87*w*w+147*w+6
    (runCompiled (flattenRows (compileChordPoint f t select N xa xb ya yb ones mi)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(2*w)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileChordPoint f t select N xa xb ya yb ones mi)) wires
  rw [flattenRows_outputs_length _ _ (compileChordPoint_lengths f t select N xa xb ya yb ones mi hb hy hz ho hm).2] at h
  simpa only [flattenRows,(compileChordPoint_lengths f t select N xa xb ya yb ones mi hb hy hz ho hm).1] using h

theorem compileChordPoint_valid (f t select N n : ℕ) (xa xb ya yb ones mi : List ℕ)
    (hb : xb.length = xa.length) (hy : ya.length = xa.length) (hz : yb.length = xa.length)
    (ho : ones.length = xa.length) (hm : mi.length = xa.length)
    (hf : f < n) (ht : t < n) (hsel : select < n)
    (hxa : ∀ i ∈ xa, i < n) (hxb : ∀ i ∈ xb, i < n)
    (hya : ∀ i ∈ ya, i < n) (hyb : ∀ i ∈ yb, i < n)
    (hones : ∀ i ∈ ones, i < n) (hmi : ∀ i ∈ mi, i < n) :
    WellFormed n (compileChordPoint f t select N xa xb ya yb ones mi).gates ∧
      ∀ r, ∀ i ∈ (compileChordPoint f t select N xa xb ya yb ones mi).outputs r,
        i < n+(compileChordPoint f t select N xa xb ya yb ones mi).gates.length := by
  let slope := compileChordSlope f t select N xa xb ya yb ones mi
  let coords := compileAffineCoordinates (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xa slope.gates.length) (shiftRefs xb slope.gates.length)
    (shiftRefs ya slope.gates.length) (shiftRefs mi slope.gates.length)
  have hs := compileChordSlope_valid f t select N n xa xb ya yb ones mi
    hb hy hz ho hm hf ht hsel hxa hxb hya hyb hones hmi
  have hsl : slope.outputs.length = xa.length :=
    (compileChordSlope_lengths f t select N xa xb ya yb ones mi hb hy hz ho hm).2
  have hc := compileAffineCoordinates_valid (f+slope.gates.length) (t+slope.gates.length) (n+slope.gates.length)
    slope.outputs (shiftRefs xa slope.gates.length) (shiftRefs xb slope.gates.length)
    (shiftRefs ya slope.gates.length) (shiftRefs mi slope.gates.length)
    (by simp only [shiftRefs_length,hsl]) (by simp only [shiftRefs_length,hb,hsl])
    (by simp only [shiftRefs_length,hy,hsl]) (by simp only [shiftRefs_length,hm,hsl])
    (by omega) (by omega) hs.2 (shiftRefs_valid _ n _ hxa) (shiftRefs_valid _ n _ hxb)
    (shiftRefs_valid _ n _ hya) (shiftRefs_valid _ n _ hmi)
  have hv : WellFormed n (slope.gates ++ coords.gates) := (wellFormed_append _ _ _).mpr ⟨hs.1,hc.1⟩
  have hout : ∀ r, ∀ i ∈ coords.outputs r, i < n+(slope.gates ++ coords.gates).length := by
    simpa only [List.length_append,Nat.add_assoc,coords] using hc.2
  simpa only [compileChordPoint,slope,coords] using And.intro hv hout

theorem compileChordPoint_reduced {width N : ℕ}
    (f t select : ℕ) (xa xb ya yb ones mi : List ℕ) (wires : List Bool)
    (XA XB YA YB : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (ha : readOutputs wires xa = XA.val) (hb : readOutputs wires xb = XB.val)
    (hy : readOutputs wires ya = YA.val) (hz : readOutputs wires yb = YB.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hN : 0 < N) (hc : 2*N ≤ 2^width)
    (har : PrimeModularGates.wordNat XA < N) (hbr : PrimeModularGates.wordNat XB < N)
    (hyr : PrimeModularGates.wordNat YA < N) (hzr : PrimeModularGates.wordNat YB < N) (r : Fin 2) :
    PrimeModularGates.decode (readOutputs
      (eval (compileChordPoint f t select N xa xb ya yb ones mi).gates wires)
      ((compileChordPoint f t select N xa xb ya yb ones mi).outputs r)) < N := by
  let slope := compileChordSlope f t select N xa xb ya yb ones mi
  have hal : xa.length = width := by simpa only [readOutputs,List.length_map,XA.property] using congrArg List.length ha
  have hbl : xb.length = width := by simpa only [readOutputs,List.length_map,XB.property] using congrArg List.length hb
  have hyl : ya.length = width := by simpa only [readOutputs,List.length_map,YA.property] using congrArg List.length hy
  have hzl : yb.length = width := by simpa only [readOutputs,List.length_map,YB.property] using congrArg List.length hz
  have hol : ones.length = width := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width 1).property] using congrArg List.length ho
  have hml : mi.length = width := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width N).property] using congrArg List.length hm
  have hlen : slope.outputs.length = width :=
    (compileChordSlope_lengths f t select N xa xb ya yb ones mi
      (by omega) (by omega) (by omega) (by omega) (by omega)).2.trans hal
  let l : PrimeModularGates.Word width := ⟨(runCompiled slope wires).value, by
    rw [runCompiled_value]
    simpa only [readOutputs,List.length_map] using hlen⟩
  have hl : readOutputs (eval slope.gates wires) slope.outputs = l.val :=
    (runCompiled_value slope wires).symm
  have hlr : PrimeModularGates.wordNat l < N :=
    compileChordSlope_reduced f t select N xa xb ya yb ones mi wires YA YB hf ht hy hz hm
      hN hc hyr hzr
  have hp := compileAffineCoordinates_reduced (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xa slope.gates.length) (shiftRefs xb slope.gates.length)
    (shiftRefs ya slope.gates.length) (shiftRefs mi slope.gates.length) (eval slope.gates wires)
    l XA XB YA
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht) hl
    (by rw [read_shiftRefs]; exact ha) (by rw [read_shiftRefs]; exact hb)
    (by rw [read_shiftRefs]; exact hy) (by rw [read_shiftRefs]; exact hm)
    hN hc hlr har hbr hyr r
  simpa only [compileChordPoint,eval_append,slope] using hp

end TensorBoundaryBounds.BooleanNetlist
