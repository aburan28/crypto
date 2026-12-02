import MachineTangentSlope
import MachineAffineCoordinates

/-! Compiled finite nonvertical doubling contracts. Generic upstream candidates.
Costs concern the existing list evaluator; infinity and vertical cases remain open. -/

namespace TensorBoundaryBounds.BooleanNetlist

open WeierstrassCurve WeierstrassCurve.Affine

def compileDoublePoint (f t select N : ℕ) (xs ys a4 ones mi : List ℕ) : CompiledRows 2 :=
  let slope := compileTangentSlope f t select N xs ys a4 ones mi
  let coords := compileAffineCoordinates (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xs slope.gates.length) (shiftRefs xs slope.gates.length)
    (shiftRefs ys slope.gates.length) (shiftRefs mi slope.gates.length)
  ⟨slope.gates ++ coords.gates,coords.outputs⟩

theorem compileDoublePoint_point_add {width N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (f t select : ℕ) (xs ys a4 ones mi : List ℕ) (wires : List Bool)
    (x y A : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (ha : readOutputs wires a4 = A.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hc : 2*N ≤ 2^width) (hxr : PrimeModularGates.wordNat x < N)
    (hyr : PrimeModularGates.wordNat y < N) (har : PrimeModularGates.wordNat A < N)
    (hcoeff : PrimeModularGates.wordValueMod N A = W.a₄)
    (hA : W.Nonsingular (PrimeModularGates.wordValueMod N x) (PrimeModularGates.wordValueMod N y))
    (hsel : wires.getD select false = true)
    (hY : PrimeModularGates.wordValueMod N y ≠ W.negY
      (PrimeModularGates.wordValueMod N x) (PrimeModularGates.wordValueMod N y)) :
    let out := fun r => (PrimeModularGates.decode
      (readOutputs (eval (compileDoublePoint f t select N xs ys a4 ones mi).gates wires)
        ((compileDoublePoint f t select N xs ys a4 ones mi).outputs r)) : ZMod N)
    ∃ hS : W.Nonsingular (out 0) (out 1),
      Point.some (out 0) (out 1) hS = Point.some _ _ hA + Point.some _ _ hA := by
  let slope := compileTangentSlope f t select N xs ys a4 ones mi
  have hxl : xs.length = width := by simpa only [readOutputs,List.length_map,x.property] using congrArg List.length hx
  have hyl : ys.length = width := by simpa only [readOutputs,List.length_map,y.property] using congrArg List.length hy
  have hal : a4.length = width := by simpa only [readOutputs,List.length_map,A.property] using congrArg List.length ha
  have hol : ones.length = width := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width 1).property] using congrArg List.length ho
  have hml : mi.length = width := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width N).property] using congrArg List.length hm
  have hlen : slope.outputs.length = width :=
    (compileTangentSlope_lengths f t select N xs ys a4 ones mi
      (by omega) (by omega) (by omega) (by omega)).2.trans hxl
  let l : PrimeModularGates.Word width := ⟨(runCompiled slope wires).value, by
    rw [runCompiled_value]
    simpa only [readOutputs,List.length_map] using hlen⟩
  have hl : readOutputs (eval slope.gates wires) slope.outputs = l.val :=
    (runCompiled_value slope wires).symm
  have hlr : PrimeModularGates.wordNat l < N :=
    compileTangentSlope_reduced f t select N xs ys a4 ones mi wires x A hf ht hx ha hm
      (NeZero.pos N) hc hxr har
  have hsl : PrimeModularGates.wordValueMod N l = W.slope
      (PrimeModularGates.wordValueMod N x) (PrimeModularGates.wordValueMod N x)
      (PrimeModularGates.wordValueMod N y) (PrimeModularGates.wordValueMod N y) :=
    compileTangentSlope_affine_slope W hW f t select xs ys a4 ones mi wires x y A
      hf ht hx hy ha ho hm hc hxr hyr har hcoeff hsel hY
  have hp := compileAffineCoordinates_point_add_nonvertical W hW (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xs slope.gates.length) (shiftRefs xs slope.gates.length)
    (shiftRefs ys slope.gates.length) (shiftRefs mi slope.gates.length) (eval slope.gates wires)
    l x x y (PrimeModularGates.wordValueMod N y)
    (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht) hl
    (by rw [read_shiftRefs]; exact hx) (by rw [read_shiftRefs]; exact hx)
    (by rw [read_shiftRefs]; exact hy) (by rw [read_shiftRefs]; exact hm)
    hc hlr hxr hxr hyr hA hA (fun h => hY h.2) hsl
  simpa only [compileDoublePoint,eval_append,slope] using hp


theorem compileDoublePoint_lengths (f t select N : ℕ) (xs ys a4 ones mi : List ℕ)
    (hy : ys.length = xs.length) (ha : a4.length = xs.length)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length) :
    (compileDoublePoint f t select N xs ys a4 ones mi).gates.length =
      (58*xs.length*xs.length+3*xs.length)*Nat.size (N-2)+116*xs.length*xs.length+155*xs.length+4 ∧
      ∀ r, ((compileDoublePoint f t select N xs ys a4 ones mi).outputs r).length = xs.length := by
  let slope := compileTangentSlope f t select N xs ys a4 ones mi
  let coords := compileAffineCoordinates (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xs slope.gates.length) (shiftRefs xs slope.gates.length)
    (shiftRefs ys slope.gates.length) (shiftRefs mi slope.gates.length)
  have hs := compileTangentSlope_lengths f t select N xs ys a4 ones mi hy ha ho hm
  have hsl : slope.outputs.length = xs.length := hs.2
  have hc := compileAffineCoordinates_lengths (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xs slope.gates.length) (shiftRefs xs slope.gates.length)
    (shiftRefs ys slope.gates.length) (shiftRefs mi slope.gates.length)
    (by simp only [shiftRefs_length,hsl]) (by simp only [shiftRefs_length,hsl])
    (by simp only [shiftRefs_length,hy,hsl]) (by simp only [shiftRefs_length,hm,hsl])
  have hg : (slope.gates ++ coords.gates).length =
      (58*xs.length*xs.length+3*xs.length)*Nat.size (N-2)+116*xs.length*xs.length+155*xs.length+4 := by
    rw [List.length_append,hs.1,hc.1,hsl]
    ring
  have hout : ∀ r, (coords.outputs r).length = xs.length := fun r => (hc.2 r).trans hsl
  simpa only [compileDoublePoint,slope,coords] using And.intro hg hout

theorem compileDoublePoint_steps_le (f t select N : ℕ) (xs ys a4 ones mi : List ℕ) (wires : List Bool)
    (hy : ys.length = xs.length) (ha : a4.length = xs.length)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length) :
    let w := xs.length
    let g := (58*w*w+3*w)*Nat.size (N-2)+116*w*w+155*w+4
    (runCompiled (flattenRows (compileDoublePoint f t select N xs ys a4 ones mi)) wires).steps ≤
      2+g*(2*wires.length+2*g+5)+(2*w)*(wires.length+g+3) := by
  have h := runCompiled_steps_le (flattenRows (compileDoublePoint f t select N xs ys a4 ones mi)) wires
  rw [flattenRows_outputs_length _ _ (compileDoublePoint_lengths f t select N xs ys a4 ones mi hy ha ho hm).2] at h
  simpa only [flattenRows,(compileDoublePoint_lengths f t select N xs ys a4 ones mi hy ha ho hm).1] using h

theorem compileDoublePoint_valid (f t select N n : ℕ) (xs ys a4 ones mi : List ℕ)
    (hy : ys.length = xs.length) (ha : a4.length = xs.length)
    (ho : ones.length = xs.length) (hm : mi.length = xs.length)
    (hf : f < n) (ht : t < n) (hsel : select < n)
    (hxs : ∀ i ∈ xs, i < n) (hys : ∀ i ∈ ys, i < n)
    (ha4 : ∀ i ∈ a4, i < n) (hones : ∀ i ∈ ones, i < n) (hmi : ∀ i ∈ mi, i < n) :
    WellFormed n (compileDoublePoint f t select N xs ys a4 ones mi).gates ∧
      ∀ r, ∀ i ∈ (compileDoublePoint f t select N xs ys a4 ones mi).outputs r,
        i < n+(compileDoublePoint f t select N xs ys a4 ones mi).gates.length := by
  generalize hsEq : compileTangentSlope f t select N xs ys a4 ones mi = slope
  generalize hcEq : compileAffineCoordinates (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xs slope.gates.length) (shiftRefs xs slope.gates.length)
    (shiftRefs ys slope.gates.length) (shiftRefs mi slope.gates.length) = coords
  have hs := compileTangentSlope_valid f t select N n xs ys a4 ones mi
    hy ha ho hm hf ht hsel hxs hys ha4 hones hmi
  rw [hsEq] at hs
  have hsl := (compileTangentSlope_lengths f t select N xs ys a4 ones mi hy ha ho hm).2
  rw [hsEq] at hsl
  have hc := compileAffineCoordinates_valid (f+slope.gates.length) (t+slope.gates.length) (n+slope.gates.length)
    slope.outputs (shiftRefs xs slope.gates.length) (shiftRefs xs slope.gates.length)
    (shiftRefs ys slope.gates.length) (shiftRefs mi slope.gates.length)
    (by simp only [shiftRefs_length,hsl]) (by simp only [shiftRefs_length,hsl])
    (by simp only [shiftRefs_length,hy,hsl]) (by simp only [shiftRefs_length,hm,hsl])
    (by omega) (by omega) hs.2 (shiftRefs_valid _ n _ hxs) (shiftRefs_valid _ n _ hxs)
    (shiftRefs_valid _ n _ hys) (shiftRefs_valid _ n _ hmi)
  rw [hcEq] at hc
  have hv := (wellFormed_append slope.gates coords.gates n).mpr ⟨hs.1,hc.1⟩
  have hout : ∀ r, ∀ i ∈ coords.outputs r, i < n+(slope.gates ++ coords.gates).length := by
    simpa only [List.length_append,Nat.add_assoc] using hc.2
  simpa only [compileDoublePoint,hsEq,hcEq] using And.intro hv hout


theorem compileDoublePoint_reduced {width N : ℕ}
    (f t select : ℕ) (xs ys a4 ones mi : List ℕ) (wires : List Bool)
    (x y A : PrimeModularGates.Word width)
    (hf : wires.getD f false = false) (ht : wires.getD t false = true)
    (hx : readOutputs wires xs = x.val) (hy : readOutputs wires ys = y.val)
    (ha : readOutputs wires a4 = A.val)
    (ho : readOutputs wires ones = (PrimeModularGates.ofNatWord width 1).val)
    (hm : readOutputs wires mi = (PrimeModularGates.ofNatWord width N).val)
    (hN : 0 < N) (hc : 2*N ≤ 2^width) (hxr : PrimeModularGates.wordNat x < N)
    (hyr : PrimeModularGates.wordNat y < N) (har : PrimeModularGates.wordNat A < N) (r : Fin 2) :
    PrimeModularGates.decode (readOutputs
      (eval (compileDoublePoint f t select N xs ys a4 ones mi).gates wires)
      ((compileDoublePoint f t select N xs ys a4 ones mi).outputs r)) < N := by
  let slope := compileTangentSlope f t select N xs ys a4 ones mi
  have hxl : xs.length = width := by simpa only [readOutputs,List.length_map,x.property] using congrArg List.length hx
  have hyl : ys.length = width := by simpa only [readOutputs,List.length_map,y.property] using congrArg List.length hy
  have hal : a4.length = width := by simpa only [readOutputs,List.length_map,A.property] using congrArg List.length ha
  have hol : ones.length = width := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width 1).property] using congrArg List.length ho
  have hml : mi.length = width := by
    simpa only [readOutputs,List.length_map,(PrimeModularGates.ofNatWord width N).property] using congrArg List.length hm
  have hlen : slope.outputs.length = width :=
    (compileTangentSlope_lengths f t select N xs ys a4 ones mi
      (by omega) (by omega) (by omega) (by omega)).2.trans hxl
  let l : PrimeModularGates.Word width := ⟨(runCompiled slope wires).value, by
    rw [runCompiled_value]
    simpa only [readOutputs,List.length_map] using hlen⟩
  have hl : readOutputs (eval slope.gates wires) slope.outputs = l.val :=
    (runCompiled_value slope wires).symm
  have hlr : PrimeModularGates.wordNat l < N :=
    compileTangentSlope_reduced f t select N xs ys a4 ones mi wires x A hf ht hx ha hm
      hN hc hxr har
  have hp := compileAffineCoordinates_reduced (f+slope.gates.length) (t+slope.gates.length)
    slope.outputs (shiftRefs xs slope.gates.length) (shiftRefs xs slope.gates.length)
    (shiftRefs ys slope.gates.length) (shiftRefs mi slope.gates.length) (eval slope.gates wires)
    l x x y (by rw [eval_getD_old]; exact hf) (by rw [eval_getD_old]; exact ht) hl
    (by rw [read_shiftRefs]; exact hx) (by rw [read_shiftRefs]; exact hx)
    (by rw [read_shiftRefs]; exact hy) (by rw [read_shiftRefs]; exact hm)
    hN hc hlr hxr hxr hyr r
  simpa only [compileDoublePoint,eval_append,slope] using hp

end TensorBoundaryBounds.BooleanNetlist
