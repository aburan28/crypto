import MachinePointInput

/-! Prepared binary point execution contracts. Source-word acquisition, constant
generation, compilation, encoding/templates and physical allocation remain excluded. -/

namespace TensorBoundaryBounds.BooleanNetlist

open WeierstrassCurve WeierstrassCurve.Affine

theorem runPointBinaryWords_point_add {width N : ℕ} [Fact N.Prime] [NeZero N]
    (W : WeierstrassCurve.Affine (ZMod N)) (hW : W.a₁ = 0 ∧ W.a₂ = 0 ∧ W.a₃ = 0)
    (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width)
    (hone : words 5 = PrimeModularGates.ofNatWord width 1)
    (hmod : words 6 = PrimeModularGates.ofNatWord width N)
    (hc : 2*N ≤ 2^width)
    (hr : ∀ i : Fin 7, i.val < 5 → PrimeModularGates.wordNat (words i) < N)
    (hcoeff : PrimeModularGates.wordValueMod N (words 4) = W.a₄)
    (hA : a = true → W.Nonsingular (PrimeModularGates.wordValueMod N (words 0))
      (PrimeModularGates.wordValueMod N (words 2)))
    (hB : b = true → W.Nonsingular (PrimeModularGates.wordValueMod N (words 1))
      (PrimeModularGates.wordValueMod N (words 3))) :
    let P : W.Point := if h : a = true then Point.some _ _ (hA h) else 0
    let Q : W.Point := if h : b = true then Point.some _ _ (hB h) else 0
    ∃ (finite : Bool) (X Y : PrimeModularGates.Word width),
      (runPointBinaryWords N a b words).value = some (finite :: (X.val ++ Y.val)) ∧
      if finite = true then
        ∃ hOut : W.Nonsingular (PrimeModularGates.wordValueMod N X) (PrimeModularGates.wordValueMod N Y),
          Point.some _ _ hOut = P+Q
      else P+Q = 0 := by
  dsimp only
  let wires := pointInput a b words
  have flags := pointInput_flags a b words
  have reads := pointInput_read a b words
  have hOne : readOutputs wires (pointWordRefs width 5) = (PrimeModularGates.ofNatWord width 1).val := by
    rw [reads,hone]
  have hMod : readOutputs wires (pointWordRefs width 6) = (PrimeModularGates.ofNatWord width N).val := by
    rw [reads,hmod]
  have hAp : wires.getD 2 false = true → W.Nonsingular (PrimeModularGates.wordValueMod N (words 0))
      (PrimeModularGates.wordValueMod N (words 2)) := by simpa only [wires,flags.2.2.1] using hA
  have hBp : wires.getD 3 false = true → W.Nonsingular (PrimeModularGates.wordValueMod N (words 1))
      (PrimeModularGates.wordValueMod N (words 3)) := by simpa only [wires,flags.2.2.2] using hB
  have hs := compilePointAddition_point_add W hW 0 1 2 3
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6) wires
    (words 0) (words 1) (words 2) (words 3) (words 4)
    flags.1 flags.2.1 (reads 0) (reads 1) (reads 2) (reads 3) (reads 4) hOne hMod hc
    (hr 0 (by decide)) (hr 1 (by decide)) (hr 2 (by decide)) (hr 3 (by decide))
    (hr 4 (by decide)) hcoeff hAp hBp
  have hf := compilePointAddition_finite_value 0 1 2 3
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6) wires
    (words 0) (words 1) (words 2) (words 3) flags.1 flags.2.1
    (reads 0) (reads 1) (reads 2) (reads 3) hMod hc
    (hr 0 (by decide)) (hr 1 (by decide)) (hr 2 (by decide)) (hr 3 (by decide))
  have hl := compilePointAddition_lengths 0 1 2 3 N
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6)
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
  have hout := runPointBinaryWords_value N a b words
  simp only [canonicalPointAddition] at hout
  dsimp only at hs
  generalize hp : compilePointAddition 0 1 2 3 N
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6) = p at hs hf hl hout
  simp only [wires,flags.2.2.1,flags.2.2.2] at hs hf
  let finite := (a || b) && !(a && b &&
    decide (PrimeModularGates.wordValueMod N (words 0) = PrimeModularGates.wordValueMod N (words 1)) &&
    decide (PrimeModularGates.wordValueMod N (words 2) + PrimeModularGates.wordValueMod N (words 3) = 0))
  let X : PrimeModularGates.Word width := ⟨readOutputs (eval p.gates wires) (p.outputs 1),by
    simpa only [readOutputs,List.length_map,pointWordRefs_length] using hl.2.2.1⟩
  let Y : PrimeModularGates.Word width := ⟨readOutputs (eval p.gates wires) (p.outputs 2),by
    simpa only [readOutputs,List.length_map,pointWordRefs_length] using hl.2.2.2⟩
  refine ⟨finite,X,Y,?_,?_⟩
  · rw [hout]
    simp only [List.ofFn_succ,List.ofFn_zero,List.flatten_cons,List.flatten_nil,List.append_nil]
    change some (readOutputs (eval p.gates wires) (p.outputs 0) ++ (X.val ++ Y.val)) = _
    rw [hf]
    rfl
  · rw [hf] at hs
    simpa only [List.cons.injEq,and_true,finite,X,Y,wires,PrimeModularGates.wordValueMod,PrimeModularGates.wordNat] using hs

end TensorBoundaryBounds.BooleanNetlist
