import MachinePointBinarySemantics

/-! Counted query components over materialized input words and bits.
Input acquisition, table construction, uniform program construction, physical allocation
and complete collector execution remain outside these contracts. -/

namespace TensorBoundaryBounds.BooleanNetlist

open WeierstrassCurve WeierstrassCurve.Affine
open scoped BigOperators

theorem runPointBinaryWords_reduced {width N : ℕ}
    (a b : Bool) (words : Fin 7 → PrimeModularGates.Word width)
    (hone : words 5 = PrimeModularGates.ofNatWord width 1)
    (hmod : words 6 = PrimeModularGates.ofNatWord width N)
    (hN : 0 < N) (hc : 2*N ≤ 2^width)
    (hr : ∀ i : Fin 7, i.val < 5 → PrimeModularGates.wordNat (words i) < N)
    (finite : Bool) (X Y : PrimeModularGates.Word width)
    (hout : (runPointBinaryWords N a b words).value = some (finite :: (X.val ++ Y.val))) :
    PrimeModularGates.wordNat X < N ∧ PrimeModularGates.wordNat Y < N := by
  let wires := pointInput a b words
  have flags := pointInput_flags a b words
  have reads := pointInput_read a b words
  have hOne : readOutputs wires (pointWordRefs width 5) = (PrimeModularGates.ofNatWord width 1).val := by rw [reads,hone]
  have hMod : readOutputs wires (pointWordRefs width 6) = (PrimeModularGates.ofNatWord width N).val := by rw [reads,hmod]
  have hred := compilePointAddition_reduced 0 1 2 3
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6) wires
    (words 0) (words 1) (words 2) (words 3) (words 4)
    flags.1 flags.2.1 (reads 0) (reads 1) (reads 2) (reads 3) (reads 4) hOne hMod hN hc
    (hr 0 (by decide)) (hr 1 (by decide)) (hr 2 (by decide)) (hr 3 (by decide)) (hr 4 (by decide))
  have hl := compilePointAddition_lengths 0 1 2 3 N
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6)
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
  have hv := runPointBinaryWords_value N a b words
  simp only [canonicalPointAddition] at hv
  generalize hp : compilePointAddition 0 1 2 3 N
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2) (pointWordRefs width 3)
    (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6) = p at hred hl hv
  rw [hv] at hout
  have he := Option.some.inj hout
  simp only [List.ofFn_succ,List.ofFn_zero,List.flatten_cons,List.flatten_nil,List.append_nil] at he
  have he' : readOutputs (eval p.gates wires) (p.outputs 0) ++
      (readOutputs (eval p.gates wires) (p.outputs 1) ++ readOutputs (eval p.gates wires) (p.outputs 2)) =
      [finite] ++ (X.val ++ Y.val) := he
  have hflag : (readOutputs (eval p.gates wires) (p.outputs 0)).length = [finite].length := by
    simpa only [readOutputs,List.length_map,List.length_singleton] using hl.2.1
  have htail := (List.append_inj he' hflag).2
  have hwidth : (readOutputs (eval p.gates wires) (p.outputs 1)).length = X.val.length := by
    simpa only [readOutputs,List.length_map,pointWordRefs_length,X.property] using hl.2.2.1
  obtain ⟨hx,hy⟩ := List.append_inj htail hwidth
  rw [hx,hy] at hred
  exact hred

theorem runPointBinaryWords_closed_point_add {width N : ℕ} [Fact N.Prime] [NeZero N]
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
      PrimeModularGates.wordNat X < N ∧ PrimeModularGates.wordNat Y < N ∧
      if finite = true then
        ∃ hOut : W.Nonsingular (PrimeModularGates.wordValueMod N X) (PrimeModularGates.wordValueMod N Y),
          Point.some _ _ hOut = P+Q
      else P+Q = 0 := by
  dsimp only
  obtain ⟨finite,X,Y,hout,hs⟩ := runPointBinaryWords_point_add W hW a b words hone hmod hc hr hcoeff hA hB
  have hred := runPointBinaryWords_reduced a b words hone hmod
    (Fact.out : N.Prime).pos hc hr finite X Y hout
  exact ⟨finite,X,Y,hout,hred.1,hred.2,hs⟩

end TensorBoundaryBounds.BooleanNetlist
