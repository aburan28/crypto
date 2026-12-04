import MachineRuntimeMachine
import MachinePointBinarySemantics

/-! Supplied-program runtime contracts. Construction and full ECDLP recovery are excluded. -/
namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds TensorBoundaryBounds.BooleanNetlist
open WeierstrassCurve WeierstrassCurve.Affine

theorem runtimePointMachine_bytes {width : ℕ} (N : ℕ) (a b : Bool)
    (words : Fin 7 → TensorBoundaryBounds.PrimeModularGates.Word width) :
    let p := canonicalPointAddition N width
    let addressWidth := Nat.size (7*width+4+p.gates.length)
    some (runtimeCircuitMachine.exec (initStacks
      (runtimeProgramInput addressWidth (flattenRows p) (pointInput a b words))) 0) =
      (runPointBinaryWords N a b words).value := by
  dsimp only
  have hv := canonicalPointAddition_valid N width
  have hf := flattenRows_reference_fit (canonicalPointAddition N width) (7*width+4) hv.1 hv.2
  rw [runtimeCircuitMachine_exec (Nat.size (7*width+4+(canonicalPointAddition N width).gates.length))
    (flattenRows (canonicalPointAddition N width)) (pointInput a b words) hf.1 hf.2]
  simp only [initStacks,update_self,runPointBinaryWords_value,flattenRows_value]

theorem runtimePointMachine_point_add {width N : ℕ} [Fact N.Prime] [NeZero N]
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
      runtimeCircuitMachine.exec (initStacks
        (runtimeProgramInput (Nat.size (7*width+4+(canonicalPointAddition N width).gates.length))
          (flattenRows (canonicalPointAddition N width)) (pointInput a b words))) 0 =
        finite :: (X.val ++ Y.val) ∧
      if finite = true then
        ∃ hOut : W.Nonsingular (PrimeModularGates.wordValueMod N X) (PrimeModularGates.wordValueMod N Y),
          Point.some _ _ hOut = P+Q
      else P+Q = 0 := by
  obtain ⟨finite,X,Y,hbytes,hpoint⟩ := runPointBinaryWords_point_add W hW a b words
    hone hmod hc hr hcoeff hA hB
  refine ⟨finite,X,Y,?_,hpoint⟩
  have h := runtimePointMachine_bytes N a b words
  dsimp only at h
  rw [hbytes] at h
  exact Option.some.inj h

def runtimePointBudget (N width : ℕ) : ℕ :=
  let p := flattenRows (canonicalPointAddition N width)
  let a := Nat.size (7*width+4+p.gates.length)
  21*(2*(a+p.gates.length+p.outputs.length+(2*a+2)*p.gates.length+
    a*p.outputs.length+(7*width+4))+6)^2

theorem runtimePointMachine_cost_uniform {width : ℕ} (N : ℕ) (a b : Bool)
    (words : Fin 7 → PrimeModularGates.Word width) :
    runtimeCircuitMachine.cost (initStacks
      (runtimeProgramInput (Nat.size (7*width+4+(canonicalPointAddition N width).gates.length))
        (flattenRows (canonicalPointAddition N width)) (pointInput a b words)))+1 ≤
      runtimePointBudget N width := by
  have hv := canonicalPointAddition_valid N width
  have hf := flattenRows_reference_fit (canonicalPointAddition N width) (7*width+4) hv.1 hv.2
  have hc := runtimeCircuitMachine_cost (Nat.size (7*width+4+(canonicalPointAddition N width).gates.length))
    (flattenRows (canonicalPointAddition N width)) (pointInput a b words) hf.1 hf.2
  have hflat : (flattenRows (canonicalPointAddition N width)).gates =
      (canonicalPointAddition N width).gates := rfl
  simpa only [runtimePointBudget,runtimeProgramInput_length,pointInput_length,hflat] using hc

end Factoring.Aux.SProg
