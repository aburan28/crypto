import MachineRuntimePoint

/-! Supplied-program runtime contracts. Construction and full ECDLP recovery are excluded. -/
namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds TensorBoundaryBounds.BooleanNetlist
open WeierstrassCurve WeierstrassCurve.Affine

theorem canonicalPointCounts (N width : ℕ) :
    (canonicalPointAddition N width).gates.length =
      2*(58*width*width+3*width)*Nat.size (N-2)+203*width*width+360*width+23 ∧
    (flattenRows (canonicalPointAddition N width)).outputs.length = 1+2*width := by
  have h := compilePointAddition_lengths 0 1 2 3 N
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2)
    (pointWordRefs width 3) (pointWordRefs width 4) (pointWordRefs width 5) (pointWordRefs width 6)
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
    (by simp only [pointWordRefs_length]) (by simp only [pointWordRefs_length])
  simp only [canonicalPointAddition]
  generalize hp : compilePointAddition 0 1 2 3 N
    (pointWordRefs width 0) (pointWordRefs width 1) (pointWordRefs width 2)
    (pointWordRefs width 3) (pointWordRefs width 4) (pointWordRefs width 5)
    (pointWordRefs width 6) = p at h ⊢
  constructor
  · simpa only [pointWordRefs_length] using h.1
  · simp only [flattenRows, List.ofFn_succ, List.ofFn_zero, List.flatten_cons,
      List.flatten_nil, List.length_append, List.length_nil]
    change (p.outputs 0).length + ((p.outputs 1).length + ((p.outputs 2).length + 0)) = 1+2*width
    simp only [h.2.1, h.2.2.1, h.2.2.2, pointWordRefs_length]
    omega

def explicitPointRuntimeBudget (N width : ℕ) : ℕ :=
  let g := 2*(58*width*width+3*width)*Nat.size (N-2)+203*width*width+360*width+23
  let m := 1+2*width
  let a := Nat.size (7*width+4+g)
  21*(2*(a+g+m+(2*a+2)*g+a*m+(7*width+4))+6)^2

theorem runtimePointBudget_explicit (N width : ℕ) :
    runtimePointBudget N width = explicitPointRuntimeBudget N width := by
  have h := canonicalPointCounts N width
  have hg : (flattenRows (canonicalPointAddition N width)).gates =
    (canonicalPointAddition N width).gates := rfl
  simp only [runtimePointBudget, explicitPointRuntimeBudget, hg, h.1, h.2]

theorem runtimePointMachine_cost_explicit {width : ℕ} (N : ℕ) (a b : Bool)
    (words : Fin 7 → PrimeModularGates.Word width) :
    runtimeCircuitMachine.cost (initStacks
      (runtimeProgramInput (Nat.size (7*width+4+(canonicalPointAddition N width).gates.length))
        (flattenRows (canonicalPointAddition N width)) (pointInput a b words)))+1 ≤
      explicitPointRuntimeBudget N width := by
  rw [← runtimePointBudget_explicit]
  exact runtimePointMachine_cost_uniform N a b words

end Factoring.Aux.SProg
