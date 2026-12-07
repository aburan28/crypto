import MachineRuntimeFlatExecutor

/-! Supplied-program runtime contracts. Construction and full ECDLP recovery are excluded. -/
namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds TensorBoundaryBounds.BooleanNetlist
open WeierstrassCurve WeierstrassCurve.Affine

def runtimeProgramInput (a : ℕ) (p : CompiledWord) (wires : List Bool) : List Bool :=
  [List.replicate a false,List.replicate p.gates.length false,
    List.replicate p.outputs.length false,p.gates.flatMap (encodeGateBits a),
    p.outputs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode a),wires].flatMap ECDLP.L61.block

theorem runtimeProgramInput_length (a : ℕ) (p : CompiledWord) (wires : List Bool) :
    (runtimeProgramInput a p wires).length =
      2*(a+p.gates.length+p.outputs.length+(2*a+2)*p.gates.length+a*p.outputs.length+wires.length)+6 := by
  simp only [runtimeProgramInput,List.flatMap_cons,List.flatMap_nil,List.length_append,
    ECDLP.L61.block_length,List.length_replicate,encodedFlat_length,encodedRefs_length,List.length_nil]
  ring

theorem runtimeFlatExecutor_state (a : ℕ) (p : CompiledWord) (wires : List Bool)
    (hg : ∀ g ∈ p.gates, g.left < 2^a ∧ g.right < 2^a)
    (ho : ∀ i ∈ p.outputs, i < 2^a) :
    runtimeFlatExecutor.exec (initStacks (runtimeProgramInput a p wires)) =
      update (update (update (fun _ => []) 11 (List.replicate a false))
        0 (eval p.gates wires)) 6 (runCompiled p wires).value := by
  obtain ⟨le,lc⟩ := runtimeInputLoader_spec (List.replicate a false)
    (List.replicate p.gates.length false) (List.replicate p.outputs.length false)
    (p.gates.flatMap (encodeGateBits a))
    (p.outputs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode a)) wires
  let s : Stacks := update (update (update (update (update (update (fun _ => [])
    11 (List.replicate a false)) 15 (List.replicate p.gates.length false))
    17 (List.replicate p.outputs.length false)) 14 (p.gates.flatMap (encodeGateBits a)))
    18 (p.outputs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode a))) 0 wires
  have ls : runtimeInputLoader.exec (initStacks (runtimeProgramInput a p wires)) = s := le
  have hz : ∀ i ∈ [1,2,3,4,5,6,7,8,9,12,16], s i = [] := by
    intro i hi
    norm_num at hi
    rcases hi with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;> simp [s]
  have ce := (runtimeCompiled_spec s p (by simp [s]) (by simp [s])
    (by simp [s]) (by simp [s]) (by simpa [s] using hg) (by simpa [s] using ho) hz).1
  rw [runtimeFlatExecutor,exec_seq,ls,ce]
  funext j
  by_cases h6 : j = 6
  · subst j; simp [s]
  by_cases h0 : j = 0
  · subst j; simp [s]
  by_cases h17 : j = 17
  · subst j; simp [s]
  by_cases h18 : j = 18
  · subst j; simp [s]
  by_cases h14 : j = 14
  · subst j; simp [s]
  by_cases h15 : j = 15
  · subst j; simp [s]
  simp [s, update_apply, h6, h0, h17, h18, h14, h15]

def cleanRuntimeResult : SProg := .seq (clear 0) (.seq (clear 11) (transfer 6 20 0))

theorem cleanRuntimeResult_exec (width wires out : List Bool) :
    cleanRuntimeResult.exec (update (update (update (fun _ => []) 11 width) 0 wires) 6 out) =
      initStacks out := by
  rw [cleanRuntimeResult,exec_seq,exec_clear,exec_seq,exec_clear,
    transfer_exec (by decide) (by decide) (by decide) _ (by simp)]
  funext j
  by_cases h0 : j = 0 <;> by_cases h6 : j = 6 <;>
    by_cases h11 : j = 11 <;> simp_all [initStacks,update_apply]

theorem cleanRuntimeResult_cost (width wires out : List Bool) :
    cleanRuntimeResult.cost (update (update (update (fun _ => []) 11 width) 0 wires) 6 out) =
      wires.length+width.length+4*out.length+4 := by
  rw [cleanRuntimeResult,cost_seq,cost_clear,exec_clear,cost_seq,cost_clear,exec_clear,
    transfer_cost (by decide) (by decide) _ (by simp)]
  simp
  omega

def runtimeCircuitMachine : SProg := .seq runtimeFlatExecutor cleanRuntimeResult

theorem runtimeCircuitMachine_exec (a : ℕ) (p : CompiledWord) (wires : List Bool)
    (hg : ∀ g ∈ p.gates, g.left < 2^a ∧ g.right < 2^a)
    (ho : ∀ i ∈ p.outputs, i < 2^a) :
    runtimeCircuitMachine.exec (initStacks (runtimeProgramInput a p wires)) =
      initStacks (runCompiled p wires).value := by
  rw [runtimeCircuitMachine,exec_seq,runtimeFlatExecutor_state a p wires hg ho,cleanRuntimeResult_exec]

theorem runtimeCircuitMachine_wf : runtimeCircuitMachine.WF = true := by decide

theorem runtimeCircuitMachine_stacks : runtimeCircuitMachine.StacksBelow 25 = true := by decide

theorem runtimeBudget_quadratic (a n m w : ℕ) :
    let R := 2*(a+n+m+(2*a+2)*n+a*m+w)+6
    64*R+44+(n*((12*a+24)*(w+n)+8*(2*a+2)*n+42*a+56)+
      m*((6*a+12)*(w+n)+8*a*m+11*a+18)+4*(a*m)+2*m+5) ≤ 20*R^2 := by
  intro R
  let B := 64*R+44+(n*((12*a+24)*(w+n)+8*(2*a+2)*n+42*a+56)+
      m*((6*a+12)*(w+n)+8*a*m+11*a+18)+4*(a*m)+2*m+5)
  let D := 320*a^2*n^2 +
      320*a^2*n*m +
      320*a^2*n +
      80*a^2*m^2 +
      160*a^2*m +
      80*a^2 +
      932*a*n^2 +
      794*a*n*m +
      308*a*n*w +
      1142*a*n +
      152*a*m^2 +
      154*a*m*w +
      497*a*m +
      160*a*w +
      352*a +
      680*n^2 +
      468*n*m +
      456*n*w +
      1000*n +
      80*m^2 +
      148*m*w +
      332*m +
      80*w^2 +
      352*w +
      287
  change B ≤ 20*R^2
  calc
    B ≤ B+D := Nat.le_add_right _ _
    _ = 20*R^2 := by dsimp [B,D,R]; ring

theorem runtimeFlatExecutor_quadratic (a : ℕ) (p : CompiledWord) (wires : List Bool)
    (hg : ∀ g ∈ p.gates, g.left < 2^a ∧ g.right < 2^a)
    (ho : ∀ i ∈ p.outputs, i < 2^a) :
    runtimeFlatExecutor.cost (initStacks (runtimeProgramInput a p wires)) ≤
      20*(runtimeProgramInput a p wires).length^2 := by
  have hc := (runtimeFlatExecutor_spec a p wires hg ho).2
  change runtimeFlatExecutor.cost (initStacks (runtimeProgramInput a p wires)) ≤ _ at hc
  have hb := runtimeBudget_quadratic a p.gates.length p.outputs.length wires.length
  rw [←runtimeProgramInput_length a p wires] at hb
  exact hc.trans hb

theorem runtimeCircuitMachine_cost (a : ℕ) (p : CompiledWord) (wires : List Bool)
    (hg : ∀ g ∈ p.gates, g.left < 2^a ∧ g.right < 2^a)
    (ho : ∀ i ∈ p.outputs, i < 2^a) :
    runtimeCircuitMachine.cost (initStacks (runtimeProgramInput a p wires))+1 ≤
      21*(runtimeProgramInput a p wires).length^2 := by
  have hc := runtimeFlatExecutor_quadratic a p wires hg ho
  have hlen := runtimeProgramInput_length a p wires
  have hR : 6 ≤ (runtimeProgramInput a p wires).length := by omega
  have hcleanup : wires.length+p.gates.length+a+4*p.outputs.length+5 ≤
      2*(runtimeProgramInput a p wires).length := by omega
  rw [runtimeCircuitMachine,cost_seq,runtimeFlatExecutor_state a p wires hg ho,cleanRuntimeResult_cost]
  simp only [List.length_replicate,eval_length,runCompiled_value,readOutputs,List.length_map]
  nlinarith

def runtimeCircuitMachine_outputs (a : ℕ) (p : CompiledWord) (wires : List Bool)
    (hg : ∀ g ∈ p.gates, g.left < 2^a ∧ g.right < 2^a)
    (ho : ∀ i ∈ p.outputs, i < 2^a) :=
  outputsInTime_mono
    (outputsInTime runtimeCircuitMachine 25 (by decide) runtimeCircuitMachine_wf
      runtimeCircuitMachine_stacks (runtimeProgramInput a p wires) (runCompiled p wires).value
      (runtimeCircuitMachine_exec a p wires hg ho))
    (runtimeCircuitMachine_cost a p wires hg ho)

end Factoring.Aux.SProg
