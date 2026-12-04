import MachineRuntimeCompiled
import MachineRuntimeInputLoader

/-! Fixed runtime components. See FLAT_RUNTIME_PROOF_MAP_20261203.md for
input domain, cost conventions, dependencies, and verification status. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def runtimeFlatExecutor : SProg := .seq runtimeInputLoader runtimeCompiled

theorem runtimeFlatExecutor_spec (a : ℕ) (p : CompiledWord) (wires : List Bool)
    (hg : ∀ g ∈ p.gates, g.left < 2^a ∧ g.right < 2^a)
    (ho : ∀ i ∈ p.outputs, i < 2^a) :
    let input := [List.replicate a false,List.replicate p.gates.length false,
      List.replicate p.outputs.length false,p.gates.flatMap (encodeGateBits a),
      p.outputs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode a),wires].flatMap ECDLP.L61.block
    runtimeFlatExecutor.exec (initStacks input) 6 = (runCompiled p wires).value ∧
    runtimeFlatExecutor.cost (initStacks input) ≤ 64*input.length+44+
      (p.gates.length*((12*a+24)*(wires.length+p.gates.length)+
        8*(2*a+2)*p.gates.length+42*a+56)+
      p.outputs.length*((6*a+12)*(wires.length+p.gates.length)+
        8*a*p.outputs.length+11*a+18)+4*(a*p.outputs.length)+2*p.outputs.length+5) := by
  intro input
  obtain ⟨le,lc⟩ := runtimeInputLoader_spec (List.replicate a false)
    (List.replicate p.gates.length false) (List.replicate p.outputs.length false)
    (p.gates.flatMap (encodeGateBits a))
    (p.outputs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode a)) wires
  let s : Stacks := update (update (update (update (update (update (fun _ => [])
    11 (List.replicate a false)) 15 (List.replicate p.gates.length false))
    17 (List.replicate p.outputs.length false)) 14 (p.gates.flatMap (encodeGateBits a)))
    18 (p.outputs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode a))) 0 wires
  have ls : runtimeInputLoader.exec (initStacks input) = s := le
  have hz : ∀ i ∈ [1,2,3,4,5,6,7,8,9,12,16], s i = [] := by
    intro i hi
    norm_num at hi
    rcases hi with rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl|rfl <;> simp [s]
  obtain ⟨ce,cc⟩ := runtimeCompiled_spec s p (by simp [s]) (by simp [s])
    (by simp [s]) (by simp [s]) (by simpa [s] using hg) (by simpa [s] using ho) hz
  constructor
  · rw [runtimeFlatExecutor,exec_seq,ls,ce,update_self]
    simp [s]
  · rw [runtimeFlatExecutor,cost_seq,ls]
    have cc' : runtimeCompiled.cost s ≤
        p.gates.length*((12*a+24)*(wires.length+p.gates.length)+
          8*(2*a+2)*p.gates.length+42*a+56)+
        p.outputs.length*((6*a+12)*(wires.length+p.gates.length)+
          8*a*p.outputs.length+11*a+18)+4*(a*p.outputs.length)+2*p.outputs.length+5 := by
      simpa only [s,update_self,update_of_ne (show (11:ℕ) ≠ 0 by decide),
        update_of_ne (show (11:ℕ) ≠ 18 by decide),update_of_ne (show (11:ℕ) ≠ 14 by decide),
        update_of_ne (show (11:ℕ) ≠ 17 by decide),update_of_ne (show (11:ℕ) ≠ 15 by decide),
        List.length_replicate] using cc
    exact Nat.add_le_add lc cc'

theorem runtimeFlatExecutor_wf : runtimeFlatExecutor.WF = true := by decide

theorem runtimeFlatExecutor_stacks : runtimeFlatExecutor.StacksBelow 25 = true := by decide

end Factoring.Aux.SProg
