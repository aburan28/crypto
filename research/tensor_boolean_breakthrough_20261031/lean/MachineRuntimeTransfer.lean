import MachineRuntimeBlock

/-! Fixed runtime components. See FLAT_RUNTIME_PROOF_MAP_20261203.md for
input domain, cost conventions, dependencies, and verification status. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def transfer (src tmp dst : ℕ) : SProg := .seq (move src tmp) (move tmp dst)

theorem transfer_exec {src tmp dst : ℕ} (hst : src ≠ tmp) (hsd : src ≠ dst)
    (htd : tmp ≠ dst) (s : Stacks) (ht : s tmp = []) :
    (transfer src tmp dst).exec s = update (update s src []) dst (s src ++ s dst) := by
  rw [transfer,exec_seq,exec_move hst,exec_move htd]
  simp only [update_self,ht,List.append_nil,List.reverse_reverse]
  stacks_ext

theorem transfer_cost {src tmp dst : ℕ} (hst : src ≠ tmp) (htd : tmp ≠ dst)
    (s : Stacks) (ht : s tmp = []) :
    (transfer src tmp dst).cost s = 4*(s src).length+2 := by
  rw [transfer,cost_seq,cost_move src tmp hst,cost_move tmp dst htd,exec_move hst]
  simp only [update_self,ht,List.append_nil,List.length_reverse]
  omega

end Factoring.Aux.SProg
