import MachineQueryEncoding
import FactoringAux.SProg.Lib
import ECDLP.L61_Parse
import FactoringAux.SProg.Machine

/-! Runtime stack implementation bridges. Inputs and workspace assumptions are explicit.
This module does not establish a complete ECDLP algorithm or a subexponential bound.
Generic SProg components are upstream candidates; these bridges also depend on the
project counted interpreter/encoding contracts. See RUNTIME_STACK_PROOF_MAP_20261203.md. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def pairBits (src dst : ℕ) (marker : Bool) : SProg :=
  .loop src (.seq (.push dst true) (.push dst marker))
    (.seq (.push dst false) (.push dst marker))

theorem pairBits_exec {src dst : ℕ} (hne : src ≠ dst) (marker : Bool) (s : Stacks) :
    (pairBits src dst marker).exec s =
      update (update s src []) dst
        ((s src).reverse.flatMap (fun b => [marker,b]) ++ s dst) := by
  rw [pairBits, exec_loop]
  suffices H : ∀ (l : List Bool) (s : Stacks), s src = l →
    loopExec src (fun b => bif b then (seq (push dst true) (push dst marker)).exec
      else (seq (push dst false) (push dst marker)).exec) l s =
      update (update s src []) dst (l.reverse.flatMap (fun b => [marker,b]) ++ s dst) from H _ s rfl
  intro l
  induction l with
  | nil =>
    intro s hs
    rw [loopExec_nil]
    rw [← hs]
    stacks_ext
  | cons b bs ih =>
    intro s hs
    rw [loopExec_cons]
    have he : (bif b then (seq (push dst true) (push dst marker)).exec
      else (seq (push dst false) (push dst marker)).exec) (update s src bs) =
      update (update s src bs) dst (marker::b::s dst) := by
      cases b <;> simp [update_of_ne (Ne.symm hne)]
    rw [he, ih _ (by simp [update_of_ne hne])]
    stacks_ext

theorem pairBits_cost_le (src dst : ℕ) (marker : Bool) (s : Stacks) :
    (pairBits src dst marker).cost s ≤ 3*(s src).length+1 := by
  apply loopCost_le
  intro b t
  cases b <;> simp

def writeRuntimeBlock (src tmp dst : ℕ) : SProg :=
  .seq (move src tmp) (.seq (.push dst false) (pairBits tmp dst true))

theorem writeRuntimeBlock_exec {src tmp dst : ℕ}
    (hst : src ≠ tmp) (hsd : src ≠ dst) (htd : tmp ≠ dst)
    (s : Stacks) (ht : s tmp = []) :
    (writeRuntimeBlock src tmp dst).exec s =
      update (update (update s src []) tmp []) dst (ECDLP.L61.block (s src) ++ s dst) := by
  simp only [writeRuntimeBlock, exec_seq, exec_move hst, exec_push, pairBits_exec htd]
  simp only [update_self, update_of_ne (Ne.symm htd), update_of_ne (Ne.symm hsd),
    ht, List.append_nil]
  simp only [ECDLP.L61.block, List.append_assoc, List.cons_append, List.nil_append]
  stacks_ext

theorem writeRuntimeBlock_cost_le {src tmp dst : ℕ}
    (hst : src ≠ tmp) (htd : tmp ≠ dst) (s : Stacks) (ht : s tmp = []) :
    (writeRuntimeBlock src tmp dst).cost s ≤ 5*(s src).length+3 := by
  have h := pairBits_cost_le tmp dst true ((push dst false).exec ((move src tmp).exec s))
  have hlen : ((push dst false).exec ((move src tmp).exec s)) tmp = (s src).reverse := by
    simp [exec_move hst, ht, htd]
  rw [hlen, List.length_reverse] at h
  simp only [writeRuntimeBlock, cost_seq, cost_move src tmp hst, cost_push]
  omega

theorem writeRuntimeBlock_wf {src tmp dst : ℕ} (hst : src ≠ tmp) (htd : tmp ≠ dst) :
    (writeRuntimeBlock src tmp dst).WF = true := by
  simp [writeRuntimeBlock, pairBits, move, WF, uses, Ne.symm hst, Ne.symm htd]

def runtimeBlock : SProg :=
  .seq (writeRuntimeBlock 0 1 2) (.seq (move 2 1) (move 1 0))

theorem runtimeBlock_exec (xs : List Bool) :
    runtimeBlock.exec (initStacks xs) = initStacks (ECDLP.L61.block xs) := by
  rw [runtimeBlock, exec_seq, writeRuntimeBlock_exec (by omega) (by omega) (by omega)
    _ (by simp [initStacks]), exec_seq, exec_move (by omega), exec_move (by omega)]
  funext j
  simp [initStacks, update_apply]

theorem runtimeBlock_cost_le (xs : List Bool) :
    runtimeBlock.cost (initStacks xs) ≤ 13*xs.length+9 := by
  have h := writeRuntimeBlock_cost_le (src := 0) (tmp := 1) (dst := 2)
    (by omega) (by omega) (initStacks xs) (by simp [initStacks])
  simp only [runtimeBlock, cost_seq, cost_move 2 1 (by omega), cost_move 1 0 (by omega)]
  rw [writeRuntimeBlock_exec (by omega) (by omega) (by omega) _ (by simp [initStacks])]
  simp [exec_move (show (2 : ℕ) ≠ 1 by omega), initStacks, ECDLP.L61.block_length] at h ⊢
  omega

theorem runtimeBlock_wf : runtimeBlock.WF = true := by decide

theorem runtimeBlock_stacks : runtimeBlock.StacksBelow 3 = true := by decide

def runtimeBlock_machine (xs : List Bool) :=
  outputsInTime_mono
    (outputsInTime runtimeBlock 3 (by omega) runtimeBlock_wf runtimeBlock_stacks
      xs (ECDLP.L61.block xs) (runtimeBlock_exec xs))
    (show runtimeBlock.cost (initStacks xs)+1 ≤ 13*xs.length+10 from
      Nat.succ_le_succ (runtimeBlock_cost_le xs))

end Factoring.Aux.SProg
