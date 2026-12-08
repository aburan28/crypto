import MachineRuntimeWire
import MachineRuntimePrefix

/-! Runtime stack implementation bridges. Inputs and workspace assumptions are explicit.
This module does not establish a complete ECDLP algorithm or a subexponential bound.
Generic SProg components are upstream candidates; these bridges also depend on the
project counted interpreter/encoding contracts. See RUNTIME_STACK_PROOF_MAP_20261203.md. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

theorem wireLookup_frame (s : Stacks) (j : ℕ) (hj : 7 ≤ j) :
    wireLookup.exec s j = s j := by
  apply exec_frame
  simp [wireLookup,wireLoop,wireStep,predAndZero,predLoop,predStep,defaultFalse,copy,move,uses]
  omega

def cleanWireLookup : SProg := .seq wireLookup (clear 3)

theorem cleanWireLookup_exec (s : Stacks)
    (h1 : s 1 = []) (h2 : s 2 = []) (h4 : s 4 = []) (h5 : s 5 = []) (h6 : s 6 = []) :
    cleanWireLookup.exec s = update (update s 3 []) 6 [(readBinaryWire (s 0) (s 3)).value] := by
  obtain ⟨f0,f1,f2,f4,f5,fn,fr,fc⟩ := wireLookup_spec s h1 h2 h4 h5 h6
  rw [cleanWireLookup,exec_seq,exec_clear]
  funext j
  by_cases hj : j < 7
  · interval_cases j <;> simp_all
  · have hf := wireLookup_frame s j (by omega)
    simp only [update_of_ne (show j ≠ 3 by omega),update_of_ne (show j ≠ 6 by omega)]
    exact hf

theorem cleanWireLookup_cost_le (s : Stacks)
    (h1 : s 1 = []) (h2 : s 2 = []) (h4 : s 4 = []) (h5 : s 5 = []) (h6 : s 6 = []) :
    cleanWireLookup.cost s ≤ (6*(s 3).length+12)*(s 0).length+(s 3).length+6 := by
  obtain ⟨f0,f1,f2,f4,f5,fn,fr,fc⟩ := wireLookup_spec s h1 h2 h4 h5 h6
  rw [cleanWireLookup,cost_seq,cost_clear,fn]
  omega

def loadedPrefix : SProg := .seq (copy 11 7 9) runtimePrefix

theorem loadedPrefix_exec (s : Stacks) (front tail : List Bool)
    (h : front.length = (s 11).length) (hs : s 8 = front++tail)
    (h3 : s 3 = []) (h7 : s 7 = []) (h9 : s 9 = []) :
    loadedPrefix.exec s = update (update s 8 tail) 3 front := by
  rw [loadedPrefix,exec_seq,exec_copy (by decide) (by decide) (by decide) s h9]
  simp only [h7,List.append_nil]
  rw [runtimePrefix_exec _ front tail (by simp [h]) (by simpa using hs)
    (by simpa using h9) (by simpa using h3)]
  stacks_ext

theorem loadedPrefix_cost_le (s : Stacks) (h7 : s 7 = []) (h9 : s 9 = []) :
    loadedPrefix.cost s ≤ 10*(s 11).length+4 := by
  have hc := runtimePrefix_cost_all ((copy 11 7 9).exec s)
    (by rw [exec_copy (by decide) (by decide) (by decide) s h9]; simpa using h9)
  rw [exec_copy (by decide) (by decide) (by decide) s h9] at hc
  simp only [update_self,h7,List.append_nil] at hc
  rw [loadedPrefix,cost_seq,cost_copy (by decide) (by decide) (by decide) s h9,
    exec_copy (by decide) (by decide) (by decide) s h9]
  simp only [h7,List.append_nil]
  omega

def runtimeOperand : SProg := .seq loadedPrefix cleanWireLookup

theorem runtimeOperand_exec (s : Stacks) (front tail : List Bool)
    (h : front.length = (s 11).length) (hs : s 8 = front++tail)
    (h1 : s 1 = []) (h2 : s 2 = []) (h3 : s 3 = []) (h4 : s 4 = [])
    (h5 : s 5 = []) (h6 : s 6 = []) (h7 : s 7 = []) (h9 : s 9 = []) :
    runtimeOperand.exec s = update (update s 8 tail) 6 [(readBinaryWire (s 0) front).value] := by
  rw [runtimeOperand,exec_seq,loadedPrefix_exec s front tail h hs h3 h7 h9]
  rw [cleanWireLookup_exec _ (by simpa using h1) (by simpa using h2)
    (by simpa using h4) (by simpa using h5) (by simpa using h6)]
  simp only [update_self,update_of_ne (show (0:ℕ) ≠ 3 by decide),
    update_of_ne (show (0:ℕ) ≠ 8 by decide)]
  stacks_ext

theorem runtimeOperand_cost_le (s : Stacks) (front tail : List Bool)
    (h : front.length = (s 11).length) (hs : s 8 = front++tail)
    (h1 : s 1 = []) (h2 : s 2 = []) (h3 : s 3 = []) (h4 : s 4 = [])
    (h5 : s 5 = []) (h6 : s 6 = []) (h7 : s 7 = []) (h9 : s 9 = []) :
    runtimeOperand.cost s ≤ (6*(s 11).length+12)*(s 0).length+11*(s 11).length+10 := by
  have hp := loadedPrefix_cost_le s h7 h9
  have hw := cleanWireLookup_cost_le (update (update s 8 tail) 3 front)
    (by simpa using h1) (by simpa using h2) (by simpa using h4)
    (by simpa using h5) (by simpa using h6)
  simp only [update_self,update_of_ne (show (0:ℕ) ≠ 3 by decide),
    update_of_ne (show (0:ℕ) ≠ 8 by decide),h] at hw
  rw [runtimeOperand,cost_seq,loadedPrefix_exec s front tail h hs h3 h7 h9]
  omega

theorem runtimeOperand_wf : runtimeOperand.WF = true := by decide

theorem runtimeOperand_stacks : runtimeOperand.StacksBelow 12 = true := by decide

end Factoring.Aux.SProg
