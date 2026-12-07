import MachineRuntimeWord

/-! Runtime stack implementation bridges. Inputs and workspace assumptions are explicit.
This module does not establish a complete ECDLP algorithm or a subexponential bound.
Generic SProg components are upstream candidates; these bridges also depend on the
project counted interpreter/encoding contracts. See RUNTIME_STACK_PROOF_MAP_20261203.md. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def writeRuntimeWord (src tmp work dst : ℕ) : SProg :=
  .seq (normalizeWord src tmp work) (writeRuntimeBlock src tmp dst)

theorem writeRuntimeWord_exec {src tmp work dst : ℕ}
    (hst : src ≠ tmp) (hsw : src ≠ work) (htw : tmp ≠ work)
    (hsd : src ≠ dst) (htd : tmp ≠ dst)
    (s : Stacks) (ht : s tmp = []) (hw : s work = []) :
    (writeRuntimeWord src tmp work dst).exec s = update (update s src []) dst
      (ECDLP.L61.block (Computability.encodeNat (TensorBoundaryBounds.PrimeModularGates.decode (s src))) ++ s dst) := by
  rw [writeRuntimeWord,exec_seq,normalizeWord_exec hst hsw htw s ht hw,
    writeRuntimeBlock_exec hst hsd htd _ (by simp [update_of_ne (Ne.symm hst),ht])]
  simp only [update_self,update_of_ne (Ne.symm hsd),canonicalWordBits_value]
  stacks_ext

theorem writeRuntimeWord_cost_le {src tmp work dst : ℕ}
    (hst : src ≠ tmp) (hsw : src ≠ work) (htw : tmp ≠ work)
    (hsd : src ≠ dst) (htd : tmp ≠ dst)
    (s : Stacks) (ht : s tmp = []) (hw : s work = []) :
    (writeRuntimeWord src tmp work dst).cost s ≤ 15*(s src).length+7 := by
  have hn := normalizeWord_cost_le hst hsw htw s ht hw
  have hb := writeRuntimeBlock_cost_le hst htd
    ((normalizeWord src tmp work).exec s)
    (by rw [normalizeWord_exec hst hsw htw s ht hw]; simp [update_of_ne (Ne.symm hst),ht])
  have he := normalizeWord_exec hst hsw htw s ht hw
  have hl := canonicalWordBits_length (s src)
  have hlen : ((normalizeWord src tmp work).exec s) src = (canonicalWordBits (s src)).value := by rw [he]; simp
  rw [hlen] at hb
  simp only [writeRuntimeWord,cost_seq]
  omega

def runtimeQuery : SProg :=
  seqs [writeRuntimeWord 7 1 2 0,writeRuntimeWord 6 1 2 0,
    writeRuntimeWord 5 1 2 0,writeRuntimeWord 4 1 2 0,writeRuntimeWord 3 1 2 0,push 0 false]

theorem runtimeQuery_exec (s : Stacks) (h0 : s 0 = []) (h1 : s 1 = []) (h2 : s 2 = []) :
    runtimeQuery.exec s =
      update (update (update (update (update (update s 7 []) 6 []) 5 []) 4 []) 3 []) 0
        (ECDLP.L61.encB (TensorBoundaryBounds.PrimeModularGates.decode (s 3),
          TensorBoundaryBounds.PrimeModularGates.decode (s 4),TensorBoundaryBounds.PrimeModularGates.decode (s 5),
          TensorBoundaryBounds.PrimeModularGates.decode (s 6),TensorBoundaryBounds.PrimeModularGates.decode (s 7),[])) := by
  simp only [runtimeQuery,exec_seqs_cons,exec_seqs_nil]
  rw [writeRuntimeWord_exec (src := 7) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) _ (by simp [h1]) (by simp [h2])]
  rw [writeRuntimeWord_exec (src := 6) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) _ (by simp [h1]) (by simp [h2])]
  rw [writeRuntimeWord_exec (src := 5) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) _ (by simp [h1]) (by simp [h2])]
  rw [writeRuntimeWord_exec (src := 4) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) _ (by simp [h1]) (by simp [h2])]
  rw [writeRuntimeWord_exec (src := 3) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) _ (by simp [h1]) (by simp [h2])]
  simp only [exec_push]
  funext j
  by_cases hj : j = 0 <;> simp [update_apply,h0,ECDLP.L61.encB,ECDLP.L61.block,List.append_assoc,hj]

theorem runtimeQuery_wf : runtimeQuery.WF = true := by decide

theorem runtimeQuery_stacks : runtimeQuery.StacksBelow 8 = true := by decide

theorem runtimeQuery_cost_le (s : Stacks) (h1 : s 1 = []) (h2 : s 2 = []) :
    runtimeQuery.cost s ≤ 15*((s 3).length+(s 4).length+(s 5).length+(s 6).length+(s 7).length)+36 := by
  have a7 : s 1 = [] := by simp [h1,h2]
  have b7 : s 2 = [] := by simp [h1,h2]
  have c7 := writeRuntimeWord_cost_le (src := 7) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) s a7 b7
  let s7 := (writeRuntimeWord 7 1 2 0).exec s
  have e7 : s7 = update (update s 7 []) 0 (ECDLP.L61.block (Computability.encodeNat (TensorBoundaryBounds.PrimeModularGates.decode (s 7))) ++ s 0) :=
    writeRuntimeWord_exec (src := 7) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) s a7 b7
  have a6 : s7 1 = [] := by simp [e7,h1,h2]
  have b6 : s7 2 = [] := by simp [e7,h1,h2]
  have c6 := writeRuntimeWord_cost_le (src := 6) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) s7 a6 b6
  have l6 : s7 6 = s 6 := by simp [e7]
  rw [l6] at c6
  let s6 := (writeRuntimeWord 6 1 2 0).exec s7
  have e6 : s6 = update (update s7 6 []) 0 (ECDLP.L61.block (Computability.encodeNat (TensorBoundaryBounds.PrimeModularGates.decode (s7 6))) ++ s7 0) :=
    writeRuntimeWord_exec (src := 6) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) s7 a6 b6
  have a5 : s6 1 = [] := by simp [e6,e7,h1,h2]
  have b5 : s6 2 = [] := by simp [e6,e7,h1,h2]
  have c5 := writeRuntimeWord_cost_le (src := 5) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) s6 a5 b5
  have l5 : s6 5 = s 5 := by simp [e6,e7]
  rw [l5] at c5
  let s5 := (writeRuntimeWord 5 1 2 0).exec s6
  have e5 : s5 = update (update s6 5 []) 0 (ECDLP.L61.block (Computability.encodeNat (TensorBoundaryBounds.PrimeModularGates.decode (s6 5))) ++ s6 0) :=
    writeRuntimeWord_exec (src := 5) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) s6 a5 b5
  have a4 : s5 1 = [] := by simp [e5,e6,e7,h1,h2]
  have b4 : s5 2 = [] := by simp [e5,e6,e7,h1,h2]
  have c4 := writeRuntimeWord_cost_le (src := 4) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) s5 a4 b4
  have l4 : s5 4 = s 4 := by simp [e5,e6,e7]
  rw [l4] at c4
  let s4 := (writeRuntimeWord 4 1 2 0).exec s5
  have e4 : s4 = update (update s5 4 []) 0 (ECDLP.L61.block (Computability.encodeNat (TensorBoundaryBounds.PrimeModularGates.decode (s5 4))) ++ s5 0) :=
    writeRuntimeWord_exec (src := 4) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) s5 a4 b4
  have a3 : s4 1 = [] := by simp [e4,e5,e6,e7,h1,h2]
  have b3 : s4 2 = [] := by simp [e4,e5,e6,e7,h1,h2]
  have c3 := writeRuntimeWord_cost_le (src := 3) (tmp := 1) (work := 2) (dst := 0) (by omega) (by omega) (by omega) (by omega) (by omega) s4 a3 b3
  have l3 : s4 3 = s 3 := by simp [e4,e5,e6,e7]
  rw [l3] at c3
  simp only [runtimeQuery,cost_seqs_cons,cost_seqs_nil,cost_push]
  change (writeRuntimeWord 7 1 2 0).cost s+((writeRuntimeWord 6 1 2 0).cost s7+((writeRuntimeWord 5 1 2 0).cost s6+((writeRuntimeWord 4 1 2 0).cost s5+((writeRuntimeWord 3 1 2 0).cost s4+(1+0))))) ≤ _
  omega

def guardedRuntimeQuery : SProg := .read 8 runtimeQuery .skip .skip

theorem guardedRuntimeQuery_output (s : Stacks) (finite : Bool) (hf : s 8 = [finite])
    (h0 : s 0 = []) (h1 : s 1 = []) (h2 : s 2 = []) :
    (guardedRuntimeQuery.exec s) 0 = if finite then
      ECDLP.L61.encB (TensorBoundaryBounds.PrimeModularGates.decode (s 3),
        TensorBoundaryBounds.PrimeModularGates.decode (s 4),TensorBoundaryBounds.PrimeModularGates.decode (s 5),
        TensorBoundaryBounds.PrimeModularGates.decode (s 6),TensorBoundaryBounds.PrimeModularGates.decode (s 7),[])
      else [] := by
  cases finite
  · simp [guardedRuntimeQuery,exec,hf,h0]
  · simp only [guardedRuntimeQuery,exec,hf]
    rw [runtimeQuery_exec _ (by simp [h0]) (by simp [h1]) (by simp [h2])]
    simp

theorem guardedRuntimeQuery_cost_le (s : Stacks) (finite : Bool) (hf : s 8 = [finite])
    (h1 : s 1 = []) (h2 : s 2 = []) :
    guardedRuntimeQuery.cost s ≤
      15*((s 3).length+(s 4).length+(s 5).length+(s 6).length+(s 7).length)+37 := by
  have hc := runtimeQuery_cost_le (update s 8 []) (by simp [h1]) (by simp [h2])
  cases finite <;> simp [guardedRuntimeQuery,cost,hf] at hc ⊢
  omega

theorem guardedRuntimeQuery_wf : guardedRuntimeQuery.WF = true := by decide

theorem guardedRuntimeQuery_stacks : guardedRuntimeQuery.StacksBelow 9 = true := by decide

end Factoring.Aux.SProg
