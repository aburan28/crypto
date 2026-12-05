import MachineRuntimeBlock

/-! Runtime stack implementation bridges. Inputs and workspace assumptions are explicit.
This module does not establish a complete ECDLP algorithm or a subexponential bound.
Generic SProg components are upstream candidates; these bridges also depend on the
project counted interpreter/encoding contracts. See RUNTIME_STACK_PROOF_MAP_20261203.md. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def trimStep (dst : ℕ) : Bool → SProg
  | true => .push dst true
  | false => .read dst (.seq (.push dst true) (.push dst false))
      (.seq (.push dst false) (.push dst false)) .skip

theorem trimStep_exec (dst : ℕ) (b : Bool) (acc : List Bool) (s : Stacks)
    (hs : s dst = (canonicalWordBits acc).value) :
    (trimStep dst b).exec s = update s dst (canonicalWordBits (b::acc)).value := by
  cases b
  · cases hc : (canonicalWordBits acc).value with
    | nil => simp [trimStep, exec, hs, hc, canonicalWordBits, ← hs]
    | cons c cs =>
      cases c <;> simp [trimStep, exec, hs, hc, canonicalWordBits, update_idem]
  · simp [trimStep, canonicalWordBits, hs]

theorem trimStep_cost_le (dst : ℕ) (b : Bool) (s : Stacks) :
    (trimStep dst b).cost s ≤ 3 := by
  cases b
  · simp only [trimStep, cost]
    cases s dst with
    | nil => simp
    | cons b bs => cases b <;> simp
  · simp [trimStep]

def trimLoop (src dst : ℕ) : SProg := .loop src (trimStep dst true) (trimStep dst false)

theorem trimLoop_exec {src dst : ℕ} (hne : src ≠ dst) (s : Stacks) (acc : List Bool)
    (ha : s dst = (canonicalWordBits acc).value) :
    (trimLoop src dst).exec s = update (update s src []) dst
      (canonicalWordBits ((s src).reverse++acc)).value := by
  rw [trimLoop,exec_loop]
  suffices H : ∀ (l : List Bool) (s : Stacks) (acc : List Bool), s src = l →
    s dst = (canonicalWordBits acc).value →
    loopExec src (fun b => bif b then (trimStep dst true).exec else (trimStep dst false).exec) l s =
      update (update s src []) dst (canonicalWordBits (l.reverse++acc)).value from H _ s acc rfl ha
  intro l
  induction l with
  | nil =>
    intro s acc hs ha
    simp only [loopExec_nil,List.reverse_nil,List.nil_append]
    rw [← ha, ← hs]
    stacks_ext
  | cons b bs ih =>
    intro s acc hs ha
    rw [loopExec_cons]
    have he : (bif b then (trimStep dst true).exec else (trimStep dst false).exec)
        (update s src bs) = update (update s src bs) dst (canonicalWordBits (b::acc)).value := by
      have hv := trimStep_exec dst b acc (update s src bs) (by simpa [update_of_ne (Ne.symm hne)] using ha)
      cases b <;> exact hv
    rw [he, ih _ (b::acc) (by simp [update_of_ne hne]) (by simp)]
    simp only [List.reverse_cons,List.append_assoc,List.singleton_append]
    stacks_ext

theorem trimLoop_cost_le (src dst : ℕ) (s : Stacks) :
    (trimLoop src dst).cost s ≤ 4*(s src).length+1 := by
  apply loopCost_le
  intro b t
  cases b <;> exact trimStep_cost_le dst _ t

def normalizeWord (src tmp work : ℕ) : SProg :=
  .seq (move src tmp) (.seq (trimLoop tmp work) (.seq (move work tmp) (move tmp src)))

theorem normalizeWord_exec {src tmp work : ℕ}
    (hst : src ≠ tmp) (hsw : src ≠ work) (htw : tmp ≠ work)
    (s : Stacks) (ht : s tmp = []) (hw : s work = []) :
    (normalizeWord src tmp work).exec s = update s src (canonicalWordBits (s src)).value := by
  simp only [normalizeWord,exec_seq,exec_move hst]
  rw [trimLoop_exec htw _ [] (by simp [update_of_ne (Ne.symm htw),update_of_ne (Ne.symm hsw),hw,canonicalWordBits])]
  rw [exec_move (Ne.symm htw),exec_move (Ne.symm hst)]
  stacks_ext

theorem normalizeWord_cost_le {src tmp work : ℕ}
    (hst : src ≠ tmp) (hsw : src ≠ work) (htw : tmp ≠ work)
    (s : Stacks) (ht : s tmp = []) (hw : s work = []) :
    (normalizeWord src tmp work).cost s ≤ 10*(s src).length+4 := by
  have hc := trimLoop_cost_le tmp work ((move src tmp).exec s)
  have he := trimLoop_exec htw ((move src tmp).exec s) []
    (by simp [exec_move hst, update_of_ne (Ne.symm htw),update_of_ne (Ne.symm hsw),hw,canonicalWordBits])
  have hl := canonicalWordBits_length (s src)
  simp only [normalizeWord,cost_seq,cost_move src tmp hst,
    cost_move work tmp (Ne.symm htw),cost_move tmp src (Ne.symm hst)]
  rw [he]
  simp [exec_move hst,exec_move (Ne.symm htw),update_of_ne hst,
    update_of_ne htw,update_of_ne (Ne.symm htw),update_of_ne (Ne.symm hsw),ht,hw] at hc ⊢
  omega

def runtimeNormalize : SProg := normalizeWord 0 1 2

theorem runtimeNormalize_exec (xs : List Bool) :
    runtimeNormalize.exec (initStacks xs) = initStacks (canonicalWordBits xs).value := by
  change (normalizeWord 0 1 2).exec (initStacks xs) = _
  rw [normalizeWord_exec (by decide) (by decide) (by decide) _
    (by simp [initStacks]) (by simp [initStacks])]
  simp [initStacks,update_idem]

theorem runtimeNormalize_cost_le (xs : List Bool) :
    runtimeNormalize.cost (initStacks xs) ≤ 10*xs.length+4 := by
  simpa [runtimeNormalize,initStacks] using
    normalizeWord_cost_le (src := 0) (tmp := 1) (work := 2)
      (by decide) (by decide) (by decide) (initStacks xs)
      (by simp [initStacks]) (by simp [initStacks])

theorem runtimeNormalize_wf : runtimeNormalize.WF = true := by decide

theorem runtimeNormalize_stacks : runtimeNormalize.StacksBelow 3 = true := by decide

def runtimeWordBlock : SProg := .seq runtimeNormalize runtimeBlock

theorem runtimeWordBlock_exec (xs : List Bool) :
    runtimeWordBlock.exec (initStacks xs) =
      initStacks (ECDLP.L61.block (Computability.encodeNat (TensorBoundaryBounds.PrimeModularGates.decode xs))) := by
  rw [runtimeWordBlock,exec_seq,runtimeNormalize_exec,runtimeBlock_exec,canonicalWordBits_value]

theorem runtimeWordBlock_cost_le (xs : List Bool) :
    runtimeWordBlock.cost (initStacks xs) ≤ 23*xs.length+13 := by
  have hn := runtimeNormalize_cost_le xs
  have hb := runtimeBlock_cost_le (canonicalWordBits xs).value
  have hl := canonicalWordBits_length xs
  simp only [runtimeWordBlock,cost_seq,runtimeNormalize_exec]
  omega

theorem runtimeWordBlock_wf : runtimeWordBlock.WF = true := by decide

theorem runtimeWordBlock_stacks : runtimeWordBlock.StacksBelow 3 = true := by decide

def runtimeWordBlock_machine (xs : List Bool) :=
  outputsInTime_mono
    (outputsInTime runtimeWordBlock 3 (by omega) runtimeWordBlock_wf runtimeWordBlock_stacks
      xs (ECDLP.L61.block (Computability.encodeNat (TensorBoundaryBounds.PrimeModularGates.decode xs)))
      (runtimeWordBlock_exec xs))
    (show runtimeWordBlock.cost (initStacks xs)+1 ≤ 23*xs.length+14 from
      Nat.succ_le_succ (runtimeWordBlock_cost_le xs))

end Factoring.Aux.SProg
