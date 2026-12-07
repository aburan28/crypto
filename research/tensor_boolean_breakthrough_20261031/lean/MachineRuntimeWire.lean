import MachineRuntimeAddress

/-! Runtime stack implementation bridges. Inputs and workspace assumptions are explicit.
This module does not establish a complete ECDLP algorithm or a subexponential bound.
Generic SProg components are upstream candidates; these bridges also depend on the
project counted interpreter/encoding contracts. See RUNTIME_STACK_PROOF_MAP_20261203.md. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def wireStep (address flag tmp output : ℕ) (bit : Bool) : SProg :=
  .read output (.push output true) (.push output false)
    (.seq (predAndZero address flag tmp) (.read flag (.push output bit) .skip .skip))

theorem wireStep_exec {address flag tmp output : ℕ}
    (haf : address ≠ flag) (hat : address ≠ tmp) (hao : address ≠ output)
    (hft : flag ≠ tmp) (hfo : flag ≠ output) (hto : tmp ≠ output)
    (s : Stacks) (hf : s flag = []) (ht : s tmp = [])
    (result : Option Bool) (hr : s output = result.toList) (bit : Bool) :
    (wireStep address flag tmp output bit).exec s =
      match result with
      | some _ => s
      | none => update (update s address (predAddress (s address)).value) output
          (if (zeroAddress (s address)).value then [bit] else []) := by
  cases result with
  | some b =>
    cases b <;> funext j <;> by_cases hj : j = output <;>
      simp [wireStep,exec,hr,update_apply,hj]
  | none =>
    simp only [Option.toList_none] at hr
    rw [wireStep,exec_read_nil hr,exec_seq,predAndZero_exec haf hat hft s hf ht]
    cases hz : (zeroAddress (s address)).value <;> simp only [hz]
    all_goals
      funext j
      simp [exec,update_apply,hz]
      split_ifs <;> simp_all

theorem wireStep_cost_le {address flag tmp output : ℕ}
    (haf : address ≠ flag) (hat : address ≠ tmp) (hao : address ≠ output)
    (hft : flag ≠ tmp) (hfo : flag ≠ output) (hto : tmp ≠ output)
    (s : Stacks) (hf : s flag = []) (ht : s tmp = [])
    (result : Option Bool) (hr : s output = result.toList) (bit : Bool) :
    (wireStep address flag tmp output bit).cost s ≤ 6*(s address).length+6 := by
  cases result with
  | some b => cases b <;> simp [wireStep,cost,hr]
  | none =>
    have hc := predAndZero_cost_le haf hat hft s hf ht
    have he := predAndZero_exec haf hat hft s hf ht
    simp only [Option.toList_none] at hr
    rw [wireStep,cost_read_nil hr,cost_seq,he]
    cases hz : (zeroAddress (s address)).value <;> simp [cost,update_apply,hz] <;> omega

def wireLoop : SProg := .loop 1 (wireStep 3 4 5 6 true) (wireStep 3 4 5 6 false)

theorem wireLoop_invariant (l : List Bool) (s : Stacks) (result : Option Bool)
    (hf : s 4 = []) (ht : s 5 = []) (hr : s 6 = result.toList) :
    let f := fun b => bif b then (wireStep 3 4 5 6 true).exec else (wireStep 3 4 5 6 false).exec
    let c := fun b => bif b then (wireStep 3 4 5 6 true).cost else (wireStep 3 4 5 6 false).cost
    let final := loopExec 1 f l s
    final 4 = [] ∧ final 5 = [] ∧ (final 3).length = (s 3).length ∧
      final 6 = (match result with | some b => some b | none => l[TensorBoundaryBounds.PrimeModularGates.decode (s 3)]?).toList ∧
      loopCost 1 f c l s ≤ (6*(s 3).length+7)*l.length+1 := by
  induction l generalizing s result with
  | nil =>
    cases result <;> simp [loopExec_nil,loopCost_nil,hf,ht,hr]
  | cons bit bits ih =>
    let t := (wireStep 3 4 5 6 bit).exec (update s 1 bits)
    have he := wireStep_exec (address := 3) (flag := 4) (tmp := 5) (output := 6)
      (by omega) (by omega) (by omega) (by omega) (by omega) (by omega)
      (update s 1 bits) (by simp [hf]) (by simp [ht]) result (by simp [hr]) bit
    change t = _ at he
    let next : Option Bool := match result with
      | some b => some b
      | none => if (zeroAddress (s 3)).value then some bit else none
    have h4 : t 4 = [] := by cases result <;> simp [he,hf]
    have h5 : t 5 = [] := by cases result <;> simp [he,ht]
    have h3 : t 3 = (match result with | some _ => s 3 | none => (predAddress (s 3)).value) := by
      cases result <;> simp [he]
    have hn : (t 3).length = (s 3).length := by cases result <;> simp [h3,predAddress_length]
    have h6 : t 6 = next.toList := by
      cases result <;> simp [he,next,hr]
      split <;> simp
    obtain ⟨f4,f5,fn,fr,fc⟩ := ih t next h4 h5 h6
    have hresult : (match next with | some b => some b | none => bits[TensorBoundaryBounds.PrimeModularGates.decode (t 3)]?) =
        (match result with | some b => some b | none => (bit::bits)[TensorBoundaryBounds.PrimeModularGates.decode (s 3)]?) := by
      cases result with
      | some b => simp [next]
      | none =>
        cases hz : (zeroAddress (s 3)).value
        · have hd : TensorBoundaryBounds.PrimeModularGates.decode (s 3) ≠ 0 := by
            intro hd
            have hc := (zeroAddress_iff (s 3)).mpr hd
            simp [hz] at hc
          have hp := predAddress_decode (s 3) (Nat.pos_of_ne_zero hd)
          cases hi : TensorBoundaryBounds.PrimeModularGates.decode (s 3) with
          | zero => exact (hd hi).elim
          | succ n => simp [next,hz,h3,hp,hi]
        · have hd := (zeroAddress_iff (s 3)).mp hz
          simp [next,hz,hd]
    have hb : (bif bit then (wireStep 3 4 5 6 true).exec else (wireStep 3 4 5 6 false).exec)
        (update s 1 bits) = t := by cases bit <;> rfl
    have hc : (bif bit then (wireStep 3 4 5 6 true).cost else (wireStep 3 4 5 6 false).cost)
        (update s 1 bits) ≤ 6*(s 3).length+6 := by
      have h := wireStep_cost_le (address := 3) (flag := 4) (tmp := 5) (output := 6)
        (by omega) (by omega) (by omega) (by omega) (by omega) (by omega)
        (update s 1 bits) (by simp [hf]) (by simp [ht]) result (by simp [hr]) bit
      cases bit <;> simpa using h
    dsimp only
    rw [loopExec_cons,loopCost_cons,hb]
    refine ⟨f4,f5,fn.trans hn,?_,?_⟩
    · rw [fr,hresult]
      cases result <;> rfl
    · rw [hn] at fc
      simp only [List.length_cons,Nat.mul_succ]
      omega

def defaultFalse (output : ℕ) : SProg :=
  .read output (.push output true) (.push output false) (.push output false)

theorem defaultFalse_exec (output : ℕ) (s : Stacks) (result : Option Bool)
    (hr : s output = result.toList) :
    (defaultFalse output).exec s = update s output [result.getD false] := by
  cases result with
  | none => simp [defaultFalse,exec,hr]
  | some b => cases b <;> simp [defaultFalse,exec,hr,update_idem]

theorem defaultFalse_cost (output : ℕ) (s : Stacks) :
    (defaultFalse output).cost s = 2 := by
  simp only [defaultFalse,cost]
  cases s output with
  | nil => rfl
  | cons b bs => cases b <;> rfl

def wireLookup : SProg := .seq (copy 0 1 2) (.seq wireLoop (defaultFalse 6))

theorem wireLookup_spec (s : Stacks)
    (h1 : s 1 = []) (h2 : s 2 = []) (h4 : s 4 = []) (h5 : s 5 = []) (h6 : s 6 = []) :
    let final := wireLookup.exec s
    final 0 = s 0 ∧ final 1 = [] ∧ final 2 = [] ∧ final 4 = [] ∧ final 5 = [] ∧
      (final 3).length = (s 3).length ∧
      final 6 = [(readBinaryWire (s 0) (s 3)).value] ∧
      wireLookup.cost s ≤ (6*(s 3).length+12)*(s 0).length+5 := by
  let t := (copy 0 1 2).exec s
  have ht : t = update s 1 (s 0) := by
    simpa [h1] using exec_copy (a := 0) (b := 1) (t := 2) (by omega) (by omega) (by omega) s h2
  obtain ⟨f4,f5,fn,fr,fc⟩ := wireLoop_invariant (t 1) t none
    (by simp [ht,h4]) (by simp [ht,h5]) (by simp [ht,h6])
  change (wireLoop.exec t) 4 = [] at f4
  change (wireLoop.exec t) 5 = [] at f5
  change ((wireLoop.exec t) 3).length = (t 3).length at fn
  change (wireLoop.exec t) 6 = (t 1)[TensorBoundaryBounds.PrimeModularGates.decode (t 3)]?.toList at fr
  change wireLoop.cost t ≤ (6*(t 3).length+7)*(t 1).length+1 at fc
  have he := defaultFalse_exec 6 (wireLoop.exec t)
    ((t 1)[TensorBoundaryBounds.PrimeModularGates.decode (t 3)]?) fr
  have f0 : wireLoop.exec t 0 = t 0 := exec_frame wireLoop t (by decide)
  have f2 : wireLoop.exec t 2 = t 2 := exec_frame wireLoop t (by decide)
  have f1 : wireLoop.exec t 1 = [] := by
    rw [wireLoop,exec_loop_fold (by decide) (by decide)]
    simp
  have hc := cost_copy (a := 0) (b := 1) (t := 2) (by omega) (by omega) (by omega) s h2
  have hv : (readBinaryWire (s 0) (s 3)).value =
      ((s 0)[TensorBoundaryBounds.PrimeModularGates.decode (s 3)]?).getD false := by
    rw [readBinaryWire_value,readWire_value,List.getD_eq_getElem?_getD]
  have hfinal : wireLookup.exec s = update (wireLoop.exec t) 6
      [((t 1)[TensorBoundaryBounds.PrimeModularGates.decode (t 3)]?).getD false] := he
  dsimp only
  simp only [hfinal]
  simp only [update_of_ne (show (0 : ℕ) ≠ 6 by omega),update_of_ne (show (1 : ℕ) ≠ 6 by omega),
    update_of_ne (show (2 : ℕ) ≠ 6 by omega),update_of_ne (show (3 : ℕ) ≠ 6 by omega),
    update_of_ne (show (4 : ℕ) ≠ 6 by omega),update_of_ne (show (5 : ℕ) ≠ 6 by omega),update_self]
  refine ⟨?_,f1,?_,f4,f5,?_,?_,?_⟩
  · simpa [ht] using f0
  · simpa [ht,h2] using f2
  · simpa [ht] using fn
  · simp [ht,hv]
  · simp only [wireLookup,cost_seq,defaultFalse_cost]
    change (copy 0 1 2).cost s + (wireLoop.cost t+2) ≤ _
    rw [hc]
    simp only [ht,update_self,update_of_ne (show (3 : ℕ) ≠ 1 by omega)] at fc
    rw [ht]
    nlinarith

theorem wireLookup_wf : wireLookup.WF = true := by decide

theorem wireLookup_stacks : wireLookup.StacksBelow 7 = true := by decide

end Factoring.Aux.SProg
