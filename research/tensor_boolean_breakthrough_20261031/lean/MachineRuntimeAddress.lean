import MachineBooleanNetlist
import FactoringAux.SProg.Machine
import FactoringAux.SProg.Lib
import FactoringAux.SProg.Local

/-! Runtime stack implementation bridges. Inputs and workspace assumptions are explicit.
This module does not establish a complete ECDLP algorithm or a subexponential bound.
Generic SProg components are upstream candidates; these bridges also depend on the
project counted interpreter/encoding contracts. See RUNTIME_STACK_PROOF_MAP_20261203.md. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def predStep (flag dst : ℕ) (bit : Bool) : SProg :=
  .read flag (.seq (.push flag (!bit)) (.push dst (!bit)))
    (.seq (.push flag false) (.push dst bit))
    (.seq (.push flag false) (.push dst bit))

theorem predStep_exec {flag dst : ℕ} (hne : flag ≠ dst)
    (bit borrow : Bool) (s : Stacks) (hf : s flag = [borrow]) :
    (predStep flag dst bit).exec s =
      update (update s flag [borrow && !bit]) dst ((Bool.xor bit borrow)::s dst) := by
  cases borrow <;> cases bit <;> simp [predStep,exec,hf,update_of_ne (Ne.symm hne),update_idem]

theorem predStep_cost_le (flag dst : ℕ) (bit : Bool) (s : Stacks) :
    (predStep flag dst bit).cost s ≤ 3 := by
  simp only [predStep,cost]
  cases s flag with
  | nil => simp
  | cons b bs => cases b <;> simp

def predLoop (src flag dst : ℕ) : SProg :=
  .loop src (predStep flag dst true) (predStep flag dst false)

theorem predLoop_exec {src flag dst : ℕ}
    (hsf : src ≠ flag) (hsd : src ≠ dst) (hfd : flag ≠ dst)
    (s : Stacks) (borrow : Bool) (hf : s flag = [borrow]) :
    (predLoop src flag dst).exec s =
      update (update (update s src []) flag [borrow && (zeroAddress (s src)).value]) dst
        ((if borrow then (predAddress (s src)).value else s src).reverse ++ s dst) := by
  rw [predLoop,exec_loop]
  suffices H : ∀ (l : List Bool) (s : Stacks) (borrow : Bool), s src = l → s flag = [borrow] →
    loopExec src (fun b => bif b then (predStep flag dst true).exec else (predStep flag dst false).exec) l s =
      update (update (update s src []) flag [borrow && (zeroAddress l).value]) dst
        ((if borrow then (predAddress l).value else l).reverse ++ s dst) from H _ s borrow rfl hf
  intro l
  induction l with
  | nil =>
    intro s borrow hs hf
    cases borrow <;> simp only [predAddress,zeroAddress,Bool.false_and,Bool.true_and,
      Bool.and_true,Bool.false_eq_true,ite_false,ite_true,List.reverse_nil,List.nil_append]
    all_goals rw [loopExec_nil]; stacks_ext
  | cons b bs ih =>
    intro s borrow hs hf
    rw [loopExec_cons]
    have he : (bif b then (predStep flag dst true).exec else (predStep flag dst false).exec)
        (update s src bs) =
        update (update (update s src bs) flag [borrow && !b]) dst ((Bool.xor b borrow)::s dst) := by
      have hv := predStep_exec hfd b borrow (update s src bs)
        (by simpa [update_of_ne (Ne.symm hsf)] using hf)
      cases b <;> simpa [update_of_ne (Ne.symm hsd)] using hv
    rw [he,ih _ (borrow && !b) (by simp [update_of_ne hsf,update_of_ne hsd])
      (by simp [update_of_ne hfd])]
    cases borrow <;> cases b <;> simp only [predAddress,zeroAddress,Bool.false_and,
      Bool.true_and,Bool.not_false,Bool.not_true,Bool.and_false,Bool.and_true,
      Bool.false_eq_true,ite_false,ite_true,Bool.xor_false,Bool.xor_true,
      List.reverse_cons,List.append_assoc,List.singleton_append]
    all_goals stacks_ext

theorem predLoop_cost_le (src flag dst : ℕ) (s : Stacks) :
    (predLoop src flag dst).cost s ≤ 4*(s src).length+1 := by
  apply loopCost_le
  intro b t
  cases b <;> exact predStep_cost_le flag dst _ t

def predAndZero (src flag tmp : ℕ) : SProg :=
  .seq (.push flag true) (.seq (predLoop src flag tmp) (move tmp src))

theorem predAndZero_exec {src flag tmp : ℕ}
    (hsf : src ≠ flag) (hst : src ≠ tmp) (hft : flag ≠ tmp)
    (s : Stacks) (hf : s flag = []) (ht : s tmp = []) :
    (predAndZero src flag tmp).exec s =
      update (update s src (predAddress (s src)).value) flag [(zeroAddress (s src)).value] := by
  rw [predAndZero,exec_seq,exec_push,exec_seq,
    predLoop_exec hsf hst hft _ true (by simp [hf]),exec_move (Ne.symm hst)]
  stacks_ext

theorem predAndZero_cost_le {src flag tmp : ℕ}
    (hsf : src ≠ flag) (hst : src ≠ tmp) (hft : flag ≠ tmp)
    (s : Stacks) (hf : s flag = []) (ht : s tmp = []) :
    (predAndZero src flag tmp).cost s ≤ 6*(s src).length+3 := by
  have hc := predLoop_cost_le src flag tmp ((push flag true).exec s)
  have he := predLoop_exec hsf hst hft ((push flag true).exec s) true (by simp [hf])
  simp only [predAndZero,cost_seq,cost_push,cost_move tmp src (Ne.symm hst)]
  rw [he]
  simp [exec_push,update_of_ne hsf,update_of_ne (Ne.symm hft),ht,hf,predAddress_length] at hc ⊢
  omega

def addressRecord : SProg :=
  .seq (predAndZero 0 2 1) (.read 2 (.push 0 true) (.push 0 false) (.push 0 false))

theorem addressRecord_exec (xs : List Bool) :
    addressRecord.exec (initStacks xs) =
      initStacks ((zeroAddress xs).value :: (predAddress xs).value) := by
  rw [addressRecord,exec_seq,predAndZero_exec (by omega) (by omega) (by omega)
    _ (by simp [initStacks]) (by simp [initStacks])]
  cases hz : (zeroAddress xs).value <;> funext j <;>
    by_cases hj : j = 0 <;> simp [exec,initStacks,update_apply,hz,hj]

theorem addressRecord_cost_le (xs : List Bool) :
    addressRecord.cost (initStacks xs) ≤ 6*xs.length+5 := by
  have hc := predAndZero_cost_le (src := 0) (flag := 2) (tmp := 1)
    (by omega) (by omega) (by omega) (initStacks xs) (by simp [initStacks]) (by simp [initStacks])
  simp only [addressRecord,cost_seq]
  rw [predAndZero_exec (by omega) (by omega) (by omega)
    _ (by simp [initStacks]) (by simp [initStacks])]
  cases hz : (zeroAddress xs).value <;> simp [cost,initStacks,hz] at hc ⊢ <;> omega

theorem addressRecord_wf : addressRecord.WF = true := by decide

theorem addressRecord_stacks : addressRecord.StacksBelow 3 = true := by decide

def addressRecord_machine (xs : List Bool) :=
  outputsInTime_mono
    (outputsInTime addressRecord 3 (by omega) addressRecord_wf addressRecord_stacks
      xs ((zeroAddress xs).value :: (predAddress xs).value) (addressRecord_exec xs))
    (show addressRecord.cost (initStacks xs)+1 ≤ 6*xs.length+6 from
      Nat.succ_le_succ (addressRecord_cost_le xs))

end Factoring.Aux.SProg
