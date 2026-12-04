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

def prefixStep : SProg := .read 8 (.push 9 true) (.push 9 false) (.push 10 false)

theorem prefixStep_exec (s : Stacks) (b : Bool) (bits : List Bool) (h : s 8 = b::bits) :
    prefixStep.exec s = update (update s 8 bits) 9 (b::s 9) := by
  cases b <;> simp [prefixStep,exec,h]

theorem prefixStep_cost (s : Stacks) : prefixStep.cost s = 2 := by
  simp only [prefixStep,cost]
  cases s 8 with
  | nil => rfl
  | cons b bs => cases b <;> rfl

def prefixLoop : SProg := .loop 7 prefixStep prefixStep

theorem prefixLoop_state (s : Stacks) :
    prefixLoop.exec s =
      update (update (update (update s 7 []) 8 ((s 8).drop (s 7).length))
        9 (((s 8).take (s 7).length).reverse++s 9))
        10 (List.replicate ((s 7).length-(s 8).length) false ++ s 10) := by
  rw [prefixLoop,exec_loop]
  suffices H : ∀ (shape : List Bool) (s : Stacks), s 7 = shape →
      loopExec 7 (fun b => bif b then prefixStep.exec else prefixStep.exec) shape s =
      update (update (update (update s 7 []) 8 ((s 8).drop shape.length))
        9 (((s 8).take shape.length).reverse++s 9))
        10 (List.replicate (shape.length-(s 8).length) false ++ s 10) from H _ s rfl
  intro shape
  induction shape with
  | nil =>
    intro s h7
    simp only [loopExec_nil,List.length_nil,List.drop_zero,List.take_zero,List.reverse_nil,
      List.nil_append,Nat.zero_sub,List.replicate_zero]
    stacks_ext
  | cons b shape ih =>
    intro s h7
    rw [loopExec_cons]
    cases h8 : s 8 with
    | nil =>
      have he : (bif b then prefixStep.exec else prefixStep.exec) (update s 7 shape) =
          update (update s 7 shape) 10 (false::s 10) := by
        cases b <;> simp [prefixStep,exec,h8]
      rw [he,ih _ (by simp)]
      simp only [update_self,update_of_ne (show (8:ℕ) ≠ 10 by decide),
        update_of_ne (show (8:ℕ) ≠ 7 by decide),h8,List.drop_nil,List.take_nil,
        List.reverse_nil,List.nil_append,List.length_nil,Nat.sub_zero,List.length_cons]
      have hr : List.replicate (shape.length+1) false ++ s 10 =
          List.replicate shape.length false ++ false::s 10 := by
        rw [List.replicate_succ',List.append_assoc,List.singleton_append]
      rw [hr]
      stacks_ext
    | cons a bits =>
      have he : (bif b then prefixStep.exec else prefixStep.exec) (update s 7 shape) =
          update (update (update s 7 shape) 8 bits) 9 (a::s 9) := by
        have hh := prefixStep_exec (update s 7 shape) a bits (by simpa using h8)
        cases b <;> simpa using hh
      rw [he,ih _ (by simp)]
      simp only [update_self,update_of_ne (show (8:ℕ) ≠ 9 by decide),h8,
        List.length_cons,List.drop_succ_cons,List.take_succ_cons,Nat.add_sub_add_right,
        List.reverse_cons,List.append_assoc,List.singleton_append]
      stacks_ext

theorem prefixLoop_exec (s : Stacks) (front tail : List Bool)
    (h : front.length = (s 7).length) (hs : s 8 = front++tail) :
    prefixLoop.exec s = update (update (update s 7 []) 8 tail) 9 (front.reverse++s 9) := by
  rw [prefixLoop_state,hs,← h]
  simp only [List.drop_left,List.take_left,List.length_append,Nat.sub_eq_zero_of_le (Nat.le_add_right _ _),
    List.replicate_zero,List.nil_append]
  stacks_ext

theorem prefixLoop_cost_le (s : Stacks) : prefixLoop.cost s ≤ 3*(s 7).length+1 := by
  apply loopCost_le
  intro b t
  cases b <;> exact le_of_eq (prefixStep_cost t)

def runtimePrefix : SProg := .seq prefixLoop (move 9 3)

theorem runtimePrefix_state (s : Stacks) (h9 : s 9 = []) (h3 : s 3 = []) :
    runtimePrefix.exec s =
      update (update (update (update s 7 []) 8 ((s 8).drop (s 7).length))
        3 ((s 8).take (s 7).length))
        10 (List.replicate ((s 7).length-(s 8).length) false ++ s 10) := by
  rw [runtimePrefix,exec_seq,prefixLoop_state,exec_move (by decide)]
  simp only [update_of_ne (show (9:ℕ) ≠ 10 by decide),update_self,h9,List.append_nil,
    List.reverse_reverse]
  stacks_ext

theorem runtimePrefix_cost_all (s : Stacks) (h9 : s 9 = []) :
    runtimePrefix.cost s ≤ 5*(s 7).length+2 := by
  have hc := prefixLoop_cost_le s
  rw [runtimePrefix,cost_seq,cost_move 9 3 (by decide),prefixLoop_state]
  simp only [update_of_ne (show (9:ℕ) ≠ 10 by decide),update_self,h9,List.append_nil,
    List.length_reverse,List.length_take]
  omega

theorem runtimePrefix_source_all (s : Stacks) (h9 : s 9 = []) (h3 : s 3 = [])
    (h10 : s 10 = []) :
    (splitBitPrefix ((s 7).map (fun _ => ())) (s 8)).value =
      if runtimePrefix.exec s 10 = [] then
        some (runtimePrefix.exec s 3, runtimePrefix.exec s 8) else none := by
  rw [runtimePrefix_state s h9 h3]
  simp only [update_self,update_of_ne (show (3:ℕ) ≠ 10 by decide),
    update_of_ne (show (8:ℕ) ≠ 10 by decide),update_of_ne (show (8:ℕ) ≠ 3 by decide),
    h10,List.append_nil]
  by_cases h : (s 7).length ≤ (s 8).length
  · have hp := splitBitPrefix_append ((s 7).map (fun _ => ()))
        ((s 8).take (s 7).length) ((s 8).drop (s 7).length) (by simp [List.length_take,Nat.min_eq_left h])
    rw [List.take_append_drop] at hp
    rw [hp]
    simp [Nat.sub_eq_zero_of_le h]
  · have hn : (s 8).length < ((s 7).map (fun _ => ())).length := by
      simp only [List.length_map]; omega
    rw [splitBitPrefix_short _ _ hn]
    have hr : List.replicate ((s 7).length-(s 8).length) false ≠ [] := by
      intro hh
      have hh' := congrArg List.length hh
      simp only [List.length_replicate,List.length_nil] at hh'
      omega
    simp [hr]

theorem runtimePrefix_exec (s : Stacks) (front tail : List Bool)
    (h : front.length = (s 7).length) (hs : s 8 = front++tail)
    (h9 : s 9 = []) (h3 : s 3 = []) :
    runtimePrefix.exec s = update (update (update s 7 []) 8 tail) 3 front := by
  rw [runtimePrefix,exec_seq,prefixLoop_exec s front tail h hs,exec_move (by decide)]
  simp only [update_self,h9,List.append_nil,List.reverse_reverse]
  stacks_ext

theorem runtimePrefix_source (s : Stacks) (front tail : List Bool)
    (h : front.length = (s 7).length) (hs : s 8 = front++tail)
    (h9 : s 9 = []) (h3 : s 3 = []) :
    (splitBitPrefix ((s 7).map (fun _ => ())) (s 8)).value =
      some (runtimePrefix.exec s 3, runtimePrefix.exec s 8) := by
  rw [hs,splitBitPrefix_append _ front tail (by simpa using h),runtimePrefix_exec s front tail h hs h9 h3]
  simp

theorem runtimePrefix_wf : runtimePrefix.WF = true := by decide

theorem runtimePrefix_stacks : runtimePrefix.StacksBelow 11 = true := by decide

end Factoring.Aux.SProg
