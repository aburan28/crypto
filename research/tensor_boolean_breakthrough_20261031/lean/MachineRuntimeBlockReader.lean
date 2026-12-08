import MachineRuntimeBlock

/-! Fixed runtime components. See FLAT_RUNTIME_PROOF_MAP_20261203.md for
input domain, cost conventions, dependencies, and verification status. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def blockReaderStep (b : Bool) : SProg :=
  .read 22 (.seq (.push 22 true) (.push 21 b)) (.seq (.push 22 false) (.push 21 b))
    (.read 23 (.push 20 b) (.push 20 b) (if b then .push 23 true else .push 22 true))

theorem blockReaderStep_done (b : Bool) (s : Stacks) (h : s 22 = [true]) :
    (blockReaderStep b).exec s = update s 21 (b::s 21) := by
  simp [blockReaderStep,exec,h]
  funext j
  by_cases hj : j = 22
  · subst j; simp [h]
  simp [update_apply,hj]

theorem blockReaderStep_marker (s : Stacks) (hd : s 22 = []) (hp : s 23 = []) :
    (blockReaderStep true).exec s = update s 23 [true] := by
  simp [blockReaderStep,exec,hd,hp]

theorem blockReaderStep_stop (s : Stacks) (hd : s 22 = []) (hp : s 23 = []) :
    (blockReaderStep false).exec s = update s 22 [true] := by
  simp [blockReaderStep,exec,hd,hp]

theorem blockReaderStep_data (b : Bool) (s : Stacks) (hd : s 22 = []) (hp : s 23 = [true]) :
    (blockReaderStep b).exec s = update (update s 23 []) 20 (b::s 20) := by
  simp [blockReaderStep,exec,hd,hp]

theorem blockReaderStep_cost (b : Bool) (s : Stacks) :
    (blockReaderStep b).cost s ≤ 3 := by
  simp only [blockReaderStep,cost]
  cases h : s 22 with
  | nil =>
    simp only [h]
    cases h' : s 23 with
    | nil => cases b <;> simp [h',cost]
    | cons a as => cases a <;> simp [h',cost]
  | cons a as => cases a <;> simp [h,cost]

theorem blockReader_tail (tail : List Bool) : ∀ (s : Stacks),
    s 19 = tail → s 22 = [true] →
    loopExec 19 (fun b => (blockReaderStep b).exec) tail s =
      update (update s 19 []) 21 (tail.reverse ++ s 21) := by
  induction tail with
  | nil =>
    intro s hs hd
    simp only [loopExec_nil,List.reverse_nil,List.nil_append,update_eq_self]
    rw [←hs,update_eq_self,update_eq_self]
  | cons b tail ih =>
    intro s hs hd
    rw [loopExec_cons,blockReaderStep_done b _ (by simpa using hd)]
    rw [ih _ (by simp) (by simpa using hd)]
    funext j
    by_cases h19 : j = 19
    · subst j; simp
    by_cases h21 : j = 21
    · subst j; simp [List.reverse_cons,List.append_assoc]
    simp [update_of_ne h19,update_of_ne h21]

theorem blockReader_block (xs tail : List Bool) : ∀ (s : Stacks),
    s 19 = ECDLP.L61.block xs ++ tail → s 22 = [] → s 23 = [] →
    loopExec 19 (fun b => (blockReaderStep b).exec) (ECDLP.L61.block xs ++ tail) s =
      update (update (update (update s 19 []) 20 (xs.reverse ++ s 20))
        21 (tail.reverse ++ s 21)) 22 [true] := by
  induction xs with
  | nil =>
    intro s hs hd hp
    simp only [ECDLP.L61.block,List.flatMap_nil,List.nil_append,List.cons_append,List.reverse_nil] at *
    rw [loopExec_cons,blockReaderStep_stop _ (by simpa using hd) (by simpa using hp)]
    rw [blockReader_tail _ _ (by simp) (by simp)]
    funext j
    by_cases h19 : j = 19
    · subst j; simp
    by_cases h20 : j = 20
    · subst j; simp
    by_cases h21 : j = 21
    · subst j; simp
    by_cases h22 : j = 22
    · subst j; simp
    simp [update_of_ne h19,update_of_ne h20,update_of_ne h21,update_of_ne h22]
  | cons b xs ih =>
    intro s hs hd hp
    rw [ECDLP.L61.block_cons',List.cons_append,List.cons_append,loopExec_cons]
    rw [blockReaderStep_marker _ (by simpa using hd) (by simpa using hp),loopExec_cons]
    rw [blockReaderStep_data b _ (by simpa using hd) (by simp)]
    rw [ih _ (by simp) (by simpa using hd) (by simp)]
    funext j
    by_cases h19 : j = 19
    · subst j; simp
    by_cases h20 : j = 20
    · subst j; simp [List.reverse_cons,List.append_assoc]
    by_cases h21 : j = 21
    · subst j; simp
    by_cases h22 : j = 22
    · subst j; simp
    by_cases h23 : j = 23
    · subst j; simp [hp]
    simp [update_of_ne h19,update_of_ne h20,update_of_ne h21,update_of_ne h22,update_of_ne h23]

def scanRuntimeBlock : SProg := .loop 19 (blockReaderStep true) (blockReaderStep false)

theorem scanRuntimeBlock_exec (xs tail : List Bool) (s : Stacks)
    (hs : s 19 = ECDLP.L61.block xs ++ tail) (hd : s 22 = []) (hp : s 23 = []) :
    scanRuntimeBlock.exec s =
      update (update (update (update s 19 []) 20 (xs.reverse ++ s 20))
        21 (tail.reverse ++ s 21)) 22 [true] := by
  rw [scanRuntimeBlock,exec_loop,hs]
  have hf : (fun b => bif b then (blockReaderStep true).exec else (blockReaderStep false).exec) =
      (fun b => (blockReaderStep b).exec) := by funext b; cases b <;> rfl
  rw [hf]
  exact blockReader_block xs tail s hs hd hp

theorem scanRuntimeBlock_cost (s : Stacks) :
    scanRuntimeBlock.cost s ≤ 4*(s 19).length+1 := by
  apply loopCost_le
  intro b t
  cases b <;> exact blockReaderStep_cost _ t

def readRuntimeBlock : SProg := .seq scanRuntimeBlock
  (.seq (move 20 24) (.seq (move 21 19) (clear 22)))

theorem readRuntimeBlock_exec (xs tail : List Bool) (s : Stacks)
    (hs : s 19 = ECDLP.L61.block xs ++ tail)
    (hz : ∀ i ∈ [20,21,22,23,24], s i = []) :
    readRuntimeBlock.exec s = update (update s 19 tail) 24 xs := by
  rw [readRuntimeBlock,exec_seq,scanRuntimeBlock_exec xs tail s hs
    (hz 22 (by simp)) (hz 23 (by simp)),exec_seq,exec_move (by decide),
    exec_seq,exec_move (by decide),exec_clear]
  have h20 := hz 20 (by simp)
  have h21 := hz 21 (by simp)
  have h22 := hz 22 (by simp)
  have h24 := hz 24 (by simp)
  funext j
  by_cases h19j : j = 19
  · subst j; simp [h21]
  by_cases h20j : j = 20
  · subst j; simp [h20]
  by_cases h21j : j = 21
  · subst j; simp [h21]
  by_cases h22j : j = 22
  · subst j; simp [h22]
  by_cases h24j : j = 24
  · subst j; simp [h20,h24]
  simp [update_of_ne h19j,update_of_ne h20j,update_of_ne h21j,update_of_ne h22j,update_of_ne h24j]

theorem readRuntimeBlock_cost (xs tail : List Bool) (s : Stacks)
    (hs : s 19 = ECDLP.L61.block xs ++ tail)
    (hz : ∀ i ∈ [20,21,22,23,24], s i = []) :
    readRuntimeBlock.cost s ≤ 4*(s 19).length+2*xs.length+2*tail.length+5 := by
  have hc := scanRuntimeBlock_cost s
  rw [readRuntimeBlock,cost_seq,scanRuntimeBlock_exec xs tail s hs
    (hz 22 (by simp)) (hz 23 (by simp)),cost_seq,cost_move 20 24 (by decide),
    exec_move (by decide),cost_seq,cost_move 21 19 (by decide),exec_move (by decide),cost_clear]
  simp only [update_self,update_of_ne (show (20:ℕ) ≠ 22 by decide),
    update_of_ne (show (20:ℕ) ≠ 21 by decide),
    update_of_ne (show (21:ℕ) ≠ 24 by decide),update_of_ne (show (21:ℕ) ≠ 20 by decide),
    update_of_ne (show (21:ℕ) ≠ 22 by decide),
    update_of_ne (show (22:ℕ) ≠ 19 by decide),update_of_ne (show (22:ℕ) ≠ 21 by decide),
    update_of_ne (show (22:ℕ) ≠ 24 by decide),update_of_ne (show (22:ℕ) ≠ 20 by decide),
    hz 20 (by simp),hz 21 (by simp),List.append_nil,List.length_reverse,List.length_cons,List.length_nil]
  omega

theorem readRuntimeBlock_wf : readRuntimeBlock.WF = true := by decide

theorem readRuntimeBlock_stacks : readRuntimeBlock.StacksBelow 25 = true := by decide

end Factoring.Aux.SProg
