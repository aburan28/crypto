import Charge
import Atomic
import Less
import FactoringAux.Simulate.Main

namespace CostBridge
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.SProg Factoring.Aux.Sim Function

/-- All high stacks are empty at the top, and the simulator restores them.
We never need to follow an internal loop body to get this lower bound. -/
def Free (s : Stacks) : Prop := ∀ i, 16 ≤ i → s i = []

theorem Free.replace {s : Stacks} (h : Free s) (bs : List ℕ) :
    Free (update s mMEM (enc bs)) := by
  intro i hi
  rw [update_of_ne (by omega)]
  exact h i hi

/-- Retain the simulator's actual cost, using sim_ok only to recover
the memory representation between two successive instructions. -/
theorem control (p : Program) (k : ℕ) {s : Stacks} {σ : Memory} {Λ V M : ℕ}
    (hk : 16 ≤ k) (init : Pre s σ Λ V) (hf : Free s)
    (budget : V + (Program.run p σ).2 ≤ M) (space : lits p + M + 1 ≤ Λ) :
    fee p σ ≤ (sim p k).cost s := by
  induction p generalizing k s σ V with
  | incr d =>
    rw [lits] at space
    exact increment d k init (by omega)
  | seq p q left right =>
    rw [lits] at space
    simp only [Aux.run_seq] at budget
    have r := sim_ok p k hk s σ Λ M V init (by omega) (by omega)
      (fun i hlo _ => hf i (by omega))
    obtain ⟨bs, exitState, good, _⟩ := r
    have first := left k hk init hf (by omega) (by omega)
    have next : Pre (update s mMEM (enc bs)) (Program.run p σ).1 Λ
        (V + (Program.run p σ).2) := by
      obtain ⟨_, _, _, clean, vals⟩ := init
      exact ⟨bs, by simp, good, clean.update_mem _, Aux.run_val_le p σ V vals⟩
    have second := right (k + 2 * nl p) (by omega) next (hf.replace bs) (by omega) (by omega)
    rw [fee, sim, cost_seq, exitState]
    exact Nat.add_le_add first second
  | ifZero a t e yes no =>
    rw [lits] at space
    obtain ⟨bs, good, br⟩ := zero a t e k init (by omega)
    have next := init.update_mem good
    rw [fee]
    refine le_trans ?_ br
    by_cases ha : σ a = 0
    · simp only [Aux.run_ifZero, ite_eq_left ha] at budget ⊢
      exact yes k hk next (hf.replace bs) (by omega) (by omega)
    · simp only [Aux.run_ifZero, ite_eq_right ha] at budget ⊢
      exact no _ (by omega) next (hf.replace bs) (by omega) (by omega)
  | ifLt a b t e yes no =>
    rw [lits] at space
    obtain ⟨bs, good, br⟩ := less a b t e k init (by omega) (by omega)
    have next := init.update_mem good
    rw [fee]
    refine le_trans ?_ br
    by_cases hab : σ a < σ b
    · simp only [Aux.run_ifLt, ite_eq_left hab] at budget ⊢
      exact yes k hk next (hf.replace bs) (by omega) (by omega)
    · simp only [Aux.run_ifLt, ite_eq_right hab] at budget ⊢
      exact no _ (by omega) next (hf.replace bs) (by omega) (by omega)
  | _ => exact Nat.zero_le _

/-- Discharge all execution budgets and memory preconditions at the
actual input. Nothing about how the program got its answer is assumed. -/
theorem run (p : Program) (xs : List Bool) :
    fee p (startingMemory xs) ≤ (fullP p).cost (initStacks xs) := by
  let M := xs.length + (Program.run p (startingMemory xs)).2
  let Λ := lits p + M + 1
  let s := update (fun _ => []) mMEM (enc (startBlocks xs))
  have init : Pre s (startingMemory xs) Λ xs.length := by
    refine ⟨startBlocks xs, by simp [s], startBlocks_good xs Λ ?_, ?_, startBlocks_le xs⟩
    · unfold Λ M
      omega
    · intro i lo _
      simp [s, show i ≠ 1 by omega]
  have free : Free s := by
    intro i lo
    simp [s, show i ≠ 1 by omega]
  have charged := control p 16 (M := M) le_rfl init free le_rfl le_rfl
  rw [fullP, cost_seqs_cons, cost_seqs_cons, (inP_spec xs).1]
  exact charged.trans ((Nat.le_add_right _ _).trans (Nat.le_add_left _ _))

end CostBridge

#print axioms CostBridge.Free.replace
#print axioms CostBridge.control
#print axioms CostBridge.run
