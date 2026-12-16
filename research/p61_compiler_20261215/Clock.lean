import ECDLP.L77_Run
import Simulation

namespace CostBridge
open Turing Function ECDLP.L77 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.SProg
  Factoring.Aux.Sim

/-- Once a halted configuration is present, one more step gives the absent
configuration, which is fixed by all further iterations. -/
theorem beforeHalt {m : FinTM2} {c y : m.Cfg} {out : List (m.Γ m.k₁)} {t u : ℕ}
    (halt : (flip Option.bind m.step)^[u] (some c) = some (haltList m out))
    (present : (flip Option.bind m.step)^[t] (some c) = some y) : t ≤ u := by
  by_contra h
  obtain ⟨i, rfl⟩ := Nat.exists_eq_add_of_le (show u + 1 ≤ t by omega)
  have gone : (flip Option.bind m.step)^[u + 1] (some c) = none := by
    rw [iterate_succ_apply', halt]
    rfl
  have fixed : flip Option.bind m.step none = none := rfl
  rw [Nat.add_comm, iterate_add_apply, gone, iterate_fixed fixed] at present
  contradiction

/-- The six input pieces of the recoding machine, with five separators. -/
def wire (l0 l1 l2 l3 l4 π : List Bool) : List (Option Bool) :=
  l0.map some ++ none :: (l1.map some ++ none :: (l2.map some ++ none ::
    (l3.map some ++ none :: (l4.map some ++ none :: π.map some))))

/-- On the input of run_all, every observation of a halted configuration
has the same index, even when its purported output is unspecified. -/
theorem haltIndex (R : SProg) {nK : ℕ} (hK : 0 < nK)
    (hst : R.StacksBelow nK = true) (hwf : R.WF = true)
    {a1 a2 : ℕ} (h1 : a1 < nK) (h2 : a2 < nK) (hne : a1 ≠ a2)
    (l0 l1 l2 l3 l4 π : List Bool) (s0 : Stacks)
    (hs0 : s0 = s0Of a1 a2 (codeB l0 ++ codeB l1 ++ codeB l2 ++ codeB l3 ++ codeB l4).reverse
      (π.flatMap fun b => [true, b]).reverse)
    {out : List Bool} (hexec : R.exec s0 = initStacks out)
    {answer : List Bool} {u : ℕ}
    (hu : let m := tmRec R hK ⟨a1, h1⟩ ⟨a2, h2⟩
          (flip Option.bind m.step)^[u] (some (initList m (wire l0 l1 l2 l3 l4 π))) =
            some (haltList m answer)) :
    u = (wire l0 l1 l2 l3 l4 π).length + 2 + R.cost s0 := by
  have h := run_all R hK hst hwf h1 h2 hne l0 l1 l2 l3 l4 π out s0 hs0 hexec
  have eq := Nat.le_antisymm (beforeHalt h hu) (beforeHalt hu h)
  rw [eq]
  simp only [wire, List.length_append, List.length_cons, List.length_map]
  omega

/-- A recoder followed by the full program simulator. The lower bound
retains the input phase, the halt instruction and the exact recoder cost.
The simulator itself supplies its output invariant. -/
theorem clock (p : Program) (Q : SProg) {nK : ℕ} (hK : 0 < nK)
    (hst : (Q.seq (fullP p)).StacksBelow nK = true) (hwf : (Q.seq (fullP p)).WF = true)
    {a1 a2 : ℕ} (h1 : a1 < nK) (h2 : a2 < nK) (hne : a1 ≠ a2)
    (l0 l1 l2 l3 l4 π xs : List Bool) (s0 : Stacks)
    (hs0 : s0 = s0Of a1 a2 (codeB l0 ++ codeB l1 ++ codeB l2 ++ codeB l3 ++ codeB l4).reverse
      (π.flatMap fun b => [true, b]).reverse)
    (hQ : Q.exec s0 = initStacks xs) {answer : List Bool} {u : ℕ}
    (hu : let m := tmRec (Q.seq (fullP p)) hK ⟨a1, h1⟩ ⟨a2, h2⟩
          (flip Option.bind m.step)^[u] (some (initList m (wire l0 l1 l2 l3 l4 π))) =
            some (haltList m answer)) :
    (wire l0 l1 l2 l3 l4 π).length + 2 + Q.cost s0 + fee p (startingMemory xs) ≤ u := by
  have hexec : (Q.seq (fullP p)).exec s0 =
      initStacks (PLib.outOf (Program.run p (startingMemory xs)).1) := by
    rw [exec_seq, hQ]
    exact (fullP_spec p xs).1
  rw [haltIndex _ hK hst hwf h1 h2 hne l0 l1 l2 l3 l4 π s0 hs0 hexec hu,
    cost_seq, hQ, ← Nat.add_assoc]
  exact Nat.add_le_add_left (run p xs) _

end CostBridge

#print axioms CostBridge.beforeHalt
#print axioms CostBridge.haltIndex
#print axioms CostBridge.clock
