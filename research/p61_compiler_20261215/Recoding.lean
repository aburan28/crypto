import Clock
import ECDLP.L77_Q

namespace CostBridge
open Turing Function ECDLP.L77 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.SProg
  Factoring.Aux.Sim

/-- Six arbitrary strings so that no coordinate or curve oracle is needed. -/
structure Input where
  a : List Bool
  b : List Bool
  c : List Bool
  d : List Bool
  e : List Bool
  tail : List Bool

def Input.raw (x : Input) := wire x.a x.b x.c x.d x.e x.tail

def Input.values (x : Input) : List Bool :=
  codeB x.a ++ codeB x.b ++ codeB x.c ++ codeB x.d ++ codeB x.e

def Input.bits (x : Input) := x.tail.flatMap fun b => [true, b]

def Input.inner (x : Input) := x.bits ++ false :: x.values

def whole (p : Program) := (Qprog (nK p) (nK p + 1)).seq (fullP p)

def machine (p : Program) :=
  tmRec (whole p) (nK := nK p+2) (by omega) ⟨nK p, by omega⟩ ⟨nK p+1, by omega⟩

def Ends (p : Program) (x : Input) (u : ℕ) (answer : List Bool) : Prop :=
  let m := machine p
  (flip Option.bind m.step)^[u] (some (initList m x.raw)) = some (haltList m answer)

theorem legal (p : Program) :
    (whole p).StacksBelow (nK p+2) = true ∧ (whole p).WF = true := by
  have h : 16 ≤ nK p := by unfold nK; omega
  have room := stacksBelow_mono (Nat.le_add_right (nK p) 2) _ (fullP_stacks p)
  constructor
  · simp [whole, Qprog, transfer, StacksBelow, room]
  · simp [whole, Qprog, transfer, WF, uses, fullP_wf]
    omega

def initial (p : Program) (x : Input) : Stacks :=
  s0Of (nK p) (nK p+1) x.values.reverse x.bits.reverse

theorem reassemble (p : Program) (x : Input) :
    (Qprog (nK p) (nK p+1)).exec (initial p x) = initStacks x.inner ∧
    (Qprog (nK p) (nK p+1)).cost (initial p x) + 7 = 4*x.raw.length := by
  have h : 16 ≤ nK p := by unfold nK; omega
  have r := exec_Q (nK p) (nK p+1) (by omega) (by omega) (by omega)
    x.values.reverse x.bits.reverse
  change (Qprog _ _).exec (initial p x) = _ ∧ (Qprog _ _).cost (initial p x) = _ at r
  constructor
  · simpa only [Input.inner, List.reverse_reverse] using r.1
  · rw [r.2]
    simp [Input.raw, Input.bits, Input.values, wire, codeB]
    omega

/-- Supply an actual halting witness. The bound below would be vacuous
if the compiled program had no final configuration. -/
theorem reaches (p : Program) (x : Input) :
    ∃ u, Ends p x u (PLib.outOf (Program.run p (startingMemory x.inner)).1) := by
  have h : (whole p).exec (initial p x) =
      initStacks (PLib.outOf (Program.run p (startingMemory x.inner)).1) := by
    rw [whole, exec_seq, (reassemble p x).1]
    exact (fullP_spec p x.inner).1
  exact ⟨_, run_all (whole p) (nK := nK p+2) (by omega) (legal p).1 (legal p).2
    (a1 := nK p) (a2 := nK p+1) (by omega) (by omega) (by omega)
    x.a x.b x.c x.d x.e x.tail _ (initial p x) rfl h⟩

theorem elapsed (p : Program) (x : Input) {u : ℕ} {out : List Bool} (done : Ends p x u out) :
    u + 5 = 5 * x.raw.length + (fullP p).cost (initStacks x.inner) := by
  have h : (whole p).exec (initial p x) =
      initStacks (PLib.outOf (Program.run p (startingMemory x.inner)).1) := by
    rw [whole, exec_seq, (reassemble p x).1]
    exact (fullP_spec p x.inner).1
  have eq := haltIndex (whole p) (nK := nK p+2) (by omega) (legal p).1 (legal p).2
    (a1 := nK p) (a2 := nK p+1) (by omega) (by omega) (by omega)
    x.a x.b x.c x.d x.e x.tail (initial p x) rfl h (answer := out) (u := u) done
  have price := (reassemble p x).2
  rw [whole, cost_seq, (reassemble p x).1] at eq
  unfold Input.raw at *
  omega

end CostBridge
#print axioms CostBridge.legal
#print axioms CostBridge.reassemble
#print axioms CostBridge.reaches
#print axioms CostBridge.elapsed
