import Charge
import FactoringAux.Copied.PlibTop

namespace CostBridge
open Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- Charge literal assignments outside loops and calls. Every command still
affects the state used to select later branches. -/
def sourceFee : Cmd → St → ℕ
  | .setK _ k, _ => k * (k + 3)
  | .seq p q, st => sourceFee p st + sourceFee q (Cmd.run p st).1
  | .ifLt a b t e, st => if st.sc a < st.sc b then sourceFee t st else sourceFee e st
  | .ifZero a t e, st => if st.sc a = 0 then sourceFee t st else sourceFee e st
  | _, _ => 0

/-- The layout puts the same values in the registers tested by the compiled
branches. For a sequence, use the state part of compiler correctness at the
boundary between the two commands. -/
theorem compileFee (s : Cmd) {L : Lay} {st : St} {σ : Memory} {V : ℕ}
    (hr : L.Rel st σ) (hb : st.Bnd V) (hv : s.nvars ≤ L.nv) (ha : s.narrs ≤ L.na) :
    sourceFee s st ≤ fee (compile L s) σ := by
  induction s generalizing st σ V with
  | setK x k => rw [sourceFee, compile, literal]
  | seq p q ihp ihq =>
    simp only [Cmd.nvars, Cmd.narrs, max_le_iff] at hv ha
    have hp := hb.mono (Nat.le_add_right V p.kmax)
    have hk := Nat.le_add_left p.kmax V
    have rel := (comp_ok L p st σ _ _ hr hp hk hv.1 ha.1 le_rfl).1
    have bound := Cmd.run_bnd p st _ hp hk
    rw [sourceFee, compile, fee]
    exact Nat.add_le_add (ihp hr hb hv.1 ha.1) (ihq rel bound hv.2 ha.2)
  | ifLt x y t e iht ihe =>
    simp only [Cmd.nvars, Cmd.narrs, max_le_iff] at hv ha
    rw [sourceFee, compile, fee, hr.1 x (by omega), hr.1 y (by omega)]
    split
    · exact iht hr hb hv.2.1 ha.1
    · exact ihe hr hb hv.2.2 ha.2
  | ifZero x t e iht ihe =>
    simp only [Cmd.nvars, Cmd.narrs, max_le_iff] at hv ha
    rw [sourceFee, compile, fee, hr.1 x (by omega)]
    split
    · exact iht hr hb hv.2.1 ha.1
    · exact ihe hr hb hv.2.2 ha.2
  | _ => exact Nat.zero_le _

/-- The wrapper runs the prologue before the body. The charges for the
prologue and epilogue can both be dropped from a lower bound. -/
theorem wrapper (s : Cmd) (out : ℕ) (xs : List Bool) :
    sourceFee s (St.init xs) ≤ fee (wrapFn s out) (startingMemory xs) := by
  have hr := (run_pro (layOf s out) (layOf_nv s out) (by simp [layOf]) xs).1
  have body := compileFee s hr (bnd_init xs) (by simp [layOf]) (by simp [layOf]; omega)
  rw [wrapFn, fee, fee]
  exact body.trans ((Nat.le_add_right _ _).trans (Nat.le_add_left _ _))

end CostBridge

#print axioms CostBridge.compileFee
#print axioms CostBridge.wrapper
