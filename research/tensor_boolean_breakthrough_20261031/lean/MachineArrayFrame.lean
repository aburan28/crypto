import FactoringAux.Copied.PlibLogic

/-! Generic array preservation above the command array footprint; upstream candidate. -/

namespace Factoring.Aux.Copied.PLib.Cmd
theorem mem_war_lt_narrs (c : Cmd) (a : ℕ) (ha : a ∈ c.war) : a < c.narrs := by
  induction c generalizing a <;> simp_all [war, narrs]
  all_goals aesop (add safe (by omega))

theorem run_ar_frame_of_narrs_le (c : Cmd) (st : St) (a : ℕ) (ha : c.narrs ≤ a) :
    (Cmd.run c st).1.ar a = st.ar a := by
  apply run_ar_frame
  intro hm
  exact Nat.not_lt_of_ge ha (mem_war_lt_narrs c a hm)
end Factoring.Aux.Copied.PLib.Cmd
