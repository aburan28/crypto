import FactoringAux.Copied.PlibLogic

/-! Generic scalar frame above the existing command register bound; upstream candidate. -/

namespace Factoring.Aux.Copied.PLib.Cmd
/-- Every written scalar lies below the existing syntactic register bound. -/
theorem mem_wsc_lt_nvars (c : Cmd) (x : ℕ) (hx : x ∈ c.wsc) : x < c.nvars := by
  induction c generalizing x <;> simp_all [wsc, nvars]
  all_goals aesop (add safe (by omega))

/-- Apply the existing frame law to a register above the command's footprint. -/
theorem run_sc_frame_of_nvars_le (c : Cmd) (st : St) (x : ℕ) (hx : c.nvars ≤ x) :
    (Cmd.run c st).1.sc x = st.sc x := by
  apply run_sc_frame
  intro hm
  exact Nat.not_lt_of_ge hx (mem_wsc_lt_nvars c x hm)
end Factoring.Aux.Copied.PLib.Cmd
