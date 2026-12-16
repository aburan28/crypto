import FactoringAux.Simulate.Correct

namespace CostBridge
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.SProg Factoring.Aux.Sim Function

/-- Get leaves σ d marks. The push and subsequent move cost 2*(σ d)+4
even when fetching and writing the register are priced at zero. -/
theorem increment (d k : ℕ) {s : Stacks} {σ : Memory} {Λ V : ℕ}
    (h : Pre s σ Λ V) (hd : d < Λ) :
    2 * σ d + 4 ≤ (sim (.incr d) k).cost s := by
  obtain ⟨mem, hm, hg, hc, hv⟩ := h
  obtain ⟨_, _, fetch, _⟩ := get_spec d mA (.inl rfl) s σ mem Λ V hm hg hv hd hc
  rw [sim, simIncr, cost_seqs_cons, cost_seqs_cons, cost_seqs_cons,
      cost_push, cost_move _ _ (by decide)]
  simp only [exec_push, update_self, List.length_cons, fetch, length_rep]
  omega

/-- The scratch stack holding the test operand is empty on entry to
the selected child. The representation of register memory may change. -/
theorem zero (a : ℕ) (t e : Program) (k : ℕ) {s : Stacks} {σ : Memory} {Λ V : ℕ}
    (h : Pre s σ Λ V) (ha : a < Λ) :
    ∃ bs, Good bs σ Λ ∧
      (if σ a = 0 then (sim t k).cost (update s mMEM (enc bs))
       else (sim e (k + 2 * nl t)).cost (update s mMEM (enc bs))) ≤
      (sim (.ifZero a t e) k).cost s := by
  obtain ⟨mem, hm, hg, hc, hv⟩ := h
  obtain ⟨bs, good, fetch, _⟩ := get_spec a mA (.inl rfl) s σ mem Λ V hm hg hv ha hc
  refine ⟨bs, good, ?_⟩
  have clean : update s mMEM (enc bs) mA = [] := by
    rw [update_of_ne (by decide : mA ≠ mMEM)]
    exact hc mA (by decide) (by decide)
  let S := update s mMEM (enc bs)
  have erase : update S mA [] = S := by
    exact (congrArg (update S mA) clean.symm).trans (update_eq_self _ _)
  rw [sim, cost_seqs_cons, cost_seqs_cons, cost_seqs_nil, fetch]
  by_cases eq : σ a = 0
  · rw [ite_eq_left eq, eq, show rep 0 = [] from rfl, erase, cost_read_nil clean]
    omega
  · have top : update S mA (rep (σ a)) mA = true :: rep (σ a - 1) := by
      rw [update_self, rep_ne_nil (Nat.pos_of_ne_zero eq)]
    rw [ite_eq_right eq, cost_read_true top, cost_seq, exec_clear, update_idem, update_idem, erase]
    dsimp only [S]
    omega

end CostBridge
#print axioms CostBridge.increment
#print axioms CostBridge.zero
