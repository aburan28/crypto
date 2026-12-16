import FactoringAux.Simulate.Correct

namespace CostBridge

open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.SProg Factoring.Aux.Sim Function

/-- The branch actually taken contributes its own cost. The two gets can change
the memory encoding. Follow the comparison in FactoringAux/Simulate/Branch.lean
(ifLt_post, lines 117–180 at d1deb5abe008e981206ed58cbd83012b6afc3740). -/
theorem less (a b : ℕ) (t e : Program) (k : ℕ) {s : Stacks} {σ : Memory} {Λ V : ℕ}
    (h : Pre s σ Λ V) (ha : a < Λ) (hb : b < Λ) :
    ∃ bs, Good bs σ Λ ∧
      (if σ a < σ b then (sim t k).cost (update s mMEM (enc bs))
       else (sim e (k + 2 * nl t)).cost (update s mMEM (enc bs))) ≤
        (sim (.ifLt a b t e) k).cost s := by
  obtain ⟨bs, hm, hg, hc, hv⟩ := h
  obtain ⟨u, gu, eu, _⟩ := get_spec a mA (.inl rfl) s σ bs Λ V hm hg hv ha hc
  obtain ⟨v, gv, ev, _⟩ := get_spec b mB (.inr rfl) (update s mMEM (enc u)) σ u Λ V
    (update_self ..) gu hv hb (hc.update_mem _)
  refine ⟨v, gv, ?_⟩
  let r := update s mMEM (enc v)
  have clean : Clean r := hc.update_mem _
  have ca : r mA = [] := clean _ (by decide) (by decide)
  have cb : r mB = [] := clean _ (by decide) (by decide)
  have cf : r mF = [] := clean _ (by decide) (by decide)
  let w := update (update r mB (rep (σ b))) mA (rep (σ a))
  have loaded : (Sim.get b mB).exec ((Sim.get a mA).exec s) = w := by
    rw [eu, exec_update _ _ _ (get_uses_A b), ev, update_idem]
  have cmp := cmp_spec (σ a) (σ b) 0 w (by simp [w]) (by simp [w, cf])
  have after : (loop mA cmpBody cmpBody).exec w =
      update (update r mB (rep (σ b - σ a))) mF (rep (σ a - σ b)) := by
    rw [exec_loop_fold cmpBody_uses cmpBody_uses, show w mA = rep (σ a) from update_self ..,
      cmp.1, Nat.zero_add]
    unfold w
    rw [update_comm (show mA ≠ mB by decide), update_idem,
      update_comm (show mA ≠ mF by decide), update_idem]
    exact update_eq_self_iff.mpr (by simp [ca])
  rw [sim, cost_seqs_cons, cost_seqs_cons, cost_seqs_cons, cost_seqs_cons,
    cost_seqs_nil, Nat.add_zero, loaded, after]
  apply Nat.le_add_left_of_le
  apply Nat.le_add_left_of_le
  apply Nat.le_add_left_of_le
  have restoreB : update r mB [] = r := update_eq_self_iff.mpr cb.symm
  have restoreF : update r mF [] = r := update_eq_self_iff.mpr cf.symm
  by_cases lt : σ a < σ b
  · have head : update (update r mB (rep (σ b - σ a))) mF (rep (σ a - σ b)) mB =
        true :: rep (σ b - σ a - 1) := by simp [rep_ne_nil (Nat.sub_pos_of_lt lt)]
    rw [ite_eq_left lt, cost_read_true head, cost_seq]
    apply Nat.le_add_left_of_le
    apply Nat.le_add_left_of_le
    rw [exec_clear, update_idem,
      Nat.sub_eq_zero_of_le lt.le, rep_zero, update_comm (show mF ≠ mB by decide),
      update_idem, restoreB, restoreF]
  · have empty : update (update r mB (rep (σ b - σ a))) mF (rep (σ a - σ b)) mB = [] := by
      simp [Nat.sub_eq_zero_of_le (Nat.le_of_not_lt lt)]
    rw [ite_eq_right lt, cost_read_nil empty, cost_seq]
    apply Nat.le_add_left_of_le
    apply Nat.le_add_left_of_le
    rw [exec_clear, update_idem,
      Nat.sub_eq_zero_of_le (Nat.le_of_not_lt lt), rep_zero,
      restoreB, restoreF]

#print axioms less

end CostBridge
