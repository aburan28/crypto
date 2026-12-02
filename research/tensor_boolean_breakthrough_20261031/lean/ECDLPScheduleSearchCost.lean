import ECDLPScheduledSimulationCost
import FactoringAux.UniCostSetup

namespace Factoring.Aux
/-- Bound the actual level-search accumulator, including every rejected step. -/
theorem Kb_ellStep_iter_le (n j : Nat) :
    Kb K0u (iterF (ellStep n) 0 j) ≤ 48+n := by
  rcases (ell_inv n j).1 with h | h
  · rw [h]
    change 48 ≤ 48+n
    omega
  · have hp : Kb K0u (iterF (ellStep n) 0 j) ≤
        Kb K0u (iterF (ellStep n) 0 j)^40 := Nat.le_self_pow (by norm_num) _
    omega

/-- Every tested next-level threshold has a fixed polynomial value envelope. -/
theorem ellStep_threshold_le (n j : Nat) :
    Kb K0u (iterF (ellStep n) 0 j+1)^40 ≤ 9^40*(48+n)^640 := by
  have hb := Kb_ellStep_iter_le n j
  calc
    _ = (9*Kb K0u (iterF (ellStep n) 0 j)^16)^40 := by rw [Kb_succ]
    _ ≤ (9*(48+n)^16)^40 := Nat.pow_le_pow_left
      (Nat.mul_le_mul_left 9 (Nat.pow_le_pow_left hb 16)) 40
    _ = _ := by simp only [mul_pow, ← pow_mul]

/-- Actual existing level-search expression cost, including rejected tests.
The bound is a fixed polynomial in n; other schedule arithmetic is excluded. -/
theorem ellE_cost_polynomial (n : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = n) :
    Ex.cost σ A ellE ≤ (64*((2*n+1+9^40*(48+n)^640)+1)^3)^100 := by
  let V := 2*n+1+9^40*(48+n)^640
  have hl := ellOf_le n
  have ht : Kb K0u (ellOf n+1)^40 ≤ 9^40*(48+n)^640 := by
    simpa only [ellOf] using ellStep_threshold_le n n
  have hb : Ex.Bdd V σ A ellE := UCost.ellE_bdd h0
    (by dsimp [V]; omega) (by dsimp [V]; omega) (by dsimp [V]; omega)
  have hx : 1 ≤ 64*(V+1)^3 := by
    have := Nat.one_le_pow 3 (V+1) (by omega)
    omega
  exact (Ex.cost_le_of_Bdd A ellE σ hb).trans
    (Nat.pow_le_pow_right hx UCost.dp_ellE)
end Factoring.Aux

namespace Factoring.Aux.UCost
open Factoring.Aux.Copied Factoring.Aux.Copied.PLib Ex Uni SB
/-- Cost of the actual first two setup commands; both searches are charged. -/
theorem setup_search_prefix_cost (st : St) :
    (Cmd.run (.seq (cset sE 11) (cset ellE 307)) st).2 ≤
      2*PB (16*st.sc 0+64+9^40*(48+st.sc 0)^640)+1 := by
  let n := st.sc 0
  let V := 16*n+64+9^40*(48+n)^640
  have hW : V ≤ Wv V := le_Wv
  have hℓ := ellOf_le n
  have hnV : n ≤ V := by dsimp only [V]; omega
  have hellV : ellOf n+1 ≤ V := by dsimp only [V]; omega
  have hscale : 16*n+4 ≤ V := by dsimp only [V]; omega
  have hkb : Kb K0u (ellOf n+1)^40 ≤ V := by
    have h : Kb K0u (ellOf n+1)^40 ≤ 9^40*(48+n)^640 := by
      simpa only [ellOf] using ellStep_threshold_le n n
    dsimp [V]
    omega
  obtain ⟨v1, a1, k1⟩ := vw_cset (e := sE)
    (by simp [sE, pow2, VB]) (show 11 < 1000 by norm_num) st
  set e1 := (Cmd.run (cset sE 11) st).1
  have k1' : (Cmd.run (cset sE 11) st).2 ≤ PB V :=
    le_trans k1 (cost_le_PB (V := V) (sE_bdd (by
      rw [vw_lt (by norm_num)]
      change 16*n+4 ≤ Wv V
      exact hscale.trans hW)) (le_trans dpT_sE (by norm_num)))
  obtain ⟨v2, a2, k2⟩ := vw_cset (e := ellE)
    (by simp [ellE, kbE, powE, VB]) (show 307 < 1000 by norm_num) e1
  have z1 : vw e1 0 = n := by
    rw [v1, Function.update_of_ne (by norm_num), vw_lt (show 0 < 1000 by norm_num)]
  have k2' : (Cmd.run (cset ellE 307) e1).2 ≤ PB V :=
    le_trans k2 (cost_le_PB (ellE_bdd (n := n) z1
      (hnV.trans hW) (hellV.trans hW)
      (hkb.trans hW)) dp_ellE)
  change _ ≤ 2*PB V+1
  rw [two_mul]
  exact seq_le k1' k2'
end Factoring.Aux.UCost

namespace Factoring.Aux.UCost
open Factoring.Aux.Copied Factoring.Aux.Copied.PLib Ex Uni SB
/-- Correct scale/level outputs and source cost of the original setup prefix. -/
theorem setup_search_prefix_spec (st : St) :
    let res := Cmd.run (.seq (cset sE 11) (cset ellE 307)) st
    res.1.sc 0 = st.sc 0 ∧ res.1.sc 11 = sOf (st.sc 0) ∧
    res.1.sc 307 = ellOf (st.sc 0) ∧ res.1.ar = st.ar ∧
    res.2 ≤ 2*PB (16*st.sc 0+64+9^40*(48+st.sc 0)^640)+1 := by
  obtain ⟨v1, a1, k1⟩ := vw_cset (e := sE)
    (by simp [sE, pow2, VB]) (show 11 < 1000 by norm_num) st
  let e1 := (Cmd.run (cset sE 11) st).1
  obtain ⟨v2, a2, k2⟩ := vw_cset (e := ellE)
    (by simp [ellE, kbE, powE, VB]) (show 307 < 1000 by norm_num) e1
  let e2 := (Cmd.run (cset ellE 307) e1).1
  have v0 : vw e1 0 = st.sc 0 := by
    rw [v1, Function.update_of_ne (by norm_num), vw_lt (show 0 < 1000 by norm_num)]
  have v11 : vw e1 11 = sOf (st.sc 0) := by
    rw [v1, Function.update_self, eval_sE, vw_lt (show 0 < 1000 by norm_num)]
  have h0 : vw e2 0 = st.sc 0 := by
    rw [v2, Function.update_of_ne (by norm_num), v0]
  have h11 : vw e2 11 = sOf (st.sc 0) := by
    rw [v2, Function.update_of_ne (by norm_num), v11]
  have h307 : vw e2 307 = ellOf (st.sc 0) := by
    rw [v2, Function.update_self, eval_ellE, v0]
  refine ⟨?_, ?_, ?_, a2.trans a1, setup_search_prefix_cost st⟩
  · exact (vw_lt (s := e2) (by norm_num : 0 < 1000)).symm.trans h0
  · exact (vw_lt (s := e2) (by norm_num : 11 < 1000)).symm.trans h11
  · exact (vw_lt (s := e2) (by norm_num : 307 < 1000)).symm.trans h307
end Factoring.Aux.UCost
