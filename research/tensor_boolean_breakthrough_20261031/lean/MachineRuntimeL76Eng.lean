import MachineRuntimeL76OracleSpec
import ECDLP.L104_Eng

/-!
# L104 / Eng: `EngCostF` / `EngValF` (the engine contracts only at `Good` `FrameIn'` states), the oracle with them, the merge, and the engine from `EdgeCoreF`
`EngCostF r eng` : cost bound for `eng` run from a state `s` with `FrameIn' r (redInp x tau) s`, `Good (r+1) x tau` (L92 `oracle_spec'` applies the contract only at such states).
-/
noncomputable section
namespace ECDLP.L104
open ECDLP ECDLP.L61 ECDLP.L51 ECDLP.L65 ECDLP.L70 ECDLP.L71 ECDLP.L76 ECDLP.L77 ECDLP.L78 ECDLP.L87 ECDLP.L60 ECDLP.L80 ECDLP.L92 Factoring.Aux Factoring.Aux.Copied
  Factoring.Aux.Copied.PLib Computability

set_option maxHeartbeats 4000000 in
theorem runtime_oracleF_spec (r S : ℕ) (hS : 1400 ≤ S) (eng : Cmd) (hv : EngVal' r eng) (hc : EngCostF r eng) :
    ∃ Tc : ℕ → ℕ, ESpec (r + 1) (runtimeOraC1 (r + 1) S eng) Tc ∧ ∀ k : ℕ, 1 ≤ k → ∃ C : ℕ, ∀ L, Tc L ≤ C * 2 ^ (L / k) := by
  classical
  have hk := engRateF r eng hc
  choose! C hC using hk
  set A := r + 1 + 6 with hA
  let U : ℕ → ℕ → ℕ := fun k L => PB (r + 1) L + C (A * k) * 2 ^ ((L + 1) / k) + 20
  have hU : ∀ (x : Inst) (st : St) (τ : List Bool), Conf x τ st → ECDLP.L70.Good (r + 1) x τ → ∀ k, 1 ≤ k →
      (Cmd.run (runtimeOraC1 (r + 1) S eng) st).2 ≤ U k (encB x).length := by
    intro x st τ hconf hgood k hk1
    obtain ⟨hF, hcost, -, -⟩ := runtime_pre_frame' r S hS x τ st hconf hgood
    have hrun := run_shift S eng
    generalize hX : Cmd.run (runtimeCheckAt (r + 1)) st = X
    generalize hY : Cmd.run (frameW' S) X.1 = Y
    generalize hZ : Cmd.run (eng.shift S) Y.1 = Z
    have hs2 : Cmd.run (.seq (runtimeCheckAt (r + 1)) (frameW' S)) st = (Y.1, X.2 + Y.2 + 1) := by
      simp only [Cmd.run_seq, hX, hY]
    rw [hs2] at hF hcost
    simp only at hF hcost
    have hZ2 : Z.2 = (Cmd.run eng (unshift S Y.1)).2 := by
      have := (hrun Y.1).2.1
      rw [← hZ]; exact this
    have hlen := len_red_le (r + 1) x τ hgood
    have hadm := adm_red r x τ hgood
    have hAk : 1 ≤ A * k := by nlinarith
    have a2 := hC (A * k) hAk x τ hgood (unshift S Y.1) hF
    have a4 : (redInp x τ).len / (A * k) ≤ ((encB x).length + 1) / k := by
      calc (redInp x τ).len / (A * k) ≤ (A * ((encB x).length + 1)) / (A * k) :=
            Nat.div_le_div_right (by rw [hA]; nlinarith)
        _ = ((encB x).length + 1) / k := Nat.mul_div_mul_left _ _ (by omega)
    have a5 : 2 ^ ((redInp x τ).len / (A * k)) ≤ 2 ^ (((encB x).length + 1) / k) :=
      Nat.pow_le_pow_right (by norm_num) a4
    have a6 := Nat.mul_le_mul_left (C (A * k)) a5
    have hcopy : (Cmd.run (runtimeOraC1 (r + 1) S eng) st).2 = X.2 + (Y.2 + (Z.2 + 1 + 1) + 1) + 1 := by
      simp only [runtimeOraC1, Cmd.run_seq, Cmd.run_copy, hX, hY, hZ]
    show _ ≤ PB (r + 1) (encB x).length + C (A * k) * 2 ^ (((encB x).length + 1) / k) + 20
    rw [hcopy]
    omega
  refine ⟨fun L => ⨅ k : ℕ, U (k + 1) L, ⟨runtimeOraC1_keep (r + 1) S hS eng, fun x st τ hconf hok hgood => ?_⟩, fun k hk1 => ?_⟩
  · refine ⟨?_, ?_⟩
    · obtain ⟨hF, -, -, -⟩ := runtime_pre_frame' r S hS x τ st hconf hgood
      generalize hX : Cmd.run (runtimeCheckAt (r + 1)) st = X
      generalize hY : Cmd.run (frameW' S) X.1 = Y
      generalize hZ : Cmd.run (eng.shift S) Y.1 = Z
      have hs2 : Cmd.run (.seq (runtimeCheckAt (r + 1)) (frameW' S)) st = (Y.1, X.2 + Y.2 + 1) := by
        simp only [Cmd.run_seq, hX, hY]
      rw [hs2] at hF
      simp only at hF
      have h3 : (Cmd.run (runtimeOraC1 (r + 1) S eng) st).1.sc 3 = Z.1.sc (S + 3) := by
        simp only [runtimeOraC1, Cmd.run_seq, Cmd.run_copy, hX, hY, hZ, St.setSc_sc, Function.update_self]
      rw [h3]
      have := (run_shift S eng Y.1).1
      rw [hZ] at this
      have e : Z.1.sc (S + 3) = (unshift S Z.1).sc 3 := rfl
      rw [e, this]
      exact hv x τ hgood _ hF
    · exact le_ciInf fun k => hU x st τ hconf hgood (k + 1) (by omega)
  · obtain ⟨Cp, hCp⟩ := PB_subexp (r + 1) k hk1
    refine ⟨Cp + 2 * C (A * k) + 20, fun L => ?_⟩
    have h1 : (⨅ k' : ℕ, U (k' + 1) L) ≤ U k L := by
      have := ciInf_le (OrderBot.bddBelow (Set.range fun k' : ℕ => U (k' + 1) L)) (k - 1)
      have e : k - 1 + 1 = k := by omega
      simpa [e] using this
    refine le_trans h1 ?_
    have h2 : 2 ^ ((L + 1) / k) ≤ 2 * 2 ^ (L / k) := by
      calc 2 ^ ((L + 1) / k) ≤ 2 ^ (L / k + 1) := Nat.pow_le_pow_right (by norm_num) (div_succ_le L k hk1)
        _ = 2 * 2 ^ (L / k) := by ring
    have p1 : 1 ≤ 2 ^ (L / k) := Nat.one_le_two_pow
    have h4 := Nat.mul_le_mul_left (C (A * k)) h2
    have h5 := hCp L
    show PB (r + 1) L + C (A * k) * 2 ^ ((L + 1) / k) + 20 ≤ _
    nlinarith


theorem runtime_mergeF_data (r : ℕ) (eng : Cmd) (S q fl : ℕ)
    (hS : 1400 ≤ S) (hq1 : 1 ≤ q) (hqS : q < S) (hfl : 10 ≤ fl)
    (H_val : EngVal' r eng) (H_cost : EngCostF r eng) :
    ∃ (c G : Cmd) (T Tg : ℕ → ℕ), GateSpec Gx G fl Tg ∧ ZSpecAt Gx (r + 1) c T ∧
      (∀ k : ℕ, 1 ≤ k → ∃ C : ℕ, ∀ L, T L ≤ C * 2 ^ (L / k)) ∧
      (∀ k : ℕ, 1 ≤ k → ∃ C : ℕ, ∀ L, Tg L ≤ C * 2 ^ (L / k)) := by
  obtain ⟨Tc, hE, hT⟩ := runtime_oracleF_spec r S hS eng H_val H_cost
  obtain ⟨Tg, hG, hTg⟩ := gate_hook' S q hS hq1 hqS Gx2 (hookCmd (r + 1)) fl 775 hfl (Th (r + 1)) (hook_spec (r + 1) (by omega))
  have hz := zspecAt_of_wrap (lspec_len (r + 1) (by omega)) hE
  refine ⟨_, _, _, Tg, hG, hz, ?_, hTg (fun k hk => Th_subexp (r + 1) k hk)⟩
  intro k hk
  obtain ⟨C1, h1⟩ := Tl_subexp (r + 1) k hk
  obtain ⟨C2, h2⟩ := hT k hk
  refine ⟨C1 + C2 + 6, fun L => ?_⟩
  have p1 : 1 ≤ 2 ^ (L / k) := Nat.one_le_two_pow
  have := h1 L
  have := h2 L
  nlinarith

theorem runtime_subexponentialRate_engF (r : ℕ) (eng : Cmd) (S q fl : ℕ)
    (hS : 1400 ≤ S) (hq1 : 1 ≤ q) (hqS : q < S) (hfl : 10 ≤ fl)
    (H_val : EngVal' r eng) (H_cost : EngCostF r eng) : (ECDLP.SubexponentialRateStmt (r + 1)) := by
  obtain ⟨c, G, T, Tg, hG, hz, hT, hTg⟩ := runtime_mergeF_data r eng S q fl hS hq1 hqS hfl H_val H_cost
  exact subexponentialRate_gate_strong_enc (r + 1) c G fl T Tg hG hz hT hTg


end ECDLP.L104
end
