import UniformPrefixSchedule

/-! Coverage budgets and direct query semantics on the same fixed-arity
prefix schedule. Whole-collector execution and construction costs remain separate. -/

namespace TensorBoundaryBounds
open ECDLP.L65

theorem prefix_draw_multiplier_along_schedule :
    AlongScheduleSubexponential (fun r _n ↦ CanonicalDrawMultiplier r)
      PrefixGrowingSchedule := by
  intro k hk
  obtain ⟨C, hC⟩ := prefix_engine_envelope_uniform k hk
  refine ⟨C, fun n ↦ ?_⟩
  have hadm := prefixGrowingSchedule_admissible_at n n le_rfl (by omega)
  have hr := production_stage_le_network_scale _ n hadm
  exact (canonical_draw_multiplier_le_engine_value_of_scale _ n hr).trans
    ((engine_value_le_full_envelope _).trans (hC n n le_rfl (by omega)))

theorem prefix_draw_budget_envelope_along_schedule (s : ℕ) :
    AlongScheduleSubexponential (CanonicalDrawBudgetEnvelope s)
      PrefixGrowingSchedule := by
  apply alongScheduleSubexponential_mul prefix_draw_multiplier_along_schedule
  intro k hk
  obtain ⟨C, hC⟩ := covering_root_envelope_along_unbounded_schedule
    PrefixGrowingSchedule prefixGrowingSchedule_eventually_unbounded k hk
  refine ⟨2 * C + s, fun n ↦ ?_⟩
  have hc := hC n
  have hone : 1 ≤ 2 ^ (n / k) := Nat.one_le_two_pow
  nlinarith

theorem prefix_coverage_draws_subexponential (s : ℕ) :
    ∀ k, 1 ≤ k → ∃ C, ∀ n p, p ≤ 2 ^ n →
      let r := PrefixGrowingSchedule n
      CanonicalDrawMultiplier r *
        (2 * sInf {root : ℕ | p ≤ root ^ (r + 1)} + s) ≤ C * 2 ^ (n / k) := by
  intro k hk
  obtain ⟨C, hC⟩ := prefix_draw_budget_envelope_along_schedule s k hk
  refine ⟨C, fun n p hp ↦ ?_⟩
  have hroot := minimal_covering_root_binary_bound p (PrefixGrowingSchedule n) n hp
  have hdraw := Nat.mul_le_mul_left (CanonicalDrawMultiplier (PrefixGrowingSchedule n))
    (Nat.add_le_add_right (Nat.mul_le_mul_left 2 hroot) s)
  exact hdraw.trans (hC n)

theorem prefix_canonical_root_large_eventually :
    ∃ N, ∀ p T : ℕ, N ≤ Nat.size p →
      p ≤ T ^ (PrefixGrowingSchedule (Nat.size p) + 1) →
      let r := PrefixGrowingSchedule (Nat.size p)
      2 ^ (r + 1) *
          (2 * (48 * 4 ^ (r + 1) * zmodCanonicalEnergyLinearConstant r) *
            (2 * (r + 1) * 2 ^ r + 1)) ≤ T := by
  obtain ⟨N, hN⟩ := prefixGrowingSchedule_eventually_unbounded 1
  refine ⟨max N 4809, fun p T hp hT ↦ ?_⟩
  have hsize : 4809 ≤ Nat.size p := (le_max_right _ _).trans hp
  have hr : 0 < PrefixGrowingSchedule (Nat.size p) := by
    have := hN (Nat.size p) ((le_max_left _ _).trans hp)
    omega
  have hadm := prefixGrowingSchedule_admissible_at (Nat.size p) (Nat.size p)
    le_rfl (by omega)
  exact canonical_root_threshold_le_of_field_large p T _ hT
    (canonical_field_large_of_admissible _ (Nat.size p) p hsize hr hadm
      (Nat.lt_size.mp (by omega)))

/-- Numerical worst-query envelope; this definition is not a proposed computation. -/
def PrefixWindowEngineEnvelope (r n : ℕ) : ℕ :=
  (Finset.Icc n (10 * n)).sup (ConcreteExplicitEngineCost r)

theorem prefix_window_engine_envelope_along_schedule :
    AlongScheduleSubexponential PrefixWindowEngineEnvelope PrefixGrowingSchedule := by
  intro k hk
  obtain ⟨C, hC⟩ := prefix_engine_envelope_uniform k hk
  refine ⟨C, fun n ↦ ?_⟩
  apply Finset.sup_le_iff.mpr
  intro L hL
  obtain ⟨hn, hupper⟩ := Finset.mem_Icc.mp hL
  exact hC n L hn hupper

theorem engine_cost_le_prefix_window (r n L : ℕ) (hn : n ≤ L) (hL : L ≤ 10 * n) :
    ConcreteExplicitEngineCost r L ≤ PrefixWindowEngineEnvelope r n :=
  Finset.le_sup (f := ConcreteExplicitEngineCost r) (Finset.mem_Icc.mpr ⟨hn, hL⟩)

theorem prefix_draw_query_product_along_schedule (s : ℕ) :
    AlongScheduleSubexponential
      (fun r n ↦ CanonicalDrawBudgetEnvelope s r n * PrefixWindowEngineEnvelope r n)
      PrefixGrowingSchedule :=
  alongScheduleSubexponential_mul (prefix_draw_budget_envelope_along_schedule s)
    prefix_window_engine_envelope_along_schedule

/-- Exact draw allowance times the envelope of any prefix query at the same arity.
This does not count how many queries or other operations a collector executes. -/
theorem prefix_exact_draw_query_product (s : ℕ) :
    ∀ k, 1 ≤ k → ∃ C, ∀ n p L, p ≤ 2 ^ n → n ≤ L → L ≤ 10 * n →
      let r := PrefixGrowingSchedule n
      (CanonicalDrawMultiplier r *
        (2 * sInf {root : ℕ | p ≤ root ^ (r + 1)} + s)) *
          ConcreteExplicitEngineCost r L ≤ C * 2 ^ (n / k) := by
  intro k hk
  obtain ⟨C, hC⟩ := prefix_draw_query_product_along_schedule s k hk
  refine ⟨C, fun n p L hp hn hL ↦ ?_⟩
  have hroot := minimal_covering_root_binary_bound p (PrefixGrowingSchedule n) n hp
  have hdraw := Nat.mul_le_mul_left (CanonicalDrawMultiplier (PrefixGrowingSchedule n))
    (Nat.add_le_add_right (Nat.mul_le_mul_left 2 hroot) s)
  exact (Nat.mul_le_mul hdraw (engine_cost_le_prefix_window _ n L hn hL)).trans (hC n)

open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L92 ECDLP.L96 ECDLP.L104 ECDLP.L104R
open Factoring.Aux.Copied.PLib

/-- The scheduled direct engine returns the source oracle's exact zero/nonzero answer. -/
theorem prefix_long_engine_correct (x : Inst) (τ : List Bool)
    (hT0 : T1 0 ≤ Nat.size x.1)
    (hr : 1 ≤ PrefixGrowingSchedule (Nat.size x.1))
    (hG : Good (PrefixGrowingSchedule (Nat.size x.1) + 1) x τ)
    (s : St) (hF : FrameIn' (PrefixGrowingSchedule (Nat.size x.1)) (redInp x τ) s) :
    (Cmd.run (ECDLP.L84.engCmd (PrefixGrowingSchedule (Nat.size x.1))
      (Ereal2 (PrefixGrowingSchedule (Nat.size x.1)))
      (gEreal2 (PrefixGrowingSchedule (Nat.size x.1)))
      (btReal2 (PrefixGrowingSchedule (Nat.size x.1)))) s).1.sc 3 =
        (if 0 < Zc (PrefixGrowingSchedule (Nat.size x.1) + 1) x τ then 0 else 1) := by
  classical
  let r := PrefixGrowingSchedule (Nat.size x.1)
  have hlen : Nat.size x.1 ≤ (redInp x τ).len := by
    simp only [redInp, EdgeInp.len]
    omega
  have hT : T1 r ≤ (redInp x τ).len :=
    (prefixGrowingSchedule_long _ hT0).trans hlen
  have hnet := edgeNetValueF_of_core r hr (edgeCoreFL_real2 r)
    (realRep_real2 r) (pl_of_frame r)
  have hval : EngValGe r (T1 r) (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)) :=
    engVal'_longHF r (P := PL r) (PL_cong r) (PL_norm r)
      (E := Ereal2 r) (gE := gEreal2 r) (btE := btReal2 r)
      (edgeCoreFL_real2 r) hnet (pl_of_frame r)
  dsimp only [r] at hval
  exact hval x τ hG hT s hF

/-- Query semantics and execution cost share one arity and one finite input threshold. -/
theorem prefix_long_engine_correct_and_subexponential :
    ∀ k, 1 ≤ k → ∃ N C, ∀ (x : Inst) (τ : List Bool),
      N ≤ Nat.size x.1 →
      Good (PrefixGrowingSchedule (Nat.size x.1) + 1) x τ →
      ∀ s : St, FrameIn' (PrefixGrowingSchedule (Nat.size x.1)) (redInp x τ) s →
        let result := Cmd.run (ECDLP.L84.engCmd (PrefixGrowingSchedule (Nat.size x.1))
          (Ereal2 (PrefixGrowingSchedule (Nat.size x.1)))
          (gEreal2 (PrefixGrowingSchedule (Nat.size x.1)))
          (btReal2 (PrefixGrowingSchedule (Nat.size x.1)))) s
        result.1.sc 3 =
          (if 0 < Zc (PrefixGrowingSchedule (Nat.size x.1) + 1) x τ then 0 else 1) ∧
        result.2 ≤ C * 2 ^ (Nat.size x.1 / k) := by
  classical
  intro k hk
  obtain ⟨C, hC⟩ := prefix_long_engine_runtime k hk
  obtain ⟨N, hN⟩ := prefixGrowingSchedule_eventually_unbounded 1
  refine ⟨max N (max 4 (T1 0)), C, fun x τ hn hG s hF ↦ ?_⟩
  have hlarge : N ≤ Nat.size x.1 := (le_max_left _ _).trans hn
  have h4 : 4 ≤ Nat.size x.1 := (le_max_left _ _).trans ((le_max_right _ _).trans hn)
  have hT : T1 0 ≤ Nat.size x.1 := (le_max_right _ _).trans ((le_max_right _ _).trans hn)
  exact ⟨prefix_long_engine_correct x τ hT (hN _ hlarge) hG s hF,
    hC x τ h4 hT hG s hF⟩
end TensorBoundaryBounds
