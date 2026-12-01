import MachinePrimeCoverageGrowth
import ECDLPScheduledPhaseBounds

/-! The actual canonical coverage draw multiplier on the production schedule.
This charges the arity-dependent density loss; it is not a complete collector
runtime or a theorem that every curve satisfies the coverage premises. -/

namespace TensorBoundaryBounds

open ECDLP.L65

/-- Exact multiplier in the canonical coverage theorem's draw budget. -/
def CanonicalDrawMultiplier (r : ℕ) : ℕ :=
  12 * (48 * 4 ^ (r + 1) * zmodCanonicalEnergyLinearConstant r)

theorem production_schedule_le_network_scale (L : ℕ) :
    ProductionGrowingSchedule L ≤ Xs L := by
  let r := ProductionGrowingSchedule L
  by_cases hr : r = 0
  · change r ≤ Xs L
    simp [hr]
  have hadm := productionGrowingSchedule_admissible L
  simp only [ProductionStageAdmissible, Bool.and_eq_true,
    decide_eq_true_eq, List.all_eq_true] at hadm
  have hZ : ProductionExplicitExponent r L ≤ L := by
    have h := hadm.2 0 (by simp; change 0 < r; omega)
    exact h.trans (Nat.div_le_self _ _)
  have hlo := concrete_uniReq_exponent_lower_bound
    (productionExplicitExponent_req r L)
  have hn := Xs_n_le L
  have hx := Xs_pos L
  have hp : 0 < Xs L ^ 3 := pow_pos (by omega) _
  have hmul : r * Xs L ^ 3 ≤ Xs L * Xs L ^ 3 := by
    nlinarith [show Xs L ^ 4 = Xs L * Xs L ^ 3 by ring]
  exact Nat.le_of_mul_le_mul_right hmul hp

theorem canonical_draw_multiplier_binary_bound (r : ℕ) :
    CanonicalDrawMultiplier r ≤ 2 ^ (4 * (r + 2) * (r + 12) + 4) := by
  have hb : 1024 * (r + 2) ≤ 2 ^ (r + 12) := by
    have h := Nat.mul_le_mul_left 1024 (r + 2).lt_two_pow_self.le
    convert h using 1
    simp [show r + 12 = 10 + (r + 2) by omega, pow_add]
  have hd := canonical_coverage_denominator_le_envelope r
  have hpow := Nat.pow_le_pow_left hb (4 * (r + 1) + 4)
  have h12 : 12 ≤ 2 ^ 4 := by norm_num
  calc
    CanonicalDrawMultiplier r ≤
        2 ^ 4 * (2 ^ (r + 12)) ^ (4 * (r + 1) + 4) :=
      Nat.mul_le_mul h12 (hd.trans hpow)
    _ = 2 ^ (4 * (r + 2) * (r + 12) + 4) := by
      rw [← pow_mul, ← pow_add]
      congr 1
      ring

theorem canonical_draw_multiplier_le_engine_value (L : ℕ) :
    CanonicalDrawMultiplier (ProductionGrowingSchedule L) ≤
      2 ^ ProductionExplicitExponent (ProductionGrowingSchedule L) L := by
  let r := ProductionGrowingSchedule L
  have hr : r ≤ Xs L := production_schedule_le_network_scale L
  have hx := Xs_pos L
  have hx3 : Xs L ≤ Xs L ^ 3 := by
    simpa using Nat.pow_le_pow_right hx (by norm_num : 1 ≤ 3)
  have hbase : r + 12 ≤ 13 * Xs L ^ 3 := by omega
  have hprod := Nat.mul_le_mul (show r + 2 ≤ 2 * (r + 1) by omega) hbase
  have hpos : 1 ≤ (r + 1) * Xs L ^ 3 := by
    simpa using Nat.mul_le_mul (show 1 ≤ r + 1 by omega) (Nat.one_le_pow _ _ hx)
  have hlo := concrete_uniReq_exponent_lower_bound
    (productionExplicitExponent_req r L)
  have he : 4 * (r + 2) * (r + 12) + 4 ≤ ProductionExplicitExponent r L := by
    nlinarith
  exact (canonical_draw_multiplier_binary_bound r).trans
    (Nat.pow_le_pow_right (by norm_num) he)

theorem engine_value_le_full_envelope (V : ℕ) :
    V ≤ ConcreteFullEngineEnvelope V := by
  have hp : V + 1 ≤ (V + 1) ^ 4 := by
    simpa using Nat.pow_le_pow_right (by omega : 1 ≤ V + 1)
      (by norm_num : 1 ≤ 4)
  have hc : 1 ≤ 38 * ConcreteThresholdCoefficient + 4 := by omega
  have hm := Nat.mul_le_mul_right ((V + 1) ^ 4) hc
  unfold ConcreteFullEngineEnvelope
  omega

theorem canonical_draw_multiplier_along_schedule :
    AlongScheduleSubexponential (fun r _L ↦ CanonicalDrawMultiplier r)
      ProductionGrowingSchedule := by
  intro k hk
  obtain ⟨C, hC⟩ := concreteExplicitEngineCost_along_schedule k hk
  refine ⟨C, fun L ↦ ?_⟩
  exact (canonical_draw_multiplier_le_engine_value L).trans
    ((engine_value_le_full_envelope _).trans (hC L))

/-- Density loss times any separately bounded row demand remains
subexponential. The multiplier is discharged here, not an assumed constant. -/
theorem canonical_draw_budget_along_schedule
    {demand : ℕ → ℕ → ℕ}
    (h : AlongScheduleSubexponential demand ProductionGrowingSchedule) :
    AlongScheduleSubexponential
      (fun r L ↦ CanonicalDrawMultiplier r * demand r L)
      ProductionGrowingSchedule :=
  alongScheduleSubexponential_mul canonical_draw_multiplier_along_schedule h

/-- An explicit bound on the least integer root covering any L-bit field. -/
theorem minimal_covering_root_binary_bound (p r L : ℕ) (hp : p ≤ 2 ^ L) :
    sInf {root : ℕ | p ≤ root ^ (r + 1)} ≤ 2 ^ (L / (r + 1) + 1) := by
  apply csInf_le'
  change p ≤ (2 ^ (L / (r + 1) + 1)) ^ (r + 1)
  rw [← pow_mul]
  apply hp.trans
  apply Nat.pow_le_pow_right (by norm_num)
  have hmod := Nat.mod_lt L (show 0 < r + 1 by omega)
  have hdiv := Nat.mod_add_div L (r + 1)
  nlinarith

theorem covering_root_envelope_along_schedule :
    AlongScheduleSubexponential (fun r L ↦ 2 ^ (L / (r + 1) + 1))
      ProductionGrowingSchedule := by
  intro k hk
  obtain ⟨C, hC⟩ := denseRelationEnvelope_along_schedule 1 (by omega) k hk
  obtain ⟨N, hN⟩ := productionGrowingSchedule_eventually_unbounded 1
  refine ⟨2 * C + 2 ^ (N + 1), fun L ↦ ?_⟩
  dsimp only
  by_cases hlarge : N ≤ L
  · have hr := hN L hlarge
    have hd : L / (ProductionGrowingSchedule L + 1) ≤
        L / ProductionGrowingSchedule L := Nat.div_le_div_left (by omega) hr
    have hpow := Nat.pow_le_pow_right (by norm_num : 1 ≤ 2) hd
    have hc : 2 ^ (L / ProductionGrowingSchedule L) ≤ C * 2 ^ (L / k) := by
      simpa [DenseRelationEnvelope, DenseRelationExponent] using hC L
    calc
      2 ^ (L / (ProductionGrowingSchedule L + 1) + 1) =
          2 * 2 ^ (L / (ProductionGrowingSchedule L + 1)) := by rw [pow_succ]; omega
      _ ≤ 2 * (C * 2 ^ (L / k)) := Nat.mul_le_mul_left 2 (hpow.trans hc)
      _ = (2 * C) * 2 ^ (L / k) := by ring
      _ ≤ (2 * C + 2 ^ (N + 1)) * 2 ^ (L / k) :=
        Nat.mul_le_mul_right _ (Nat.le_add_right (2 * C) (2 ^ (N + 1)))
  · have he : L / (ProductionGrowingSchedule L + 1) + 1 ≤ N + 1 := by
      have := Nat.div_le_self L (ProductionGrowingSchedule L + 1)
      omega
    have hp := Nat.pow_le_pow_right (by norm_num : 1 ≤ 2) he
    have hone : 1 ≤ 2 ^ (L / k) := Nat.one_le_two_pow
    calc
      2 ^ (L / (ProductionGrowingSchedule L + 1) + 1) ≤ 2 ^ (N + 1) := hp
      _ ≤ 2 ^ (N + 1) * 2 ^ (L / k) := by
        simpa using Nat.mul_le_mul_left (2 ^ (N + 1)) hone
      _ ≤ (2 * C + 2 ^ (N + 1)) * 2 ^ (L / k) :=
        Nat.mul_le_mul_right _ (Nat.le_add_left (2 ^ (N + 1)) (2 * C))

/-- Full natural-number draw allowance, with fixed slack s. -/
def CanonicalDrawBudgetEnvelope (s r L : ℕ) : ℕ :=
  CanonicalDrawMultiplier r * (2 * 2 ^ (L / (r + 1) + 1) + s)

theorem canonical_draw_budget_envelope_along_schedule (s : ℕ) :
    AlongScheduleSubexponential (CanonicalDrawBudgetEnvelope s)
      ProductionGrowingSchedule := by
  apply canonical_draw_budget_along_schedule
  intro k hk
  obtain ⟨C, hC⟩ := covering_root_envelope_along_schedule k hk
  refine ⟨2 * C + s, fun L ↦ ?_⟩
  have hc := hC L
  have hone : 1 ≤ 2 ^ (L / k) := Nat.one_le_two_pow
  nlinarith

/-- The exact draw count used by the canonical coverage theorem is
subexponential on the production schedule, uniformly over p ≤ 2^L.
This bounds the number of draws, not the runtime of their execution. -/
theorem canonical_coverage_draws_subexponential (s : ℕ) :
    ∀ k, 1 ≤ k → ∃ C, ∀ L p, p ≤ 2 ^ L →
      let r := ProductionGrowingSchedule L
      12 * (48 * 4 ^ (r + 1) * zmodCanonicalEnergyLinearConstant r) *
        (2 * sInf {root : ℕ | p ≤ root ^ (r + 1)} + s) ≤ C * 2 ^ (L / k) := by
  intro k hk
  obtain ⟨C, hC⟩ := canonical_draw_budget_envelope_along_schedule s k hk
  refine ⟨C, fun L p hp ↦ ?_⟩
  dsimp only
  have hb := minimal_covering_root_binary_bound p (ProductionGrowingSchedule L) L hp
  have hd : 2 * sInf {root : ℕ | p ≤ root ^ (ProductionGrowingSchedule L + 1)} + s ≤
      2 * 2 ^ (L / (ProductionGrowingSchedule L + 1) + 1) + s := by omega
  exact (Nat.mul_le_mul_left (CanonicalDrawMultiplier (ProductionGrowingSchedule L)) hd).trans
    (hC L)

end TensorBoundaryBounds
