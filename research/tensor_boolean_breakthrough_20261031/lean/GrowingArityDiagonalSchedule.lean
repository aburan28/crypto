import ECDLPFullEngineEnvelope

/-!
# A slow growing-arity diagonal from pointwise subexponential bounds

For an arbitrary cost table, fixed-arity subexponential bounds do not control a
prescribed growing diagonal.  They do, however, imply existence of *some*
unbounded diagonal along which the cost remains subexponential.  This file
formalizes that exact quantifier consequence.

The construction uses classical choice to select a threshold for every row
and requested denominator.  Consequently it is an existence theorem, not a
computable schedule or a uniform program.  That distinction is the remaining
algorithmic obligation for the production ECDLP family.
-/

namespace TensorBoundaryBounds

open scoped BigOperators
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
open ECDLP ECDLP.L60 ECDLP.L65 ECDLP.L70 ECDLP.L92 ECDLP.L96 ECDLP.L104R

/-- `schedule` eventually reaches every fixed arity. -/
def ScheduleEventuallyUnbounded (schedule : ℕ → ℕ) : Prop :=
  ∀ m, ∃ N, ∀ L, N ≤ L → m ≤ schedule L

/-- A pointwise subexponential row eventually has coefficient one after
halving the requested exponent. -/
theorem pointwise_eventually_unit_bound
    {cost : ℕ → ℕ → ℕ} (h : PointwiseSubexponential cost) :
    ∀ m k, 1 ≤ k → ∃ N, ∀ L, N ≤ L → cost m L ≤ 2 ^ (L / k) := by
  intro m k hk
  obtain ⟨C, hC⟩ := h m (2 * k) (by omega)
  refine ⟨2 * k * (C + 1), fun L hL ↦ ?_⟩
  have hquot : C + 1 ≤ L / (2 * k) := by
    apply (Nat.le_div_iff_mul_le (by omega)).2
    simpa [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using hL
  have hCpow : C ≤ 2 ^ (L / (2 * k)) := by
    exact C.lt_two_pow_self.le.trans
      (Nat.pow_le_pow_right (by omega) (by omega))
  calc
    cost m L ≤ C * 2 ^ (L / (2 * k)) := hC L
    _ ≤ 2 ^ (L / (2 * k)) * 2 ^ (L / (2 * k)) :=
      Nat.mul_le_mul_right _ hCpow
    _ = 2 ^ (2 * (L / (2 * k))) := by rw [← pow_add]; congr 1 <;> omega
    _ ≤ 2 ^ (L / k) :=
      Nat.pow_le_pow_right (by omega) (Factoring.Aux.mul_div_mul_le 2 k L)

/-- Every pointwise subexponential table admits an eventually unbounded
schedule on which it remains subexponential.

The witness is intentionally `noncomputable`: it diagonally selects the
unknown row-wise constants and thresholds. -/
theorem pointwise_implies_some_unbounded_schedule
    {cost : ℕ → ℕ → ℕ} (h : PointwiseSubexponential cost) :
    ∃ schedule : ℕ → ℕ,
      (∀ L, schedule L ≤ L) ∧
      ScheduleEventuallyUnbounded schedule ∧
      AlongScheduleSubexponential cost schedule := by
  classical
  have hunit : ∀ m j, ∃ N, ∀ L, N ≤ L → cost m L ≤ 2 ^ (L / (j + 1)) := by
    intro m j
    exact pointwise_eventually_unit_bound h m (j + 1) (by omega)
  choose N hN using hunit
  let T : ℕ → ℕ := fun s ↦
    s + ∑ m ∈ Finset.range (s + 1), ∑ j ∈ Finset.range (s + 1), N m j
  let schedule : ℕ → ℕ := fun L ↦ Nat.findGreatest (fun s ↦ T s ≤ L) L
  have stage_le_threshold (s : ℕ) : s ≤ T s := by
    dsimp [T]
    omega
  have selected_le_threshold {m j s : ℕ} (hm : m ≤ s) (hj : j ≤ s) :
      N m j ≤ T s := by
    have hjmem : j ∈ Finset.range (s + 1) := by simp; omega
    have hmmem : m ∈ Finset.range (s + 1) := by simp; omega
    have hinner : N m j ≤ ∑ q ∈ Finset.range (s + 1), N m q := by
      exact Finset.single_le_sum (fun _ _ ↦ Nat.zero_le _) hjmem
    have houter : (∑ q ∈ Finset.range (s + 1), N m q) ≤
        ∑ p ∈ Finset.range (s + 1), ∑ q ∈ Finset.range (s + 1), N p q := by
      exact Finset.single_le_sum
        (f := fun p ↦ ∑ q ∈ Finset.range (s + 1), N p q)
        (fun _ _ ↦ Nat.zero_le _) hmmem
    exact (hinner.trans houter).trans (by dsimp [T]; omega)
  refine ⟨schedule, ?_, ?_, ?_⟩
  · intro L
    exact Nat.findGreatest_le L
  · intro m
    refine ⟨T m, fun L hTL ↦ ?_⟩
    have hmL : m ≤ L := (stage_le_threshold m).trans hTL
    exact Nat.le_findGreatest hmL hTL
  · intro k hk
    let C := 1 + ∑ L ∈ Finset.range (T k), cost (schedule L) L
    refine ⟨C, fun L ↦ ?_⟩
    by_cases hlarge : T k ≤ L
    · have hkL : k ≤ L := (stage_le_threshold k).trans hlarge
      have hkSchedule : k ≤ schedule L :=
        Nat.le_findGreatest hkL hlarge
      have hscheduleThreshold : T (schedule L) ≤ L := by
        change T (Nat.findGreatest (fun s ↦ T s ≤ L) L) ≤ L
        exact Nat.findGreatest_spec (P := fun s ↦ T s ≤ L) hkL hlarge
      have hjSchedule : k - 1 ≤ schedule L := (Nat.sub_le k 1).trans hkSchedule
      have hselected : N (schedule L) (k - 1) ≤ L :=
        (selected_le_threshold (Nat.le_refl _) hjSchedule).trans hscheduleThreshold
      have hrow := hN (schedule L) (k - 1) L hselected
      have hone : 1 ≤ C := by simp [C]
      calc
        cost (schedule L) L ≤ 2 ^ (L / k) := by
          simpa [Nat.sub_add_cancel hk] using hrow
        _ = 1 * 2 ^ (L / k) := by simp
        _ ≤ C * 2 ^ (L / k) := Nat.mul_le_mul_right _ hone
    · have hL : L < T k := by omega
      have hmem : L ∈ Finset.range (T k) := by simpa using hL
      have hsum : cost (schedule L) L ≤
          ∑ i ∈ Finset.range (T k), cost (schedule i) i := by
        exact Finset.single_le_sum
          (f := fun i ↦ cost (schedule i) i)
          (fun _ _ ↦ Nat.zero_le _) hmem
      have hcostC : cost (schedule L) L ≤ C := by
        dsimp [C]
        omega
      calc
        cost (schedule L) L ≤ C := hcostC
        _ = C * 1 := by simp
        _ ≤ C * 2 ^ (L / k) :=
          Nat.mul_le_mul_left _ Nat.one_le_two_pow

/-! ## Instantiation for the production ECDLP engine -/

/-- The explicit exponent hidden behind the existential interface of
`uniReq_expG`. -/
def ProductionExplicitExponent (r L : ℕ) : ℕ :=
  16 * (edgeFamily r).Zu L + 127

/-- Direct, choice-free production requirement witness.  This exposes the
actual `Zu = zT + zC + zP` formula used inside `uni_exp_gen`. -/
theorem productionExplicitExponent_req (r L : ℕ) :
    (edgeFamily r).UniReq (2 ^ ProductionExplicitExponent r L) L := by
  let F := edgeFamily r
  have hS : F.Spec := edgeFamily_spec r
  have hT : F.zT (ellOf L) L ≤ F.Zu L := by
    unfold NetFamily.Zu NetFamily.Zof
    omega
  have hC : F.zC (ellOf L) L ≤ F.Zu L := by
    unfold NetFamily.Zu NetFamily.Zof
    omega
  have hP : F.zP (ellOf L) L ≤ F.Zu L := by
    unfold NetFamily.Zu NetFamily.Zof
    omega
  have hD : DeepE (F.Zu L) (2 * F.Mof K0u (ellOf L) L + 1) K0u (ellOf L)
      (F.Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) :=
    deepE_chainMax _ _ _ _ _ hC
  have hNP : NPof K0u (ellOf L)
      (F.Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) ≤ 2 ^ F.Zu L := by
    refine le_trans
      (NPof_le K0u (F.Wn K0u (ellOf L) L) (Gs K0u (ellOf L))
        (le_refl _) (ellOf L) _ (K_le_G _)
        (NetFamily.chain_hyp1 hS (K0 := K0u) (by norm_num) (ellOf L) L)) ?_
    refine le_trans (pow_le_two_pow_log _ _) (two_pow_le ?_)
    unfold NetFamily.zP at hP
    show ellOf L * Gm4 K0u (ellOf L) *
      (Nat.log 2 (F.Wn K0u (ellOf L) L + 1) + 1) ≤ F.Zu L
    omega
  have hM : 2 * F.Mof K0u (ellOf L) L + 1 ≤ 2 ^ F.Zu L := by
    unfold NetFamily.zP at hP
    exact le_trans (le_two_pow_log _).le
      (two_pow_le (by unfold NetFamily.mbn at hP; omega))
  have hsmall : L + ellOf L + 64 ≤ 2 ^ F.Zu L := by
    unfold NetFamily.zP at hP
    exact le_trans (le_two_pow_log _).le (two_pow_le (by omega))
  have hK : Kb K0u (ellOf L) ^ 40 ≤ 2 ^ F.Zu L := by
    unfold NetFamily.zP at hP
    exact le_trans (pow_le_two_pow_log _ _) (two_pow_le (by omega))
  have hlvl : lvlV (Kb K0u (ellOf L)) ≤ 2 ^ F.Zu L := by
    unfold NetFamily.zP at hP
    exact le_trans (pow_le_two_pow_log _ _) (two_pow_le (by omega))
  have hmono : 2 ^ F.Zu L ≤ 2 ^ ProductionExplicitExponent r L := by
    apply Nat.pow_le_pow_right (by norm_num)
    unfold ProductionExplicitExponent
    change F.Zu L ≤ 16 * F.Zu L + 127
    omega
  have hmain : F.MainReq (2 ^ F.Zu L) K0u (ellOf L) L :=
    NetFamily.mainReq_of hS (by norm_num) hT hD le_rfl
  refine ⟨hmain.mono hS hmono, hNP.trans hmono, hlvl.trans hmono,
    hsmall.trans hmono, ?_⟩
  rw [NetFamily.Kb_succ_powG]
  calc
    9 ^ 40 * (Kb K0u (ellOf L) ^ 40) ^ 16 ≤
        2 ^ 127 * (2 ^ F.Zu L) ^ 16 :=
      Nat.mul_le_mul (by norm_num) (Nat.pow_le_pow_left hK 16)
    _ = 2 ^ ProductionExplicitExponent r L := by
      unfold ProductionExplicitExponent
      change 2 ^ 127 * (2 ^ F.Zu L) ^ 16 = 2 ^ (16 * F.Zu L + 127)
      rw [← pow_mul, ← pow_add]
      ring_nf

/-- Row-wise sublinearity of the explicit production exponent.  Constants
still depend on the fixed arity `r`; unlike the definition above, they are not
used to execute the schedule. -/
theorem productionExplicitExponent_sublinear (r : ℕ) :
    ∀ k, 1 ≤ k → ∃ C, ∀ L,
      ProductionExplicitExponent r L ≤ L / k + C := by
  intro k hk
  obtain ⟨C, hC⟩ :=
    small_bound (NetFamily.small_ZofG (edgeFamily_spec r))
      (16 * k) (by omega)
  refine ⟨16 * C + 127, fun L ↦ ?_⟩
  unfold ProductionExplicitExponent
  have hdiv := Factoring.Aux.mul_div_mul_le 16 k L
  have hz := hC L
  change (edgeFamily r).Zu L ≤ L / (16 * k) + C at hz
  omega

/-- At stage `s`, the explicit production exponent meets every denominator
request up to `s`.  This proposition is decidable from the displayed natural-
number formula. -/
def ProductionStageAdmissible (s L : ℕ) : Prop :=
  (decide (s ≤ L) && (List.range s).all (fun j ↦
    decide (ProductionExplicitExponent s L ≤
      L / ((4808 + 1) * (j + 1))))) = true

instance productionStageAdmissibleDecidable (s L : ℕ) :
    Decidable (ProductionStageAdmissible s L) := by
  unfold ProductionStageAdmissible
  infer_instance

/-- A bounded-search, choice-free growing-arity schedule.  It selects the
largest currently certified stage no greater than the input length. -/
def ProductionGrowingSchedule (L : ℕ) : ℕ :=
  Nat.findGreatest (fun s ↦ ProductionStageAdmissible s L) L

theorem productionGrowingSchedule_le (L : ℕ) :
    ProductionGrowingSchedule L ≤ L :=
  by
    unfold ProductionGrowingSchedule
    exact Nat.findGreatest_le (P := fun s ↦ ProductionStageAdmissible s L) L

theorem productionGrowingSchedule_admissible (L : ℕ) :
    ProductionStageAdmissible (ProductionGrowingSchedule L) L := by
  unfold ProductionGrowingSchedule
  apply Nat.findGreatest_spec (P := fun s ↦ ProductionStageAdmissible s L) (m := 0)
  · omega
  · simp [ProductionStageAdmissible]

/-- A row-wise additive constant can be absorbed after a computable length
threshold. -/
theorem productionExplicitExponent_eventually_unit
    (r d : ℕ) (hd : 1 ≤ d) :
    ∃ N, ∀ L, N ≤ L → ProductionExplicitExponent r L ≤ L / d := by
  obtain ⟨C, hC⟩ := productionExplicitExponent_sublinear r (2 * d) (by omega)
  refine ⟨2 * d * (C + 1), fun L hL ↦ ?_⟩
  have hquot : C + 1 ≤ L / (2 * d) := by
    apply (Nat.le_div_iff_mul_le (by omega)).2
    simpa [Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using hL
  have hrow := hC L
  calc
    ProductionExplicitExponent r L ≤ L / (2 * d) + C := hrow
    _ ≤ 2 * (L / (2 * d)) := by omega
    _ ≤ L / d := Factoring.Aux.mul_div_mul_le 2 d L

/-- The explicit bounded-search schedule eventually reaches every fixed
arity.  No selected constants occur in the schedule definition. -/
theorem productionGrowingSchedule_eventually_unbounded :
    ScheduleEventuallyUnbounded ProductionGrowingSchedule := by
  intro m
  by_cases hm : m = 0
  · subst m
    exact ⟨0, fun _ _ ↦ Nat.zero_le _⟩
  · have hmpos : 1 ≤ m := Nat.one_le_iff_ne_zero.mpr hm
    obtain ⟨N, hN⟩ := productionExplicitExponent_eventually_unit
      m ((4808 + 1) * m) (by omega)
    refine ⟨max N m, fun L hL ↦ ?_⟩
    have hNL : N ≤ L := (Nat.le_max_left _ _).trans hL
    have hmL : m ≤ L := (Nat.le_max_right _ _).trans hL
    have hstrong := hN L hNL
    have hadm : ProductionStageAdmissible m L := by
      simp only [ProductionStageAdmissible, Bool.and_eq_true,
        decide_eq_true_eq, List.all_eq_true]
      refine ⟨hmL, fun j hj ↦ ?_⟩
      have hjm : (4808 + 1) * (j + 1) ≤ (4808 + 1) * m := by
        exact Nat.mul_le_mul_left _ (by simpa using List.mem_range.mp hj)
      exact hstrong.trans (Nat.div_le_div_left hjm (by omega))
    unfold ProductionGrowingSchedule
    exact Nat.le_findGreatest (P := fun s ↦ ProductionStageAdmissible s L)
      hmL hadm

/-- The complete engine envelope using the explicit production exponent. -/
def ConcreteExplicitEngineCost (r L : ℕ) : ℕ :=
  ConcreteFullEngineEnvelope (2 ^ ProductionExplicitExponent r L)

/-- The choice-free schedule has a global subexponential complete-engine
envelope.  A finite prefix is charged to the returned coefficient. -/
theorem concreteExplicitEngineCost_along_schedule :
    AlongScheduleSubexponential
      ConcreteExplicitEngineCost ProductionGrowingSchedule := by
  intro k hk
  obtain ⟨L₀, hL₀⟩ := productionGrowingSchedule_eventually_unbounded k
  let baseC := ConcreteFullEngineCoefficient * 2 ^ 4808
  let C := baseC +
    ∑ L ∈ Finset.range L₀,
      ConcreteExplicitEngineCost (ProductionGrowingSchedule L) L
  refine ⟨C, fun L ↦ ?_⟩
  by_cases hlarge : L₀ ≤ L
  · have hks : k ≤ ProductionGrowingSchedule L := hL₀ L hlarge
    have hadm := productionGrowingSchedule_admissible L
    have hZ : ProductionExplicitExponent (ProductionGrowingSchedule L) L ≤
        L / ((4808 + 1) * k) := by
      simp only [ProductionStageAdmissible, Bool.and_eq_true,
        decide_eq_true_eq, List.all_eq_true] at hadm
      have hmem : k - 1 ∈ List.range (ProductionGrowingSchedule L) := by
        simp
        omega
      have := hadm.2 (k - 1) hmem
      simpa [Nat.sub_add_cancel hk] using this
    have hbase : baseC ≤ C := by
      dsimp [C]
      exact Nat.le_add_right _ _
    calc
      ConcreteExplicitEngineCost (ProductionGrowingSchedule L) L ≤
          ConcreteFullEngineCoefficient *
            (2 ^ ProductionExplicitExponent (ProductionGrowingSchedule L) L + 1) ^ 4808 :=
        concrete_full_engine_envelope_polynomial _
      _ ≤ ConcreteFullEngineCoefficient *
            (2 ^ (4808 * (0 + 1)) * 2 ^ (L / k)) :=
        Nat.mul_le_mul_left _
          (Factoring.Aux.pow_absorb 4808 k 0 L
            (ProductionExplicitExponent (ProductionGrowingSchedule L) L)
            hk (by simpa using hZ))
      _ = baseC * 2 ^ (L / k) := by simp [baseC, Nat.mul_assoc]
      _ ≤ C * 2 ^ (L / k) := Nat.mul_le_mul_right _ hbase
  · have hsmall : L < L₀ := by omega
    have hmem : L ∈ Finset.range L₀ := by simpa using hsmall
    have hprefix : ConcreteExplicitEngineCost (ProductionGrowingSchedule L) L ≤
        ∑ i ∈ Finset.range L₀,
          ConcreteExplicitEngineCost (ProductionGrowingSchedule i) i := by
      exact Finset.single_le_sum
        (f := fun i ↦ ConcreteExplicitEngineCost (ProductionGrowingSchedule i) i)
        (fun _ _ ↦ Nat.zero_le _) hmem
    have hcostC : ConcreteExplicitEngineCost (ProductionGrowingSchedule L) L ≤ C := by
      dsimp [C]
      omega
    calc
      ConcreteExplicitEngineCost (ProductionGrowingSchedule L) L ≤ C := hcostC
      _ = C * 1 := by simp
      _ ≤ C * 2 ^ (L / k) := Nat.mul_le_mul_left _ Nat.one_le_two_pow

/-- Actual complete-engine runtime on the explicit bounded-search growing
schedule.  This theorem has no choice in either the exponent or schedule. -/
theorem concrete_full_engine_explicit_growing_arity_subexponential :
    ∀ k, 1 ≤ k → ∃ C,
      ∀ (x : Inst) (τ : List Bool),
        let L := (redInp x τ).len
        Good (ProductionGrowingSchedule L + 1) x τ →
        ∀ s : St,
          FrameIn' (ProductionGrowingSchedule L) (redInp x τ) s →
          (Cmd.run
            (engFullH (ProductionGrowingSchedule L)
              (Ereal2 (ProductionGrowingSchedule L))
              (gEreal2 (ProductionGrowingSchedule L))
              (btReal2 (ProductionGrowingSchedule L))) s).2 ≤
            C * 2 ^ (L / k) := by
  intro k hk
  obtain ⟨C, hC⟩ := concreteExplicitEngineCost_along_schedule k hk
  refine ⟨C, fun x τ ↦ ?_⟩
  dsimp only
  intro hG s hF
  let L := (redInp x τ).len
  have hrun := concrete_full_engine_uniform_envelope
    (ProductionGrowingSchedule L)
      (2 ^ ProductionExplicitExponent (ProductionGrowingSchedule L) L)
      x τ hG
      (productionExplicitExponent_req (ProductionGrowingSchedule L) L)
      (productionGrowingSchedule_le L) s hF
  calc
    (Cmd.run
        (engFullH (ProductionGrowingSchedule L)
          (Ereal2 (ProductionGrowingSchedule L))
          (gEreal2 (ProductionGrowingSchedule L))
          (btReal2 (ProductionGrowingSchedule L))) s).2 ≤
        ConcreteExplicitEngineCost (ProductionGrowingSchedule L) L := hrun
    _ ≤ C * 2 ^ (L / k) := hC L

/-- A classically selected exponent witnessing the production `UniReq` for
the fixed arity `r`.  The upstream theorem proves existence and a row-wise
sublinear rate, but exposes no computable uniform dependence on `r`. -/
noncomputable def ProductionUniReqExponent (r : ℕ) : ℕ → ℕ :=
  Classical.choose
    (ECDLP.L60.NetFamily.uniReq_expG (ECDLP.L65.edgeFamily_spec r))

theorem productionUniReqExponent_req (r L : ℕ) :
    (ECDLP.L65.edgeFamily r).UniReq
      (2 ^ ProductionUniReqExponent r L) L :=
  (Classical.choose_spec
    (ECDLP.L60.NetFamily.uniReq_expG (ECDLP.L65.edgeFamily_spec r))).1 L

theorem productionUniReqExponent_sublinear (r : ℕ) :
    ∀ k, 1 ≤ k → ∃ C, ∀ L,
      ProductionUniReqExponent r L ≤ L / k + C :=
  (Classical.choose_spec
    (ECDLP.L60.NetFamily.uniReq_expG (ECDLP.L65.edgeFamily_spec r))).2

/-- The checked complete-engine envelope after inserting the selected
production requirement witness. -/
noncomputable def ConcreteChosenEngineCost (r L : ℕ) : ℕ :=
  ConcreteFullEngineEnvelope (2 ^ ProductionUniReqExponent r L)

/-- The concrete production envelope is pointwise subexponential in each
fixed-arity row. -/
theorem concreteChosenEngineCost_pointwise :
    PointwiseSubexponential ConcreteChosenEngineCost := by
  intro r k hk
  obtain ⟨C, hC⟩ :=
    productionUniReqExponent_sublinear r ((4808 + 1) * k) (by nlinarith)
  refine ⟨ConcreteFullEngineCoefficient * 2 ^ (4808 * (C + 1)), fun L ↦ ?_⟩
  calc
    ConcreteChosenEngineCost r L =
        ConcreteFullEngineEnvelope (2 ^ ProductionUniReqExponent r L) := rfl
    _ ≤ ConcreteFullEngineCoefficient *
          (2 ^ ProductionUniReqExponent r L + 1) ^ 4808 :=
      concrete_full_engine_envelope_polynomial _
    _ ≤ ConcreteFullEngineCoefficient *
          (2 ^ (4808 * (C + 1)) * 2 ^ (L / k)) :=
      Nat.mul_le_mul_left _
        (Factoring.Aux.pow_absorb 4808 k C L
          (ProductionUniReqExponent r L) hk (hC L))
    _ = (ConcreteFullEngineCoefficient * 2 ^ (4808 * (C + 1))) *
          2 ^ (L / k) := by ring

/-- The fixed-family production theorem therefore supplies some unbounded
growing-arity diagonal for the complete checked engine envelope.  Both the
selected exponents and the schedule are noncomputable existence witnesses. -/
theorem concreteChosenEngineCost_has_unbounded_schedule :
    ∃ schedule : ℕ → ℕ,
      (∀ L, schedule L ≤ L) ∧
      ScheduleEventuallyUnbounded schedule ∧
      AlongScheduleSubexponential ConcreteChosenEngineCost schedule :=
  pointwise_implies_some_unbounded_schedule
    concreteChosenEngineCost_pointwise

/-- Actual `engFullH` runtime on the classically selected unbounded diagonal.
This closes the complete engine-phase cost statement, but does not provide an
executable schedule or include relation collection, linear algebra, recovery,
or verification. -/
theorem concrete_full_engine_noncomputable_growing_arity_subexponential :
    ∃ schedule : ℕ → ℕ,
      (∀ L, schedule L ≤ L) ∧
      ScheduleEventuallyUnbounded schedule ∧
      ∀ k, 1 ≤ k → ∃ C,
        ∀ (x : Inst) (τ : List Bool),
          let L := (redInp x τ).len
          Good (schedule L + 1) x τ →
          ∀ s : St,
            FrameIn' (schedule L) (redInp x τ) s →
            (Cmd.run
              (engFullH (schedule L)
                (Ereal2 (schedule L))
                (gEreal2 (schedule L))
                (btReal2 (schedule L))) s).2 ≤
              C * 2 ^ (L / k) := by
  obtain ⟨schedule, hschedule, hunbounded, hcost⟩ :=
    concreteChosenEngineCost_has_unbounded_schedule
  refine ⟨schedule, hschedule, hunbounded, ?_⟩
  intro k hk
  obtain ⟨C, hC⟩ := hcost k hk
  refine ⟨C, fun x τ ↦ ?_⟩
  dsimp only
  intro hG s hF
  let L := (redInp x τ).len
  have hrun := concrete_full_engine_uniform_envelope
    (schedule L) (2 ^ ProductionUniReqExponent (schedule L) L) x τ hG
      (productionUniReqExponent_req (schedule L) L) (hschedule L) s hF
  calc
    (Cmd.run
        (engFullH (schedule L)
          (Ereal2 (schedule L))
          (gEreal2 (schedule L))
          (btReal2 (schedule L))) s).2 ≤
        ConcreteChosenEngineCost (schedule L) L := hrun
    _ ≤ C * 2 ^ (L / k) := hC L

end TensorBoundaryBounds
