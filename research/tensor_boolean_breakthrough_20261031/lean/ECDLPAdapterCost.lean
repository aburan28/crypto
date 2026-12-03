import UniformEngineCertificate
import MachinePrimeRetry

/-!
# Exact cost composition for the ECDLP engine adapter

`MachinePrimeRetry.half_density_retry_tail` proves that a checked one-round
success density of at least one half gives expected trial count at most two.
This file charges the corresponding integer envelope `2 * roundCost` and
composes three separately audited phases:

* the uniform decomposition engine;
* relation assembly and linear algebra;
* representation, recovery, and verification overhead.

The arithmetic composition is unconditional.  Applying it to ECDLP remains
conditional on a concrete adapter certificate.  In particular,
`SemanticallyCorrect` is an explicit parameter and `semantic_correct` is a
field: the cost proof cannot silently replace the still-required theorem that
the constructed network computes the checked ECDLP relation predicate.
-/

namespace TensorBoundaryBounds

/-- Sum of the three charged per-round phases. -/
def AdapterRoundPhaseCost
    (engineCost relationCost overheadCost : ℕ → ℕ → ℕ)
    (m L : ℕ) : ℕ :=
  engineCost m L + relationCost m L + overheadCost m L

/-- Integer cost envelope corresponding to an expected retry count at most
two.  The probability theorem establishing that retry count is
`half_density_retry_tail`; using this envelope also requires the round cost to
be independent of which fresh seed is drawn. -/
def TwoRetryAdapterCost
    (engineCost relationCost overheadCost : ℕ → ℕ → ℕ)
    (m L : ℕ) : ℕ :=
  2 * AdapterRoundPhaseCost engineCost relationCost overheadCost m L

/-- Direct bridge from the checked retry theorem to the charged work
envelope.  The first conjunct retains the exact geometric-tail sum; the
second multiplies its expected trial count by a fixed natural round cost. -/
theorem half_density_retry_expected_work
    (total successful roundCost : ℕ) (totalPositive : 0 < total)
    (successfulLe : successful ≤ total)
    (halfDensity : total ≤ 2 * successful) :
    HasSum
        (fun failures : ℕ =>
          (1 - (successful : ℝ) / (total : ℝ)) ^ failures)
        ((total : ℝ) / (successful : ℝ)) ∧
      ((total : ℝ) / (successful : ℝ)) * (roundCost : ℝ) ≤
        ((2 * roundCost : ℕ) : ℝ) := by
  obtain ⟨tail, expectedTrials⟩ := half_density_retry_tail
    total successful totalPositive successfulLe halfDensity
  refine ⟨tail, ?_⟩
  calc
    ((total : ℝ) / (successful : ℝ)) * (roundCost : ℝ) ≤
        2 * (roundCost : ℝ) :=
      mul_le_mul_of_nonneg_right expectedTrials (Nat.cast_nonneg roundCost)
    _ = ((2 * roundCost : ℕ) : ℝ) := by norm_num

/-- Three phase exponents plus three bits: two bits absorb the sum of three
powers of two and one bit absorbs the two-retry envelope. -/
def AdapterComposedExponent
    (engineExponent relationExponent overheadExponent : ℕ → ℕ → ℕ)
    (m L : ℕ) : ℕ :=
  3 + engineExponent m L + relationExponent m L + overheadExponent m L

/-- Exact arithmetic core: three binary-exponent phase bounds and the
two-retry charge fit below the composed exponent. -/
theorem two_retry_three_phase_bound
    {engineCost relationCost overheadCost : ℕ}
    {engineExponent relationExponent overheadExponent : ℕ}
    (hengine : engineCost ≤ 2 ^ engineExponent)
    (hrelation : relationCost ≤ 2 ^ relationExponent)
    (hoverhead : overheadCost ≤ 2 ^ overheadExponent) :
    2 * (engineCost + relationCost + overheadCost) ≤
      2 ^ (3 + engineExponent + relationExponent + overheadExponent) := by
  let totalExponent := engineExponent + relationExponent + overheadExponent
  have henginePow : 2 ^ engineExponent ≤ 2 ^ totalExponent := by
    exact Nat.pow_le_pow_right (by omega) (by dsimp [totalExponent]; omega)
  have hrelationPow : 2 ^ relationExponent ≤ 2 ^ totalExponent := by
    exact Nat.pow_le_pow_right (by omega) (by dsimp [totalExponent]; omega)
  have hoverheadPow : 2 ^ overheadExponent ≤ 2 ^ totalExponent := by
    exact Nat.pow_le_pow_right (by omega) (by dsimp [totalExponent]; omega)
  have hphase :
      engineCost + relationCost + overheadCost ≤ 3 * 2 ^ totalExponent := by
    omega
  calc
    2 * (engineCost + relationCost + overheadCost) ≤
        2 * (3 * 2 ^ totalExponent) := Nat.mul_le_mul_left 2 hphase
    _ ≤ 8 * 2 ^ totalExponent := by omega
    _ = 2 ^ 3 * 2 ^ totalExponent := by norm_num
    _ = 2 ^ (3 + totalExponent) := (pow_add 2 3 totalExponent).symm
    _ = 2 ^ (3 + engineExponent + relationExponent + overheadExponent) := by
      congr 1
      dsimp [totalExponent]
      omega

/-- The exact certificate a concrete ECDLP adapter must supply.  One length
threshold works for all admitted arities and all three phases.  Semantic
correctness is deliberately separate from every cost premise. -/
structure ECDLPAdapterCostCertificate
    (SemanticallyCorrect : Prop)
    (engineCost relationCost overheadCost : ℕ → ℕ → ℕ)
    (engineExponent relationExponent overheadExponent : ℕ → ℕ → ℕ) where
  semantic_correct : SemanticallyCorrect
  threshold : ℕ
  engine_bound : ∀ m L, threshold ≤ L → 2 ≤ m → m ≤ L →
    engineCost m L ≤ 2 ^ engineExponent m L
  relation_bound : ∀ m L, threshold ≤ L → 2 ≤ m → m ≤ L →
    relationCost m L ≤ 2 ^ relationExponent m L
  overhead_bound : ∀ m L, threshold ≤ L → 2 ≤ m → m ≤ L →
    overheadCost m L ≤ 2 ^ overheadExponent m L

/-- A checked adapter certificate implies one eventual uniform bound for its
complete two-retry cost envelope. -/
theorem ECDLPAdapterCostCertificate.eventual_uniform_bound
    {SemanticallyCorrect : Prop}
    {engineCost relationCost overheadCost : ℕ → ℕ → ℕ}
    {engineExponent relationExponent overheadExponent : ℕ → ℕ → ℕ}
    (certificate : ECDLPAdapterCostCertificate SemanticallyCorrect
      engineCost relationCost overheadCost
      engineExponent relationExponent overheadExponent) :
    EventualUniformBinaryExponentBound
      (TwoRetryAdapterCost engineCost relationCost overheadCost)
      (AdapterComposedExponent
        engineExponent relationExponent overheadExponent) := by
  refine ⟨certificate.threshold, fun m L hL hm hmL ↦ ?_⟩
  exact two_retry_three_phase_bound
    (certificate.engine_bound m L hL hm hmL)
    (certificate.relation_bound m L hL hm hmL)
    (certificate.overhead_bound m L hL hm hmL)

/-- Engine contribution in the balanced paper exponent. -/
def AdapterEngineExponent
    (engineCoeff : ℕ) (rate : ℕ → ℕ) (m L : ℕ) : ℕ :=
  engineCoeff * (m * L / (rate L * rate L))

/-- Relation-generation and dense-linear-algebra contribution. -/
def AdapterRelationExponent
    (linearCoeff : ℕ) (m L : ℕ) : ℕ :=
  linearCoeff * (L / m)

/-- Representation, recovery, and verification contribution. -/
def AdapterOverheadExponent
    (overheadCoeff : ℕ) (rate : ℕ → ℕ) (_m L : ℕ) : ℕ :=
  overheadCoeff * (L / rate L)

theorem adapter_phase_exponents_sum
    (engineCoeff linearCoeff overheadCoeff : ℕ) (rate : ℕ → ℕ)
    (m L : ℕ) :
    AdapterEngineExponent engineCoeff rate m L +
        AdapterRelationExponent linearCoeff m L +
        AdapterOverheadExponent overheadCoeff rate m L =
      PaperBalancedExponent
        engineCoeff linearCoeff overheadCoeff rate m L := by
  rfl

/-- Adding a fixed exponent charge preserves scheduled sublinearity. -/
theorem scheduleExponentSublinear_const_add
    {exponent : ℕ → ℕ → ℕ} {schedule : ℕ → ℕ}
    (constant : ℕ)
    (h : ScheduleExponentSublinear exponent schedule) :
    ScheduleExponentSublinear
      (fun m L ↦ constant + exponent m L) schedule := by
  intro k hk
  obtain ⟨b, hb⟩ := h k hk
  refine ⟨constant + b, fun L ↦ ?_⟩
  simpa only [Nat.add_assoc] using Nat.add_le_add_left (hb L) constant

/-- End-to-end cost-composition theorem for a balanced ECDLP adapter.  Its
conclusion pairs the supplied semantic theorem with the growing-schedule
subexponential cost bound, so neither half can be mistaken for the other. -/
theorem balanced_adapter_certificate_implies_subexponential
    {SemanticallyCorrect : Prop}
    {engineCost relationCost overheadCost : ℕ → ℕ → ℕ}
    (engineCoeff linearCoeff overheadCoeff : ℕ) (rate : ℕ → ℕ)
    (certificate : ECDLPAdapterCostCertificate SemanticallyCorrect
      engineCost relationCost overheadCost
      (AdapterEngineExponent engineCoeff rate)
      (AdapterRelationExponent linearCoeff)
      (AdapterOverheadExponent overheadCoeff rate))
    (hadmissible : EventuallyAdmissibleSchedule rate)
    (hcoeff : 0 < engineCoeff + linearCoeff + overheadCoeff)
    (hrate : RateEventuallyDominates rate
      (engineCoeff + linearCoeff + overheadCoeff)) :
    SemanticallyCorrect ∧
      AlongScheduleSubexponential
        (TwoRetryAdapterCost engineCost relationCost overheadCost) rate := by
  refine ⟨certificate.semantic_correct, ?_⟩
  apply eventual_uniform_engine_certificate_implies_along_schedule
    certificate.eventual_uniform_bound hadmissible
  have exponentIdentity :
      AdapterComposedExponent
          (AdapterEngineExponent engineCoeff rate)
          (AdapterRelationExponent linearCoeff)
          (AdapterOverheadExponent overheadCoeff rate) =
        fun m L ↦ 3 + PaperBalancedExponent
          engineCoeff linearCoeff overheadCoeff rate m L := by
    funext m L
    simp only [AdapterComposedExponent, AdapterEngineExponent,
      AdapterRelationExponent, AdapterOverheadExponent, PaperBalancedExponent,
      Nat.add_assoc]
  rw [exponentIdentity]
  have hbalanced := paperBalancedExponent_schedule_sublinear
    engineCoeff linearCoeff overheadCoeff rate hcoeff hrate
  exact scheduleExponentSublinear_const_add 3 hbalanced

end TensorBoundaryBounds
