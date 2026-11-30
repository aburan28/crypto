import ECDLPScheduledAdapter
import ECDLP.L80_Poly

/-!
# Concrete sufficient phase bounds for the scheduled ECDLP adapter

This file turns two explicit cost shapes into the schedule-specific premises
of `ConcreteScheduledRemainingPhasesCertificate`:

* a dense relation/linear-algebra term `2^(c * (L / m))`, optionally times a
  fixed polynomial in `L`;
* a fixed polynomial in `L` for schedule evaluation, recovery, and
  verification.

The final theorem deliberately retains pointwise upper bounds from the real
machine costs to these envelopes.  In particular, the paper-level notation
`p^(3/m+o(1))` does not itself instantiate the relation bound, and merely
defining `ProductionGrowingSchedule` does not instantiate the setup bound.
-/

namespace TensorBoundaryBounds

/-- Eventual unboundedness supplies every fixed denominator domination needed
by the balanced-exponent lemmas. -/
theorem scheduleEventuallyUnbounded_rateEventuallyDominates
    {schedule : ℕ → ℕ} (h : ScheduleEventuallyUnbounded schedule)
    (coefficient : ℕ) : RateEventuallyDominates schedule coefficient := by
  intro k _hk
  exact h (coefficient * k)

theorem productionGrowingSchedule_rateEventuallyDominates
    (coefficient : ℕ) :
    RateEventuallyDominates ProductionGrowingSchedule coefficient :=
  scheduleEventuallyUnbounded_rateEventuallyDominates
    productionGrowingSchedule_eventually_unbounded coefficient

/-- The leading dense relation/linear-algebra exponent. -/
def DenseRelationExponent (coefficient m L : ℕ) : ℕ :=
  coefficient * (L / m)

/-- The corresponding binary work envelope. -/
def DenseRelationEnvelope (coefficient m L : ℕ) : ℕ :=
  2 ^ DenseRelationExponent coefficient m L

/-- The dense `cL/m` exponent is globally sublinear after substituting the
explicit production schedule. -/
theorem denseRelationExponent_schedule_sublinear
    (coefficient : ℕ) (coefficientPositive : 0 < coefficient) :
    ScheduleExponentSublinear
      (DenseRelationExponent coefficient) ProductionGrowingSchedule := by
  have hrate : RateEventuallyDominates ProductionGrowingSchedule
      (0 + coefficient + 0) := by
    simpa using productionGrowingSchedule_rateEventuallyDominates coefficient
  have hpaper := paperBalancedExponent_schedule_sublinear
    0 coefficient 0 ProductionGrowingSchedule (by omega) hrate
  intro k hk
  obtain ⟨b, hb⟩ := hpaper k hk
  refine ⟨b, fun L ↦ ?_⟩
  simpa [DenseRelationExponent, PaperBalancedExponent] using hb L

theorem denseRelationEnvelope_along_schedule
    (coefficient : ℕ) (coefficientPositive : 0 < coefficient) :
    AlongScheduleSubexponential
      (DenseRelationEnvelope coefficient) ProductionGrowingSchedule := by
  apply uniform_exponent_bound_implies_along_schedule
    (exponent := DenseRelationExponent coefficient)
  · intro m L
    rfl
  · exact denseRelationExponent_schedule_sublinear
      coefficient coefficientPositive

/-- A coefficient times a fixed power of input length.  The arity argument is
present only so this cost has the adapter's two-argument shape. -/
def LengthPolynomialCost
    (coefficient degree : ℕ) (_m L : ℕ) : ℕ :=
  coefficient * (L + 1) ^ degree

/-- Every fixed length polynomial is subexponential on every arity schedule. -/
theorem lengthPolynomialCost_along_schedule
    (coefficient degree : ℕ) (schedule : ℕ → ℕ) :
    AlongScheduleSubexponential
      (LengthPolynomialCost coefficient degree) schedule := by
  intro k hk
  obtain ⟨C, hC⟩ := ECDLP.L80.poly_subexp degree k hk
  refine ⟨coefficient * C, fun L ↦ ?_⟩
  calc
    LengthPolynomialCost coefficient degree (schedule L) L =
        coefficient * (L + 1) ^ degree := rfl
    _ ≤ coefficient * (C * 2 ^ (L / k)) :=
      Nat.mul_le_mul_left coefficient (hC L)
    _ = (coefficient * C) * 2 ^ (L / k) := by ring

/-- Products of schedule-subexponential costs are schedule-subexponential.
Each factor is charged at denominator `2*k`. -/
theorem alongScheduleSubexponential_mul
    {left right : ℕ → ℕ → ℕ} {schedule : ℕ → ℕ}
    (hleft : AlongScheduleSubexponential left schedule)
    (hright : AlongScheduleSubexponential right schedule) :
    AlongScheduleSubexponential
      (fun m L ↦ left m L * right m L) schedule := by
  intro k hk
  obtain ⟨Cl, hCl⟩ := hleft (2 * k) (by omega)
  obtain ⟨Cr, hCr⟩ := hright (2 * k) (by omega)
  refine ⟨Cl * Cr, fun L ↦ ?_⟩
  have hexponent : L / (2 * k) + L / (2 * k) ≤ L / k := by
    have h := Factoring.Aux.mul_div_mul_le 2 k L
    omega
  calc
    left (schedule L) L * right (schedule L) L ≤
        (Cl * 2 ^ (L / (2 * k))) * (Cr * 2 ^ (L / (2 * k))) :=
      Nat.mul_le_mul (hCl L) (hCr L)
    _ = (Cl * Cr) * 2 ^ (L / (2 * k) + L / (2 * k)) := by
      rw [pow_add]
      ring
    _ ≤ (Cl * Cr) * 2 ^ (L / k) :=
      Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by omega) hexponent)

/-- A dense relation envelope with a fixed polynomial residual. -/
def DenseRelationPolynomialEnvelope
    (relationCoefficient polynomialCoefficient degree m L : ℕ) : ℕ :=
  LengthPolynomialCost polynomialCoefficient degree m L *
    DenseRelationEnvelope relationCoefficient m L

theorem denseRelationPolynomialEnvelope_along_schedule
    (relationCoefficient polynomialCoefficient degree : ℕ)
    (relationCoefficientPositive : 0 < relationCoefficient) :
    AlongScheduleSubexponential
      (DenseRelationPolynomialEnvelope
        relationCoefficient polynomialCoefficient degree)
      ProductionGrowingSchedule := by
  exact alongScheduleSubexponential_mul
    (lengthPolynomialCost_along_schedule
      polynomialCoefficient degree ProductionGrowingSchedule)
    (denseRelationEnvelope_along_schedule
      relationCoefficient relationCoefficientPositive)

/-- Pointwise domination transfers a schedule-specific rate. -/
theorem alongScheduleSubexponential_of_le
    {cost upper : ℕ → ℕ → ℕ} {schedule : ℕ → ℕ}
    (bound : ∀ m L, cost m L ≤ upper m L)
    (hupper : AlongScheduleSubexponential upper schedule) :
    AlongScheduleSubexponential cost schedule := by
  intro k hk
  obtain ⟨C, hC⟩ := hupper k hk
  exact ⟨C, fun L ↦ (bound (schedule L) L).trans (hC L)⟩

/-- Explicit sufficient inequalities for the two remaining cost fields of the
scheduled adapter certificate.  The conclusion is a complete cost
composition, but semantic correctness and seed-independent charging remain
separate proof inputs. -/
theorem dense_relation_polynomial_overhead_imply_adapter_subexponential
    {SemanticallyCorrect RoundCostSeedIndependent : Prop}
    {relationCost overheadCost : ℕ → ℕ → ℕ}
    (semanticCorrect : SemanticallyCorrect)
    (roundCostSeedIndependent : RoundCostSeedIndependent)
    (relationCoefficient polynomialRelationCoefficient relationDegree : ℕ)
    (overheadCoefficient overheadDegree : ℕ)
    (relationCoefficientPositive : 0 < relationCoefficient)
    (relationBound : ∀ m L,
      relationCost m L ≤ DenseRelationPolynomialEnvelope
        relationCoefficient polynomialRelationCoefficient relationDegree m L)
    (overheadBound : ∀ m L,
      overheadCost m L ≤
        LengthPolynomialCost overheadCoefficient overheadDegree m L) :
    SemanticallyCorrect ∧ RoundCostSeedIndependent ∧
      AlongScheduleSubexponential
        (TwoRetryAdapterCost
          ConcreteExplicitEngineCost relationCost overheadCost)
        ProductionGrowingSchedule := by
  apply concrete_scheduled_remaining_phases_imply_adapter_subexponential
  exact
    { semantic_correct := semanticCorrect
      round_cost_seed_independent := roundCostSeedIndependent
      relation_along_schedule := alongScheduleSubexponential_of_le relationBound
        (denseRelationPolynomialEnvelope_along_schedule
          relationCoefficient polynomialRelationCoefficient relationDegree
          relationCoefficientPositive)
      overhead_along_schedule := alongScheduleSubexponential_of_le overheadBound
        (lengthPolynomialCost_along_schedule
          overheadCoefficient overheadDegree ProductionGrowingSchedule) }

end TensorBoundaryBounds
