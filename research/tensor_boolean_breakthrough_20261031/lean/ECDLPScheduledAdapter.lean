import ECDLPAdapterCost
import GrowingArityDiagonalSchedule

/-!
# Schedule-specific composition for the concrete ECDLP engine

`ECDLPAdapterCostCertificate` asks for one bound uniform over every admitted
arity.  The production theorem proved in `GrowingArityDiagonalSchedule` has a
different, sufficient shape: the concrete complete engine is subexponential
after substituting the explicit executable schedule.

This file composes that exact theorem with schedule-specific relation and
overhead bounds.  It keeps two non-cost obligations explicit:

* semantic correctness of the complete algorithm;
* independence of the charged round cost from the fresh retry seed.

The pinned paper's Section 6 gives paper-level relation and elimination cost
estimates.  The checked machine files currently provide Howell/recovery
correctness specifications but no natural-number operation-count theorem that
instantiates the two remaining phase fields below.  The overhead field must
also charge evaluation of the bounded-search arity schedule and its explicit
value exponent; `engFullH` receives that arity as an external parameter.
-/

namespace TensorBoundaryBounds

/-- Three phase bounds on one schedule compose directly; no stronger
all-arities-uniform certificate is needed. -/
theorem along_schedule_three_phase_two_retry
    {engineCost relationCost overheadCost : ℕ → ℕ → ℕ}
    {schedule : ℕ → ℕ}
    (hengine : AlongScheduleSubexponential engineCost schedule)
    (hrelation : AlongScheduleSubexponential relationCost schedule)
    (hoverhead : AlongScheduleSubexponential overheadCost schedule) :
    AlongScheduleSubexponential
      (TwoRetryAdapterCost engineCost relationCost overheadCost) schedule := by
  intro k hk
  obtain ⟨Ce, hCe⟩ := hengine k hk
  obtain ⟨Cr, hCr⟩ := hrelation k hk
  obtain ⟨Co, hCo⟩ := hoverhead k hk
  refine ⟨2 * (Ce + Cr + Co), fun L ↦ ?_⟩
  let P := 2 ^ (L / k)
  have hsum :
      engineCost (schedule L) L + relationCost (schedule L) L +
          overheadCost (schedule L) L ≤
        (Ce + Cr + Co) * P := by
    calc
      engineCost (schedule L) L + relationCost (schedule L) L +
          overheadCost (schedule L) L ≤
        Ce * P + Cr * P + Co * P :=
          Nat.add_le_add
            (Nat.add_le_add (hCe L) (hCr L)) (hCo L)
      _ = (Ce + Cr + Co) * P := by ring
  unfold TwoRetryAdapterCost AdapterRoundPhaseCost
  calc
    2 * (engineCost (schedule L) L + relationCost (schedule L) L +
        overheadCost (schedule L) L) ≤
      2 * ((Ce + Cr + Co) * P) := Nat.mul_le_mul_left 2 hsum
    _ = (2 * (Ce + Cr + Co)) * 2 ^ (L / k) := by
      dsimp [P]
      ring

/-- The exact remaining certificate after instantiating the complete concrete
engine phase.  The propositions are fields so a cost proof cannot silently
stand in for semantic correctness or retry-cost independence. -/
structure ConcreteScheduledRemainingPhasesCertificate
    (SemanticallyCorrect RoundCostSeedIndependent : Prop)
    (relationCost overheadCost : ℕ → ℕ → ℕ) where
  semantic_correct : SemanticallyCorrect
  round_cost_seed_independent : RoundCostSeedIndependent
  relation_along_schedule :
    AlongScheduleSubexponential relationCost ProductionGrowingSchedule
  overhead_along_schedule :
    AlongScheduleSubexponential overheadCost ProductionGrowingSchedule

/-- Strongest checked schedule-specific adapter result currently supported by
the concrete engine theorem.  Only relation/linear-algebra cost, schedule and
value-bound evaluation plus recovery/verification cost, semantic correctness,
and seed-independent round charging remain as named premises. -/
theorem concrete_scheduled_remaining_phases_imply_adapter_subexponential
    {SemanticallyCorrect RoundCostSeedIndependent : Prop}
    {relationCost overheadCost : ℕ → ℕ → ℕ}
    (certificate : ConcreteScheduledRemainingPhasesCertificate
      SemanticallyCorrect RoundCostSeedIndependent relationCost overheadCost) :
    SemanticallyCorrect ∧ RoundCostSeedIndependent ∧
      AlongScheduleSubexponential
        (TwoRetryAdapterCost
          ConcreteExplicitEngineCost relationCost overheadCost)
        ProductionGrowingSchedule := by
  exact ⟨certificate.semantic_correct,
    certificate.round_cost_seed_independent,
    along_schedule_three_phase_two_retry
      concreteExplicitEngineCost_along_schedule
      certificate.relation_along_schedule
      certificate.overhead_along_schedule⟩

end TensorBoundaryBounds
