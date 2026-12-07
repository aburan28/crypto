import MachinePrimeHowellEagerCost
import ECDLPScheduledPhaseBounds

/-!
# Conditional bit-cost bridge for eager prime-order Howell recovery

`MachinePrimeHowellEagerCost` proves an exact value refinement and the unit-work
bound `36*s+6`.  This file prices those units without pretending that Mathlib's
`ZMod` evaluator already has a checked Turing-machine runtime theorem.

Five supplied costs remain explicit: modular ring arithmetic, modular inverse,
zero testing, array writing, and residue conversion.  The fixed-instance
theorem charges every unit by their maximum.  The scheduled theorem assumes a
polynomial row-count bound and a common polynomial upper bound for all five
unit costs, then proves that Howell recovery is subexponential on the concrete
production schedule.  A final adapter theorem retains all other overhead,
relation, semantic, and retry-independence obligations.
-/

namespace TensorBoundaryBounds.PrimeHowellBitCost

open PrimeHowellEagerCost

/-- Conservative price of one charged solver unit.  Distinct operation classes
remain visible even though the existing natural counter records only their
sum. -/
def HowellUnitBitCost
    (ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ) : ℕ :=
  max ringBitCost
    (max inverseBitCost
      (max zeroTestBitCost (max writeBitCost conversionBitCost)))

theorem howellUnitBitCost_le
    (ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost commonBound : ℕ)
    (hRing : ringBitCost ≤ commonBound)
    (hInverse : inverseBitCost ≤ commonBound)
    (hZeroTest : zeroTestBitCost ≤ commonBound)
    (hWrite : writeBitCost ≤ commonBound)
    (hConversion : conversionBitCost ≤ commonBound) :
    HowellUnitBitCost ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost ≤ commonBound := by
  unfold HowellUnitBitCost
  exact max_le hRing (max_le hInverse
    (max_le hZeroTest (max_le hWrite hConversion)))

/-- Abstract bit work of the actual eager solver under supplied operation
prices.  Using the maximum is conservative and does not infer a runtime for
any operation. -/
def EagerPrimeHowellBitWork {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N)
    (ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ) : ℕ :=
  (eagerPrimeHowell μ).2 *
    HowellUnitBitCost ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost

/-- Fixed-instance conditional bit bound.  All five per-unit hypotheses are
explicit; in particular, `inverseBitCost` must account for the pinned
`Nat.gcdA` implementation used by `ZMod.inv`. -/
theorem eagerPrimeHowellBitWork_le
    {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N)
    (modulusBits ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost constant degree : ℕ)
    (hRing : ringBitCost ≤ constant * (modulusBits + 1) ^ degree)
    (hInverse : inverseBitCost ≤ constant * (modulusBits + 1) ^ degree)
    (hZeroTest : zeroTestBitCost ≤ constant * (modulusBits + 1) ^ degree)
    (hWrite : writeBitCost ≤ constant * (modulusBits + 1) ^ degree)
    (hConversion : conversionBitCost ≤ constant * (modulusBits + 1) ^ degree) :
    EagerPrimeHowellBitWork μ ringBitCost inverseBitCost zeroTestBitCost
        writeBitCost conversionBitCost ≤
      (36 * s + 6) * (constant * (modulusBits + 1) ^ degree) := by
  unfold EagerPrimeHowellBitWork
  exact Nat.mul_le_mul (eagerPrimeHowell_linear_cost μ)
    (howellUnitBitCost_le _ _ _ _ _ _
      hRing hInverse hZeroTest hWrite hConversion)

/-- Size-level scheduled Howell bit work.  This is the envelope consumed by
the asymptotic adapter; the fixed-instance theorem above connects the actual
solver to the same `36*s+6` factor. -/
def EagerHowellScheduledBitWork
    (rows ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (m L : ℕ) : ℕ :=
  (36 * rows m L + 6) *
    HowellUnitBitCost (ringBitCost m L) (inverseBitCost m L)
      (zeroTestBitCost m L) (writeBitCost m L) (conversionBitCost m L)

/-- Direct bridge from one actual eager solver call into its size-level
scheduled envelope.  The only shape premise is that the scheduled row bound
covers the concrete input cardinality. -/
theorem eagerPrimeHowellBitWork_le_scheduled
    {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N)
    (rows ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (m L : ℕ) (hRows : s ≤ rows m L) :
    EagerPrimeHowellBitWork μ (ringBitCost m L) (inverseBitCost m L)
        (zeroTestBitCost m L) (writeBitCost m L) (conversionBitCost m L) ≤
      EagerHowellScheduledBitWork rows ringBitCost inverseBitCost
        zeroTestBitCost writeBitCost conversionBitCost m L := by
  unfold EagerPrimeHowellBitWork EagerHowellScheduledBitWork
  apply Nat.mul_le_mul_right
  calc
    (eagerPrimeHowell μ).2 ≤ 36 * s + 6 := eagerPrimeHowell_linear_cost μ
    _ ≤ 36 * rows m L + 6 :=
      Nat.add_le_add_right (Nat.mul_le_mul_left 36 hRows) 6

/-- Explicit polynomial upper envelope obtained from a polynomial row count
and one common polynomial bound on every charged unit class. -/
theorem eagerHowellScheduledBitWork_le_lengthPolynomial
    (rows ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (rowCoefficient rowDegree unitCoefficient unitDegree : ℕ)
    (rowBound : ∀ m L,
      rows m L ≤ rowCoefficient * (L + 1) ^ rowDegree)
    (ringBound : ∀ m L,
      ringBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (inverseBound : ∀ m L,
      inverseBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (zeroTestBound : ∀ m L,
      zeroTestBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (writeBound : ∀ m L,
      writeBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (conversionBound : ∀ m L,
      conversionBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree) :
    ∀ m L,
      EagerHowellScheduledBitWork rows ringBitCost inverseBitCost
          zeroTestBitCost writeBitCost conversionBitCost m L ≤
        LengthPolynomialCost
          ((36 * rowCoefficient + 6) * unitCoefficient)
          (rowDegree + unitDegree) m L := by
  intro m L
  let rowPower := (L + 1) ^ rowDegree
  let unitPower := (L + 1) ^ unitDegree
  have hRowPower : 1 ≤ rowPower := by
    dsimp [rowPower]
    exact Nat.one_le_pow' rowDegree L
  have hRows :
      36 * rows m L + 6 ≤ (36 * rowCoefficient + 6) * rowPower := by
    calc
      36 * rows m L + 6 ≤ 36 * (rowCoefficient * rowPower) + 6 :=
        Nat.add_le_add_right (Nat.mul_le_mul_left 36 (rowBound m L)) 6
      _ ≤ 36 * (rowCoefficient * rowPower) + 6 * rowPower :=
        Nat.add_le_add_left (Nat.mul_le_mul_left 6 hRowPower) _
      _ = (36 * rowCoefficient + 6) * rowPower := by ring
  have hUnit : HowellUnitBitCost
      (ringBitCost m L) (inverseBitCost m L) (zeroTestBitCost m L)
      (writeBitCost m L) (conversionBitCost m L) ≤
        unitCoefficient * unitPower :=
    howellUnitBitCost_le _ _ _ _ _ _
      (ringBound m L) (inverseBound m L) (zeroTestBound m L)
      (writeBound m L) (conversionBound m L)
  calc
    EagerHowellScheduledBitWork rows ringBitCost inverseBitCost
        zeroTestBitCost writeBitCost conversionBitCost m L ≤
      ((36 * rowCoefficient + 6) * rowPower) *
        (unitCoefficient * unitPower) := Nat.mul_le_mul hRows hUnit
    _ = LengthPolynomialCost
        ((36 * rowCoefficient + 6) * unitCoefficient)
        (rowDegree + unitDegree) m L := by
      simp only [LengthPolynomialCost, rowPower, unitPower, pow_add]
      ring

/-- The actual eager call, not only its abstract scheduled envelope, inherits
the explicit length-polynomial bound when its row count is covered. -/
theorem eagerPrimeHowellBitWork_le_lengthPolynomial
    {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N)
    (rows ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (rowCoefficient rowDegree unitCoefficient unitDegree m L : ℕ)
    (hRows : s ≤ rows m L)
    (rowBound : ∀ m L,
      rows m L ≤ rowCoefficient * (L + 1) ^ rowDegree)
    (ringBound : ∀ m L,
      ringBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (inverseBound : ∀ m L,
      inverseBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (zeroTestBound : ∀ m L,
      zeroTestBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (writeBound : ∀ m L,
      writeBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (conversionBound : ∀ m L,
      conversionBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree) :
    EagerPrimeHowellBitWork μ (ringBitCost m L) (inverseBitCost m L)
        (zeroTestBitCost m L) (writeBitCost m L) (conversionBitCost m L) ≤
      LengthPolynomialCost
        ((36 * rowCoefficient + 6) * unitCoefficient)
        (rowDegree + unitDegree) m L := by
  exact le_trans
    (eagerPrimeHowellBitWork_le_scheduled μ rows ringBitCost inverseBitCost
      zeroTestBitCost writeBitCost conversionBitCost m L hRows)
    (eagerHowellScheduledBitWork_le_lengthPolynomial rows ringBitCost
      inverseBitCost zeroTestBitCost writeBitCost conversionBitCost
      rowCoefficient rowDegree unitCoefficient unitDegree rowBound ringBound
      inverseBound zeroTestBound writeBound conversionBound m L)

theorem eagerHowellScheduledBitWork_along_production_schedule
    (rows ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (rowCoefficient rowDegree unitCoefficient unitDegree : ℕ)
    (rowBound : ∀ m L,
      rows m L ≤ rowCoefficient * (L + 1) ^ rowDegree)
    (ringBound : ∀ m L,
      ringBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (inverseBound : ∀ m L,
      inverseBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (zeroTestBound : ∀ m L,
      zeroTestBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (writeBound : ∀ m L,
      writeBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (conversionBound : ∀ m L,
      conversionBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree) :
    AlongScheduleSubexponential
      (EagerHowellScheduledBitWork rows ringBitCost inverseBitCost
        zeroTestBitCost writeBitCost conversionBitCost)
      ProductionGrowingSchedule := by
  apply alongScheduleSubexponential_of_le
    (eagerHowellScheduledBitWork_le_lengthPolynomial
      rows ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost rowCoefficient rowDegree unitCoefficient unitDegree
      rowBound ringBound inverseBound zeroTestBound writeBound conversionBound)
  exact lengthPolynomialCost_along_schedule
    ((36 * rowCoefficient + 6) * unitCoefficient)
    (rowDegree + unitDegree) ProductionGrowingSchedule

theorem alongScheduleSubexponential_add
    {left right : ℕ → ℕ → ℕ} {schedule : ℕ → ℕ}
    (hleft : AlongScheduleSubexponential left schedule)
    (hright : AlongScheduleSubexponential right schedule) :
    AlongScheduleSubexponential (fun m L => left m L + right m L) schedule := by
  intro k hk
  obtain ⟨Cl, hCl⟩ := hleft k hk
  obtain ⟨Cr, hCr⟩ := hright k hk
  refine ⟨Cl + Cr, fun L => ?_⟩
  calc
    left (schedule L) L + right (schedule L) L ≤
        Cl * 2 ^ (L / k) + Cr * 2 ^ (L / k) :=
      Nat.add_le_add (hCl L) (hCr L)
    _ = (Cl + Cr) * 2 ^ (L / k) := by ring

def EagerHowellAugmentedOverhead
    (otherOverhead rows ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (m L : ℕ) : ℕ :=
  otherOverhead m L +
    EagerHowellScheduledBitWork rows ringBitCost inverseBitCost zeroTestBitCost
      writeBitCost conversionBitCost m L

/-- Conditional adapter composition with the eager Howell bit-work component
filled in.  Relation cost, non-Howell overhead, semantics, retry independence,
row growth, and all modular unit costs remain explicit premises. -/
theorem eagerHowell_bit_bounds_imply_adapter_subexponential
    {SemanticallyCorrect RoundCostSeedIndependent : Prop}
    {relationCost otherOverhead : ℕ → ℕ → ℕ}
    (rows ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (semanticCorrect : SemanticallyCorrect)
    (roundCostSeedIndependent : RoundCostSeedIndependent)
    (relationCoefficient relationPolynomialCoefficient relationDegree : ℕ)
    (relationCoefficientPositive : 0 < relationCoefficient)
    (relationBound : ∀ m L,
      relationCost m L ≤ DenseRelationPolynomialEnvelope relationCoefficient
        relationPolynomialCoefficient relationDegree m L)
    (otherCoefficient otherDegree : ℕ)
    (otherBound : ∀ m L,
      otherOverhead m L ≤
        LengthPolynomialCost otherCoefficient otherDegree m L)
    (rowCoefficient rowDegree unitCoefficient unitDegree : ℕ)
    (rowBound : ∀ m L,
      rows m L ≤ rowCoefficient * (L + 1) ^ rowDegree)
    (ringBound : ∀ m L,
      ringBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (inverseBound : ∀ m L,
      inverseBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (zeroTestBound : ∀ m L,
      zeroTestBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (writeBound : ∀ m L,
      writeBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (conversionBound : ∀ m L,
      conversionBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree) :
    SemanticallyCorrect ∧ RoundCostSeedIndependent ∧
      AlongScheduleSubexponential
        (TwoRetryAdapterCost ConcreteExplicitEngineCost relationCost
          (EagerHowellAugmentedOverhead otherOverhead rows ringBitCost
            inverseBitCost zeroTestBitCost writeBitCost conversionBitCost))
        ProductionGrowingSchedule := by
  apply concrete_scheduled_remaining_phases_imply_adapter_subexponential
  exact
    { semantic_correct := semanticCorrect
      round_cost_seed_independent := roundCostSeedIndependent
      relation_along_schedule := alongScheduleSubexponential_of_le relationBound
        (denseRelationPolynomialEnvelope_along_schedule relationCoefficient
          relationPolynomialCoefficient relationDegree
          relationCoefficientPositive)
      overhead_along_schedule := by
        unfold EagerHowellAugmentedOverhead
        exact alongScheduleSubexponential_add
          (alongScheduleSubexponential_of_le otherBound
            (lengthPolynomialCost_along_schedule otherCoefficient otherDegree
              ProductionGrowingSchedule))
          (eagerHowellScheduledBitWork_along_production_schedule rows
            ringBitCost inverseBitCost zeroTestBitCost writeBitCost
            conversionBitCost rowCoefficient rowDegree unitCoefficient
            unitDegree rowBound ringBound inverseBound zeroTestBound writeBound
            conversionBound) }

end TensorBoundaryBounds.PrimeHowellBitCost
