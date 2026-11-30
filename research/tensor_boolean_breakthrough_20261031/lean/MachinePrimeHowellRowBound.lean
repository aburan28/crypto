import MachinePrimeHowellBitCost

/-!
# Four-row prime-order Howell specialization

The pinned formal machine accepts every relation-row count `s ≥ 4`.  In the
prime-order singleton specialization, choosing `s = 4` therefore makes the
input to the executable eager Howell solver a `Fin 4` family.  This is a
specialization of the checked Lean machine; the paper's displayed Algorithm H
uses the more conservative choice `s ≥ 12`.

This file proves the four-row machine output theorem, turns the scheduled row
function into the constant polynomial `4 * (L+1)^0`, and instantiates the
conditional bit-work adapter without a remaining row-growth hypothesis.
-/

namespace TensorBoundaryBounds.PrimeHowellRowBound

open PrimeHowellEagerCost PrimeHowellBitCost

/-- The exact relation-row count used by the specialized prime-order machine. -/
def PrimeOrderHowellRows (_m _L : ℕ) : ℕ := 4

@[simp] theorem primeOrderHowellRows_eq (m L : ℕ) :
    PrimeOrderHowellRows m L = 4 := rfl

/-- The machine row count is a degree-zero length polynomial. -/
theorem primeOrderHowellRows_polynomial_bound :
    ∀ m L, PrimeOrderHowellRows m L ≤ 4 * (L + 1) ^ 0 := by
  simp

/-- One actual four-row eager call has the fixed coefficient `150`.  The five
unit-cost hypotheses remain explicit. -/
theorem fourRowEagerPrimeHowellBitWork_le
    {N : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin 4 → Fin 4 → ZMod N)
    (modulusBits ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost constant degree : ℕ)
    (hRing : ringBitCost ≤ constant * (modulusBits + 1) ^ degree)
    (hInverse : inverseBitCost ≤ constant * (modulusBits + 1) ^ degree)
    (hZeroTest : zeroTestBitCost ≤ constant * (modulusBits + 1) ^ degree)
    (hWrite : writeBitCost ≤ constant * (modulusBits + 1) ^ degree)
    (hConversion : conversionBitCost ≤
      constant * (modulusBits + 1) ^ degree) :
    EagerPrimeHowellBitWork μ ringBitCost inverseBitCost zeroTestBitCost
        writeBitCost conversionBitCost ≤
      150 * (constant * (modulusBits + 1) ^ degree) := by
  simpa using eagerPrimeHowellBitWork_le μ modulusBits ringBitCost
    inverseBitCost zeroTestBitCost writeBitCost conversionBitCost constant
    degree hRing hInverse hZeroTest hWrite hConversion

/-- With the row premise instantiated, only the five common unit-cost bounds
are needed for the explicit scheduled polynomial envelope. -/
theorem primeOrderFourRowScheduledBitWork_le_lengthPolynomial
    (ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (unitCoefficient unitDegree : ℕ)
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
      EagerHowellScheduledBitWork PrimeOrderHowellRows ringBitCost
          inverseBitCost zeroTestBitCost writeBitCost conversionBitCost m L ≤
        LengthPolynomialCost (150 * unitCoefficient) unitDegree m L := by
  simpa using eagerHowellScheduledBitWork_le_lengthPolynomial
    PrimeOrderHowellRows ringBitCost inverseBitCost zeroTestBitCost
    writeBitCost conversionBitCost 4 0 unitCoefficient unitDegree
    primeOrderHowellRows_polynomial_bound ringBound inverseBound zeroTestBound
    writeBound conversionBound

theorem primeOrderFourRowScheduledBitWork_along_production_schedule
    (ringBitCost inverseBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (unitCoefficient unitDegree : ℕ)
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
      (EagerHowellScheduledBitWork PrimeOrderHowellRows ringBitCost
        inverseBitCost zeroTestBitCost writeBitCost conversionBitCost)
      ProductionGrowingSchedule := by
  exact eagerHowellScheduledBitWork_along_production_schedule
    PrimeOrderHowellRows ringBitCost inverseBitCost zeroTestBitCost
    writeBitCost conversionBitCost 4 0 unitCoefficient unitDegree
    primeOrderHowellRows_polynomial_bound ringBound inverseBound zeroTestBound
    writeBound conversionBound

/-- The conditional adapter with the row-count obligation discharged by the
exact four-row prime-order specialization. -/
theorem primeOrderFourRow_bit_bounds_imply_adapter_subexponential
    {SemanticallyCorrect RoundCostSeedIndependent : Prop}
    {relationCost otherOverhead : ℕ → ℕ → ℕ}
    (ringBitCost inverseBitCost zeroTestBitCost writeBitCost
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
    (unitCoefficient unitDegree : ℕ)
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
          (EagerHowellAugmentedOverhead otherOverhead PrimeOrderHowellRows
            ringBitCost inverseBitCost zeroTestBitCost writeBitCost
            conversionBitCost))
        ProductionGrowingSchedule := by
  exact eagerHowell_bit_bounds_imply_adapter_subexponential
    PrimeOrderHowellRows ringBitCost inverseBitCost zeroTestBitCost
    writeBitCost conversionBitCost semanticCorrect roundCostSeedIndependent
    relationCoefficient relationPolynomialCoefficient relationDegree
    relationCoefficientPositive relationBound otherCoefficient otherDegree
    otherBound 4 0 unitCoefficient unitDegree
    primeOrderHowellRows_polynomial_bound ringBound inverseBound zeroTestBound
    writeBound conversionBound

end TensorBoundaryBounds.PrimeHowellRowBound

namespace TensorBoundaryBounds

open Classical in
/-- The checked prime-order round specialized to exactly four relation rows and
the eager solver.  Coverage, draw count, group semantics, and final
verification remain the same explicit premises as in the general theorem. -/
theorem machineRoundSpec_primeOrder_fourRow_eager_output
    {p : ℕ} [Fact p.Prime] (hp2 : p ≠ 2) (n a b : ℕ)
    (a_lt : a < p) (b_lt : b < p)
    (T : Finset (ZMod p))
    (cardBelow : T.card < p)
    (minimalRoot : (T.card - 1) ^ (n + 1) < p)
    (rootCovers : p ≤ T.card ^ (n + 1))
    (memberBound : ∀ x ∈ T, x.val ≤ T.card)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    {N draws : ℕ} [Fact N.Prime] [NeZero N] [NeZero draws]
    (H1 H2 P Q : (ECDLP.L51.Wc p a b).toAffine.Point)
    (hN : ∀ R : (ECDLP.L51.Wc p a b).toAffine.Point, N • R = 0)
    (hsurj : Function.Surjective (ECDLP.L114.evG ![H1, H2, P, Q] hN))
    (largeOrder :
      8 * sInf {B | p ≤ B ^ (n + 1)} ≤ N)
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card (ECDLP.L51.Wc p a b).toAffine.Point ≤
      (((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card : ℝ))
    (enoughDraws :
      2 * (((2 * sInf {B | p ≤ B ^ (n + 1)} + 4 : ℕ) : ℝ)) ≤
        c * draws)
    (d : ℤ) (hQ : Q = d • P) :
    let B := sInf {B | p ≤ B ^ (n + 1)}
    let q : Fin 1 → ℕ := fun _ => N
    let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
      intro i
      fin_cases i
      simp [q, ECDLP.L114.cofac]
    let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
    let R := machineRoundSpec (N := N) (s := 4) (draws := draws)
      n a b V hN nonsingular
    let Ω := Fin draws → (Fin 4 → ZMod N)
    ∃ ν : ℕ, ν < 8 * B ∧ ∃ tags : Ω,
      R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift ν) [] draws tags) ∧
      ¬ (N : ℤ) ∣
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift ν) [] draws tags) -
          Matrix.scalar (Fin (2 * B)) (ν : ℤ)).det ∧
      let μ : Fin 1 → Fin 4 → Fin 4 → ZMod N := fun i =>
        ECDLP.L114.combHom
          (ECDLP.L114.rho (Dvd.intro _ (hqM i)))
          (ECDLP.L114.kerMat (q i)
            (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
              (R.shift (ν : ℤ)) [] draws tags))
            (R.Rint (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
              (R.shift (ν : ℤ)) [] draws tags)) (ν : ℤ))
          (fun r => tags (R.pos
            (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
              (R.shift (ν : ℤ)) [] draws tags) r))
      let res : Fin 1 → Option ℤ := fun i =>
        (PrimeHowellEagerCost.eagerPrimeHowell (μ i)).1
      ∃ o, ECDLP.L114.runFinal q P Q res = some o ∧ o • P = Q := by
  dsimp only
  let B := sInf {B | p ≤ B ^ (n + 1)}
  let q : Fin 1 → ℕ := fun _ => N
  let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
    intro i
    fin_cases i
    simp [q, ECDLP.L114.cofac]
  let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
  let R := machineRoundSpec (N := N) (s := 4) (draws := draws)
    n a b V hN nonsingular
  have success := machineRoundSpec_primeOrder_output (s := 4) hp2 n a b
    a_lt b_lt T cardBelow minimalRoot rootCovers memberBound nonsingular
    H1 H2 P Q hN hsurj (by norm_num) largeOrder c cNonnegative cAtMostOne
    coverage enoughDraws d hQ
  dsimp only at success
  obtain ⟨ν, hν, tags, hAcc, hBlock, hFinish⟩ := success
  let μ : Fin 1 → Fin 4 → Fin 4 → ZMod N := fun i =>
    ECDLP.L114.combHom
      (ECDLP.L114.rho (Dvd.intro _ (hqM i)))
      (ECDLP.L114.kerMat (q i)
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift (ν : ℤ)) [] draws tags))
        (R.Rint (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift (ν : ℤ)) [] draws tags)) (ν : ℤ))
      (fun r => tags (R.pos
        (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift (ν : ℤ)) [] draws tags) r))
  let res : Fin 1 → Option ℤ := fun i =>
    (PrimeHowellEagerCost.eagerPrimeHowell (μ i)).1
  refine ⟨ν, hν, tags, hAcc, hBlock, ?_⟩
  exact hFinish res fun i => PrimeHowellEagerCost.eagerPrimeHowell_spec (μ i)

end TensorBoundaryBounds
