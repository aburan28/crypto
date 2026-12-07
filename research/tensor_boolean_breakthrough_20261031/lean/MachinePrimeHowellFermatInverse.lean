import TensorBoundaryBounds
import MachinePrimeHowellBitCost

/-!
# Counted Fermat inversion for prime-field Howell recovery

This file replaces the opaque inverse unit in the eager prime-field Howell
solver with executable binary exponentiation to `N - 2`.  The powering value
and multiplication count reuse the checked `countedBinaryPow` implementation.
Modular multiplication bit cost remains an explicit external price; this file
does not infer a Turing-machine cost from Mathlib's `ZMod` evaluator.
-/

namespace TensorBoundaryBounds.PrimeHowellFermatInverse

open PrimeHowellEagerCost
open PrimeHowellBitCost

/-- Executable prime-field inversion by Fermat powering. -/
def countedFermatInv {N : ℕ} [NeZero N] [Fact N.Prime]
    (a : ZMod N) : RingCounted (ZMod N) :=
  countedBinaryPow a (N - 2)

/-- For a nonzero residue, the executable Fermat power is the field inverse. -/
theorem countedFermatInv_value {N : ℕ} [NeZero N] [Fact N.Prime]
    {a : ZMod N} (ha : a ≠ 0) :
    (countedFermatInv a).value = a⁻¹ := by
  rw [countedFermatInv, countedBinaryPow_value]
  apply eq_inv_of_mul_eq_one_left
  rw [← pow_succ]
  have hN : 2 ≤ N := (Fact.out : N.Prime).two_le
  have hExponent : N - 2 + 1 = N - 1 := by omega
  rw [hExponent]
  exact ZMod.pow_card_sub_one_eq_one ha

/-- Fermat inversion uses at most two modular multiplications per bit of the
exponent `N - 2`. -/
theorem countedFermatInv_ops_le {N : ℕ} [NeZero N] [Fact N.Prime]
    (a : ZMod N) :
    (countedFermatInv a).ops ≤ 2 * Nat.size (N - 2) := by
  exact countedBinaryPow_ops_le a (N - 2)

/-! ### Split operation counter for the eager Howell implementation -/

/-- A value with separate counters for modular multiplications and all other
charged operations. -/
structure SplitCounted (α : Type*) where
  value : α
  otherOps : ℕ
  mulOps : ℕ

/-- Clear one coordinate using the executable Fermat inverse.  A successful
row costs five ordinary modular multiplications and nine other operations;
the inverse multiplications are recorded separately from both. -/
def eagerFermatClearStage {N s : ℕ} [NeZero N] [Fact N.Prime]
    (rows : EagerRows (ZMod N) s) (c : Fin 4) :
    SplitCounted (EagerRows (ZMod N) s) :=
  let p := eagerPivot rows c
  match p.1 with
  | none => ⟨rows, p.2, 0⟩
  | some q =>
      let pivotInv := countedFermatInv (rowsValue rows q c)
      let out := Vector.ofFn fun j =>
        let multiplier := rowsValue rows j c * pivotInv.value
        Vector.ofFn fun i =>
          rowsValue rows j i - multiplier * rowsValue rows q i
      ⟨out, p.2 + 9 * s, pivotInv.ops + 5 * s⟩

theorem eagerFermatClearStage_value {N s : ℕ} [NeZero N] [Fact N.Prime]
    (rows : EagerRows (ZMod N) s) (c : Fin 4) :
    rowsValue (eagerFermatClearStage rows c).value =
      PrimeHowell.clearStage (rowsValue rows) c := by
  rcases hp : eagerPivot rows c with ⟨p, pivotCost⟩
  have hpval : p = PrimeHowell.pivot (rowsValue rows) c := by
    simpa [hp] using eagerPivot_value rows c
  cases p with
  | none =>
      have hpOrig : PrimeHowell.pivot (rowsValue rows) c = none := hpval.symm
      simp [eagerFermatClearStage, hp, PrimeHowell.clearStage, hpOrig]
  | some q =>
      have hpOrig : PrimeHowell.pivot (rowsValue rows) c = some q := hpval.symm
      have hnonzero : rowsValue rows q c ≠ 0 :=
        PrimeHowell.pivot_some_nonzero hpOrig
      have hInv :
          (countedFermatInv ((rows.get q).get c)).value =
            ((rows.get q).get c)⁻¹ := by
        exact countedFermatInv_value hnonzero
      funext j i
      simp [eagerFermatClearStage, hp, rowsValue, PrimeHowell.clearStage,
        hpOrig, PrimeHowell.clearMap_apply, hInv]

theorem eagerFermatClearStage_otherOps_le {N s : ℕ}
    [NeZero N] [Fact N.Prime]
    (rows : EagerRows (ZMod N) s) (c : Fin 4) :
    (eagerFermatClearStage rows c).otherOps ≤ 10 * s := by
  rcases hp : eagerPivot rows c with ⟨p, pivotCost⟩
  have hpCost := eagerPivot_cost rows c
  rw [hp] at hpCost
  cases p <;> simp only [eagerFermatClearStage, hp] <;> omega

theorem eagerFermatClearStage_mulOps_le {N s : ℕ}
    [NeZero N] [Fact N.Prime]
    (rows : EagerRows (ZMod N) s) (c : Fin 4) :
    (eagerFermatClearStage rows c).mulOps ≤
      5 * s + 2 * Nat.size (N - 2) := by
  rcases hp : eagerPivot rows c with ⟨p, pivotCost⟩
  cases p with
  | none => simp [eagerFermatClearStage, hp]
  | some q =>
      simp only [eagerFermatClearStage, hp]
      have hinv := countedFermatInv_ops_le (rowsValue rows q c)
      omega

/-- Materialize the input and run both clearing stages, preserving the split
cost ledger. -/
def eagerFermatTwoStage {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) : SplitCounted (EagerRows (ZMod N) s) :=
  let initial := materialize μ
  let first := eagerFermatClearStage initial 0
  let second := eagerFermatClearStage first.value 1
  ⟨second.value, 5 * s + first.otherOps + second.otherOps,
    first.mulOps + second.mulOps⟩

theorem eagerFermatTwoStage_value {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) :
    rowsValue (eagerFermatTwoStage μ).value = PrimeHowell.twoStage μ := by
  rw [eagerFermatTwoStage]
  change rowsValue
      (eagerFermatClearStage (eagerFermatClearStage (materialize μ) 0).value 1).value = _
  rw [eagerFermatClearStage_value]
  rw [eagerFermatClearStage_value, rowsValue_materialize]
  rfl

theorem eagerFermatTwoStage_otherOps_le {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    (eagerFermatTwoStage μ).otherOps ≤ 25 * s := by
  have hfirst := eagerFermatClearStage_otherOps_le (materialize μ) 0
  have hsecond := eagerFermatClearStage_otherOps_le
    (eagerFermatClearStage (materialize μ) 0).value 1
  simp only [eagerFermatTwoStage]
  omega

theorem eagerFermatTwoStage_mulOps_le {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    (eagerFermatTwoStage μ).mulOps ≤
      10 * s + 4 * Nat.size (N - 2) := by
  have hfirst := eagerFermatClearStage_mulOps_le (materialize μ) 0
  have hsecond := eagerFermatClearStage_mulOps_le
    (eagerFermatClearStage (materialize μ) 0).value 1
  simp only [eagerFermatTwoStage]
  omega

/-- Complete field Howell recovery with Fermat powering also used for the
final division. -/
def eagerFermatFieldHowell {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) : SplitCounted (Option (ZMod N)) :=
  let two := eagerFermatTwoStage μ
  let p := eagerPivot two.value 3
  match p.1 with
  | none => ⟨none, two.otherOps + p.2, two.mulOps⟩
  | some i =>
      let r2 := rowsValue two.value i 2
      let r3 := rowsValue two.value i 3
      let r3Inv := countedFermatInv r3
      ⟨some (-r2 * r3Inv.value), two.otherOps + p.2 + 1,
        two.mulOps + r3Inv.ops + 1⟩

theorem eagerFermatFieldHowell_value {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    (eagerFermatFieldHowell μ).value = PrimeHowell.fieldHowell μ := by
  let two := eagerFermatTwoStage μ
  rcases hp : eagerPivot two.value 3 with ⟨p, pivotCost⟩
  have hpval : p = PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 := by
    calc
      p = PrimeHowell.pivot (rowsValue two.value) 3 := by
        simpa [hp] using eagerPivot_value two.value 3
      _ = PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 := by
        rw [eagerFermatTwoStage_value]
  cases p with
  | none =>
      have hpOrig : PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 = none :=
        hpval.symm
      simp [eagerFermatFieldHowell, two, hp, PrimeHowell.fieldHowell, hpOrig]
  | some q =>
      have hpOrig : PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 = some q :=
        hpval.symm
      have hnonzero : PrimeHowell.twoStage μ q 3 ≠ 0 :=
        PrimeHowell.pivot_some_nonzero hpOrig
      simp [eagerFermatFieldHowell, two, hp, PrimeHowell.fieldHowell, hpOrig,
        eagerFermatTwoStage_value, countedFermatInv_value hnonzero, div_eq_mul_inv]

theorem eagerFermatFieldHowell_otherOps_le {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    (eagerFermatFieldHowell μ).otherOps ≤ 26 * s + 1 := by
  let two := eagerFermatTwoStage μ
  rcases hp : eagerPivot two.value 3 with ⟨p, pivotCost⟩
  have htwo := eagerFermatTwoStage_otherOps_le μ
  have hpCost := eagerPivot_cost two.value 3
  rw [hp] at hpCost
  cases p <;> simp only [eagerFermatFieldHowell, two, hp] <;> omega

theorem eagerFermatFieldHowell_mulOps_le {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    (eagerFermatFieldHowell μ).mulOps ≤
      10 * s + 6 * Nat.size (N - 2) + 1 := by
  let two := eagerFermatTwoStage μ
  rcases hp : eagerPivot two.value 3 with ⟨p, pivotCost⟩
  have htwo := eagerFermatTwoStage_mulOps_le μ
  cases p with
  | none =>
      simp only [eagerFermatFieldHowell, two, hp]
      omega
  | some q =>
      simp only [eagerFermatFieldHowell, two, hp]
      have hinv := countedFermatInv_ops_le
        (rowsValue (eagerFermatTwoStage μ).value q 3)
      omega

/-- Convert the successful prime-field output to its canonical integer
representative, charging conversion as one non-multiplication operation. -/
def eagerFermatPrimeHowell {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) : SplitCounted (Option ℤ) :=
  let result := eagerFermatFieldHowell μ
  match result.value with
  | none => ⟨none, result.otherOps, result.mulOps⟩
  | some z => ⟨some (z.val : ℤ), result.otherOps + 1, result.mulOps⟩

theorem eagerFermatPrimeHowell_value {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    (eagerFermatPrimeHowell μ).value = PrimeHowell.primeHowell μ := by
  rcases hr : eagerFermatFieldHowell μ with ⟨result, otherOps, mulOps⟩
  have hvalue := eagerFermatFieldHowell_value μ
  rw [hr] at hvalue
  cases result <;>
    simp [eagerFermatPrimeHowell, hr, PrimeHowell.primeHowell, ← hvalue]

theorem eagerFermatPrimeHowell_spec {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    ECDLP.L114.HowellSpec μ (eagerFermatPrimeHowell μ).value := by
  rw [eagerFermatPrimeHowell_value]
  exact PrimeHowell.primeHowell_spec μ

theorem eagerFermatPrimeHowell_otherOps_le {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    (eagerFermatPrimeHowell μ).otherOps ≤ 26 * s + 2 := by
  rcases hr : eagerFermatFieldHowell μ with ⟨result, otherOps, mulOps⟩
  have hcost := eagerFermatFieldHowell_otherOps_le μ
  rw [hr] at hcost
  change otherOps ≤ 26 * s + 1 at hcost
  cases result <;>
    simp only [eagerFermatPrimeHowell, hr] <;> omega

theorem eagerFermatPrimeHowell_mulOps_le {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    (eagerFermatPrimeHowell μ).mulOps ≤
      10 * s + 6 * Nat.size (N - 2) + 1 := by
  rcases hr : eagerFermatFieldHowell μ with ⟨result, otherOps, mulOps⟩
  have hcost := eagerFermatFieldHowell_mulOps_le μ
  rw [hr] at hcost
  cases result <;> simpa [eagerFermatPrimeHowell, hr] using hcost

/-! ### Bit-cost bridge with no inverse-cost premise -/

/-- Conservative price for each charged operation other than modular
multiplication. -/
def HowellOtherUnitBitCost
    (addSubNegBitCost zeroTestBitCost writeBitCost conversionBitCost : ℕ) : ℕ :=
  max addSubNegBitCost
    (max zeroTestBitCost (max writeBitCost conversionBitCost))

theorem howellOtherUnitBitCost_le
    (addSubNegBitCost zeroTestBitCost writeBitCost conversionBitCost
      commonBound : ℕ)
    (hAddSubNeg : addSubNegBitCost ≤ commonBound)
    (hZeroTest : zeroTestBitCost ≤ commonBound)
    (hWrite : writeBitCost ≤ commonBound)
    (hConversion : conversionBitCost ≤ commonBound) :
    HowellOtherUnitBitCost addSubNegBitCost zeroTestBitCost writeBitCost
      conversionBitCost ≤ commonBound := by
  exact max_le hAddSubNeg (max_le hZeroTest (max_le hWrite hConversion))

/-- Bit work of the actual split-counter implementation.  Modular
multiplication has its own supplied price; no inverse price appears. -/
def EagerFermatPrimeHowellBitWork {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N)
    (addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ) : ℕ :=
  (eagerFermatPrimeHowell μ).otherOps *
      HowellOtherUnitBitCost addSubNegBitCost zeroTestBitCost writeBitCost
        conversionBitCost +
    (eagerFermatPrimeHowell μ).mulOps * mulBitCost

/-- Direct bit-work bound for an arbitrary row count.  The two operation
classes remain separate in the conclusion. -/
theorem eagerFermatPrimeHowellBitWork_le {N s : ℕ}
    [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N)
    (addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ) :
    EagerFermatPrimeHowellBitWork μ addSubNegBitCost mulBitCost
        zeroTestBitCost writeBitCost conversionBitCost ≤
      (26 * s + 2) *
          HowellOtherUnitBitCost addSubNegBitCost zeroTestBitCost writeBitCost
            conversionBitCost +
        (10 * s + 6 * Nat.size (N - 2) + 1) * mulBitCost := by
  unfold EagerFermatPrimeHowellBitWork
  exact Nat.add_le_add
    (Nat.mul_le_mul_right _ (eagerFermatPrimeHowell_otherOps_le μ))
    (Nat.mul_le_mul_right _ (eagerFermatPrimeHowell_mulOps_le μ))

/-- The Fermat exponent is no wider than the modulus. -/
theorem fermatExponent_size_le (N : ℕ) : Nat.size (N - 2) ≤ Nat.size N := by
  exact Nat.size_le_size (Nat.sub_le N 2)

/-- Four-row fixed-instance bound with the inverse implementation exposed.
There are at most `106` other operations and `6*size(N)+41` modular
multiplications. -/
theorem fourRowEagerFermatPrimeHowellBitWork_le {N : ℕ}
    [NeZero N] [Fact N.Prime]
    (μ : Fin 4 → Fin 4 → ZMod N)
    (addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ) :
    EagerFermatPrimeHowellBitWork μ addSubNegBitCost mulBitCost
        zeroTestBitCost writeBitCost conversionBitCost ≤
      106 * HowellOtherUnitBitCost addSubNegBitCost zeroTestBitCost
          writeBitCost conversionBitCost +
        (6 * Nat.size N + 41) * mulBitCost := by
  refine (eagerFermatPrimeHowellBitWork_le μ addSubNegBitCost mulBitCost
    zeroTestBitCost writeBitCost conversionBitCost).trans ?_
  apply Nat.add_le_add
  · rfl
  · apply Nat.mul_le_mul_right
    have hSize := fermatExponent_size_le N
    omega

/-- Scheduled four-row work at modulus-bit upper bound `L`. -/
def FourRowFermatHowellScheduledBitWork
    (addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (m L : ℕ) : ℕ :=
  106 * HowellOtherUnitBitCost (addSubNegBitCost m L) (zeroTestBitCost m L)
      (writeBitCost m L) (conversionBitCost m L) +
    (6 * L + 41) * mulBitCost m L

/-- One actual four-row call is covered by the scheduled work whenever `L`
covers the modulus bit length. -/
theorem fourRowEagerFermatPrimeHowellBitWork_le_scheduled
    {N : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin 4 → Fin 4 → ZMod N)
    (addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (m L : ℕ) (hBits : Nat.size N ≤ L) :
    EagerFermatPrimeHowellBitWork μ (addSubNegBitCost m L)
        (mulBitCost m L) (zeroTestBitCost m L) (writeBitCost m L)
        (conversionBitCost m L) ≤
      FourRowFermatHowellScheduledBitWork addSubNegBitCost mulBitCost
        zeroTestBitCost writeBitCost conversionBitCost m L := by
  refine (fourRowEagerFermatPrimeHowellBitWork_le μ
    (addSubNegBitCost m L) (mulBitCost m L) (zeroTestBitCost m L)
    (writeBitCost m L) (conversionBitCost m L)).trans ?_
  unfold FourRowFermatHowellScheduledBitWork
  apply Nat.add_le_add_left
  exact Nat.mul_le_mul_right _ (Nat.add_le_add_right
    (Nat.mul_le_mul_left 6 hBits) 41)

/-- A common polynomial bound on modular multiplication and the four other
operation classes gives a polynomial Howell envelope without an inverse-cost
hypothesis. -/
theorem fourRowFermatHowellScheduledBitWork_le_lengthPolynomial
    (addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (unitCoefficient unitDegree : ℕ)
    (addSubNegBound : ∀ m L,
      addSubNegBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (mulBound : ∀ m L,
      mulBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (zeroTestBound : ∀ m L,
      zeroTestBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (writeBound : ∀ m L,
      writeBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (conversionBound : ∀ m L,
      conversionBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree) :
    ∀ m L,
      FourRowFermatHowellScheduledBitWork addSubNegBitCost mulBitCost
          zeroTestBitCost writeBitCost conversionBitCost m L ≤
        LengthPolynomialCost (147 * unitCoefficient) (unitDegree + 1) m L := by
  intro m L
  let unitPower := (L + 1) ^ unitDegree
  have hOther : HowellOtherUnitBitCost (addSubNegBitCost m L)
      (zeroTestBitCost m L) (writeBitCost m L) (conversionBitCost m L) ≤
        unitCoefficient * unitPower :=
    howellOtherUnitBitCost_le _ _ _ _ _
      (addSubNegBound m L) (zeroTestBound m L) (writeBound m L)
      (conversionBound m L)
  have hSum : 106 + (6 * L + 41) ≤ 147 * (L + 1) := by omega
  calc
    FourRowFermatHowellScheduledBitWork addSubNegBitCost mulBitCost
        zeroTestBitCost writeBitCost conversionBitCost m L ≤
      106 * (unitCoefficient * unitPower) +
        (6 * L + 41) * (unitCoefficient * unitPower) :=
          Nat.add_le_add (Nat.mul_le_mul_left 106 hOther)
            (Nat.mul_le_mul_left (6 * L + 41) (mulBound m L))
    _ = (106 + (6 * L + 41)) * (unitCoefficient * unitPower) := by ring
    _ ≤ (147 * (L + 1)) * (unitCoefficient * unitPower) :=
      Nat.mul_le_mul_right _ hSum
    _ = LengthPolynomialCost (147 * unitCoefficient) (unitDegree + 1) m L := by
      simp only [LengthPolynomialCost, unitPower, pow_succ]
      ring

theorem fourRowFermatHowellScheduledBitWork_along_production_schedule
    (addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (unitCoefficient unitDegree : ℕ)
    (addSubNegBound : ∀ m L,
      addSubNegBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (mulBound : ∀ m L,
      mulBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (zeroTestBound : ∀ m L,
      zeroTestBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (writeBound : ∀ m L,
      writeBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (conversionBound : ∀ m L,
      conversionBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree) :
    AlongScheduleSubexponential
      (FourRowFermatHowellScheduledBitWork addSubNegBitCost mulBitCost
        zeroTestBitCost writeBitCost conversionBitCost)
      ProductionGrowingSchedule := by
  apply alongScheduleSubexponential_of_le
    (fourRowFermatHowellScheduledBitWork_le_lengthPolynomial
      addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
      conversionBitCost unitCoefficient unitDegree addSubNegBound mulBound
      zeroTestBound writeBound conversionBound)
  exact lengthPolynomialCost_along_schedule (147 * unitCoefficient)
    (unitDegree + 1) ProductionGrowingSchedule

/-- Non-Howell overhead plus the four-row Fermat-powered Howell component. -/
def FermatHowellAugmentedOverhead
    (otherOverhead addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
      conversionBitCost : ℕ → ℕ → ℕ)
    (m L : ℕ) : ℕ :=
  otherOverhead m L +
    FourRowFermatHowellScheduledBitWork addSubNegBitCost mulBitCost
      zeroTestBitCost writeBitCost conversionBitCost m L

/-- Adapter composition for the four-row executable Fermat-powered solver.
Unlike the earlier generic Howell adapter, this statement has neither an
inverse-cost premise nor a row-growth premise. -/
theorem fourRowFermatHowell_bit_bounds_imply_adapter_subexponential
    {SemanticallyCorrect RoundCostSeedIndependent : Prop}
    {relationCost otherOverhead : ℕ → ℕ → ℕ}
    (addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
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
    (addSubNegBound : ∀ m L,
      addSubNegBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (mulBound : ∀ m L,
      mulBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (zeroTestBound : ∀ m L,
      zeroTestBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (writeBound : ∀ m L,
      writeBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree)
    (conversionBound : ∀ m L,
      conversionBitCost m L ≤ unitCoefficient * (L + 1) ^ unitDegree) :
    SemanticallyCorrect ∧ RoundCostSeedIndependent ∧
      AlongScheduleSubexponential
        (TwoRetryAdapterCost ConcreteExplicitEngineCost relationCost
          (FermatHowellAugmentedOverhead otherOverhead addSubNegBitCost
            mulBitCost zeroTestBitCost writeBitCost conversionBitCost))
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
        unfold FermatHowellAugmentedOverhead
        exact alongScheduleSubexponential_add
          (alongScheduleSubexponential_of_le otherBound
            (lengthPolynomialCost_along_schedule otherCoefficient otherDegree
              ProductionGrowingSchedule))
          (fourRowFermatHowellScheduledBitWork_along_production_schedule
            addSubNegBitCost mulBitCost zeroTestBitCost writeBitCost
            conversionBitCost unitCoefficient unitDegree addSubNegBound mulBound
            zeroTestBound writeBound conversionBound) }


/-! ### Read-priced recovery with executable Fermat inversion -/

open PrimeHowellCost


/-- Supplied prices excluding inversion, which is implemented by Fermat powering. -/
structure FermatHowellPrices where
  read : ℕ
  zeroTest : ℕ
  multiply : ℕ
  subtract : ℕ
  write : ℕ

def FermatHowellPrices.withInverseBound (prices : FermatHowellPrices) (N : ℕ) :
    HowellOperationPrices :=
  ⟨prices.read, prices.zeroTest, 2 * Nat.size (N - 2) * prices.multiply,
    prices.multiply, prices.subtract, prices.write⟩

def pricedFermatClearStage {N s : ℕ} [NeZero N] [Fact N.Prime]
    (rows : EagerRows (ZMod N) s) (c : Fin 4) (prices : FermatHowellPrices) :
    Counted (EagerRows (ZMod N) s) :=
  let p := pricedEagerPivot rows c (prices.withInverseBound N)
  match p.1 with
  | none => (rows, p.2)
  | some q =>
    let inverse := countedFermatInv (rowsValue rows q c)
    let out := Vector.ofFn fun j =>
      let multiplier := rowsValue rows j c * inverse.value
      Vector.ofFn fun i => rowsValue rows j i - multiplier * rowsValue rows q i
    (out, p.2 + (9 * s + 1) * prices.read + inverse.ops * prices.multiply +
      s * (5 * prices.multiply + 4 * prices.subtract + 5 * prices.write))

theorem pricedFermatClearStage_value {N s : ℕ} [NeZero N] [Fact N.Prime]
    (rows : EagerRows (ZMod N) s) (c : Fin 4) (prices : FermatHowellPrices) :
    rowsValue (pricedFermatClearStage rows c prices).1 =
      PrimeHowell.clearStage (rowsValue rows) c := by
  rcases hp : pricedEagerPivot rows c (prices.withInverseBound N) with ⟨p, pivotCost⟩
  have hpval : p = PrimeHowell.pivot (rowsValue rows) c := by
    simpa [hp] using pricedEagerPivot_value rows c (prices.withInverseBound N)
  cases p with
  | none =>
    have hpOrig := hpval.symm
    simp [pricedFermatClearStage, hp, PrimeHowell.clearStage, hpOrig]
  | some q =>
    have hpOrig := hpval.symm
    have hn := PrimeHowell.pivot_some_nonzero hpOrig
    have hi := countedFermatInv_value hn
    funext j i
    simp [pricedFermatClearStage, hp, PrimeHowell.clearStage, hpOrig,
      PrimeHowell.clearMap_apply, PrimeHowellEagerCost.rowsValue] at hi ⊢
    simp [hi]

theorem pricedFermatClearStage_cost_le {N s : ℕ} [NeZero N] [Fact N.Prime]
    (rows : EagerRows (ZMod N) s) (c : Fin 4) (prices : FermatHowellPrices) :
    (pricedFermatClearStage rows c prices).2 ≤
      PricedClearStageBound s (prices.withInverseBound N) := by
  rcases hp : pricedEagerPivot rows c (prices.withInverseBound N) with ⟨p, pivotCost⟩
  have h := pricedEagerPivot_cost_le rows c (prices.withInverseBound N)
  rw [hp] at h
  cases p with
  | none =>
    simp only [pricedFermatClearStage, hp, PricedClearStageBound,
      FermatHowellPrices.withInverseBound] at *
    omega
  | some q =>
    have hi := Nat.mul_le_mul_right prices.multiply
      (countedFermatInv_ops_le (rowsValue rows q c))
    simp only [pricedFermatClearStage, hp, PricedClearStageBound,
      FermatHowellPrices.withInverseBound] at *
    omega

def pricedFermatTwoStage {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : FermatHowellPrices) :
    Counted (EagerRows (ZMod N) s) :=
  let initial := pricedMaterialize μ prices.write prices.write
  let first := pricedFermatClearStage initial.1 0 prices
  let second := pricedFermatClearStage first.1 1 prices
  (second.1, initial.2 + first.2 + second.2)

theorem pricedFermatTwoStage_value {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : FermatHowellPrices) :
    rowsValue (pricedFermatTwoStage μ prices).1 =
      PrimeHowell.twoStage (PrimeHowellCost.rowsValue μ) := by
  unfold pricedFermatTwoStage
  rw [pricedFermatClearStage_value, pricedFermatClearStage_value, pricedMaterialize_value]
  rfl

theorem pricedFermatTwoStage_cost_le {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : FermatHowellPrices)
    (inputBound : ℕ) (hInput : RowsCostBound μ inputBound) :
    (pricedFermatTwoStage μ prices).2 ≤
      s * (4 * (inputBound + prices.write) + prices.write) +
        2 * PricedClearStageBound s (prices.withInverseBound N) := by
  have hInitial := pricedMaterialize_cost_le μ prices.write prices.write inputBound hInput
  have hFirst := pricedFermatClearStage_cost_le
    (pricedMaterialize μ prices.write prices.write).1 (0 : Fin 4) prices
  have hSecond := pricedFermatClearStage_cost_le
    (pricedFermatClearStage (pricedMaterialize μ prices.write prices.write).1 0 prices).1
    (1 : Fin 4) prices
  simp only [pricedFermatTwoStage]
  omega

def pricedFermatFieldHowell {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : FermatHowellPrices) : Counted (Option (ZMod N)) :=
  let two := pricedFermatTwoStage μ prices
  let p := pricedEagerPivot two.1 3 (prices.withInverseBound N)
  match p.1 with
  | none => (none, two.2 + p.2)
  | some i =>
    let r2 := rowsValue two.1 i 2
    let r3 := rowsValue two.1 i 3
    let inverse := countedFermatInv r3
    (some ((0 - r2) * inverse.value), two.2 + p.2 + 2 * prices.read +
      prices.subtract + inverse.ops * prices.multiply + prices.multiply)

theorem pricedFermatFieldHowell_value {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : FermatHowellPrices) :
    (pricedFermatFieldHowell μ prices).1 =
      PrimeHowell.fieldHowell (PrimeHowellCost.rowsValue μ) := by
  let two := pricedFermatTwoStage μ prices
  rcases hp : pricedEagerPivot two.1 3 (prices.withInverseBound N) with ⟨p, pivotCost⟩
  have hpval : p = PrimeHowell.pivot (PrimeHowell.twoStage (PrimeHowellCost.rowsValue μ)) 3 := by
    calc
      p = PrimeHowell.pivot (PrimeHowellEagerCost.rowsValue two.1) 3 := by
        simpa [hp] using pricedEagerPivot_value two.1 3 (prices.withInverseBound N)
      _ = _ := by rw [pricedFermatTwoStage_value]
  cases p with
  | none =>
    have hpOrig := hpval.symm
    simp [pricedFermatFieldHowell, two, hp, PrimeHowell.fieldHowell, hpOrig]
  | some q =>
    have hpOrig := hpval.symm
    have hi := countedFermatInv_value (PrimeHowell.pivot_some_nonzero hpOrig)
    simp [pricedFermatFieldHowell, two, hp, PrimeHowell.fieldHowell, hpOrig,
      pricedFermatTwoStage_value, div_eq_mul_inv, hi]

theorem pricedFermatFieldHowell_cost_le {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : FermatHowellPrices)
    (inputBound : ℕ) (hInput : RowsCostBound μ inputBound) :
    (pricedFermatFieldHowell μ prices).2 ≤
      PricedFieldHowellBound s inputBound (prices.withInverseBound N) := by
  let two := pricedFermatTwoStage μ prices
  rcases hp : pricedEagerPivot two.1 3 (prices.withInverseBound N) with ⟨p, pivotCost⟩
  have htwo := pricedFermatTwoStage_cost_le μ prices inputBound hInput
  have hPivot := pricedEagerPivot_cost_le two.1 3 (prices.withInverseBound N)
  rw [hp] at hPivot
  cases p with
  | none =>
    simp only [pricedFermatFieldHowell, two, hp, PricedFieldHowellBound,
      PricedClearStageBound, FermatHowellPrices.withInverseBound] at *
    nlinarith
  | some q =>
    have hi := Nat.mul_le_mul_right prices.multiply
      (countedFermatInv_ops_le (PrimeHowellEagerCost.rowsValue two.1 q 3))
    simp only [pricedFermatFieldHowell, two, hp, PricedFieldHowellBound,
      PricedClearStageBound, FermatHowellPrices.withInverseBound] at *
    nlinarith

def pricedFermatPrimeHowell {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : FermatHowellPrices)
    (conversionCost : ℕ) : Counted (Option ℤ) :=
  let result := pricedFermatFieldHowell μ prices
  match result.1 with
  | none => (none, result.2)
  | some z => (some (z.val : ℤ), result.2 + conversionCost)

theorem pricedFermatPrimeHowell_value {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : FermatHowellPrices)
    (conversionCost : ℕ) :
    (pricedFermatPrimeHowell μ prices conversionCost).1 =
      PrimeHowell.primeHowell (PrimeHowellCost.rowsValue μ) := by
  rcases hr : pricedFermatFieldHowell μ prices with ⟨result, cost⟩
  have hValue := pricedFermatFieldHowell_value μ prices
  rw [hr] at hValue
  cases result <;> simp [pricedFermatPrimeHowell, hr, PrimeHowell.primeHowell, ← hValue]

theorem pricedFermatPrimeHowell_spec {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : FermatHowellPrices)
    (conversionCost : ℕ) :
    ECDLP.L114.HowellSpec (PrimeHowellCost.rowsValue μ)
      (pricedFermatPrimeHowell μ prices conversionCost).1 := by
  rw [pricedFermatPrimeHowell_value]
  exact PrimeHowell.primeHowell_spec _

theorem pricedFermatPrimeHowell_cost_le {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : FermatHowellPrices)
    (conversionCost inputBound : ℕ) (hInput : RowsCostBound μ inputBound) :
    (pricedFermatPrimeHowell μ prices conversionCost).2 ≤
      PricedFieldHowellBound s inputBound (prices.withInverseBound N) + conversionCost := by
  rcases hr : pricedFermatFieldHowell μ prices with ⟨result, cost⟩
  have h := pricedFermatFieldHowell_cost_le μ prices inputBound hInput
  rw [hr] at h
  cases result <;> simp only [pricedFermatPrimeHowell, hr] <;> omega

theorem pricedFermatPrimeHowell_fourRows_cost_le {N : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) 4) (prices : FermatHowellPrices)
    (conversionCost inputBound : ℕ) (hInput : RowsCostBound μ inputBound) :
    (pricedFermatPrimeHowell μ prices conversionCost).2 ≤
      16 * inputBound + 88 * prices.read + 12 * prices.zeroTest +
      (6 * Nat.size (N - 2) + 41) * prices.multiply + 33 * prices.subtract +
      60 * prices.write + conversionCost := by
  have h := pricedFermatPrimeHowell_cost_le μ prices conversionCost inputBound hInput
  simp only [PricedFieldHowellBound, FermatHowellPrices.withInverseBound] at h
  nlinarith
end TensorBoundaryBounds.PrimeHowellFermatInverse
