import MachinePrimeHowellCost

/-!
# Eager counted prime-order Howell recovery

This file refines the concrete prime-order Howell solver through array-backed
`Vector`s.  Both clearing stages materialize every row and all four
coordinates before the next pivot scan.  The unit-work counter charges:

* one unit for every zero test;
* one unit for every field negation, inversion, multiplication, or subtraction;
* one unit for every row or coordinate written by `Vector.ofFn`; and
* one unit for the successful residue-to-integer conversion.

Array reads and input-function evaluation are not charged.  This is an
algebraic/unit-work theorem, not a bit-complexity theorem for `ZMod`.
-/

namespace TensorBoundaryBounds.PrimeHowellEagerCost

open PrimeHowellCost

abbrev EagerRows (K : Type*) (s : ℕ) := Vector (Vector K 4) s

def rowsValue {K : Type*} {s : ℕ} (rows : EagerRows K s) :
    Fin s → Fin 4 → K :=
  fun j i => (rows.get j).get i

/-- Materialize all `4*s` coordinates.  The counter also charges one outer
array write per row. -/
def materialize {K : Type*} {s : ℕ} (μ : Fin s → Fin 4 → K) :
    EagerRows K s :=
  Vector.ofFn fun j => Vector.ofFn fun i => μ j i

@[simp] theorem rowsValue_materialize {K : Type*} {s : ℕ}
    (μ : Fin s → Fin 4 → K) :
    rowsValue (materialize μ) = μ := by
  funext j i
  simp [rowsValue, materialize]

def MaterializeCost (s : ℕ) : ℕ := 5 * s

def countedMaterialize {K : Type*} {s : ℕ} (μ : Fin s → Fin 4 → K) :
    Counted (EagerRows K s) :=
  (materialize μ, MaterializeCost s)

/-- Scan an already materialized coordinate column. -/
def eagerPivot {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (rows : EagerRows K s) (c : Fin 4) : Counted (Option (Fin s)) :=
  countedPivot (rawRows (rowsValue rows)) c

theorem eagerPivot_value {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (rows : EagerRows K s) (c : Fin 4) :
    (eagerPivot rows c).1 = PrimeHowell.pivot (rowsValue rows) c := by
  exact countedPivot_value (rawRows (rowsValue rows)) c

theorem eagerPivot_cost {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (rows : EagerRows K s) (c : Fin 4) :
    (eagerPivot rows c).2 ≤ s := by
  simpa [eagerPivot] using
    countedPivot_cost (rawRows (rowsValue rows)) c 0
      (rawRows_cost (rowsValue rows))

/-- Eagerly clear one coordinate.  On a successful pivot the inverse is
computed once.  Each row then costs one multiplier multiplication, four
coordinate multiplications, four subtractions, four coordinate writes and one
outer row write: `14` units per row, plus the single inverse. -/
def eagerClearStage {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (rows : EagerRows K s) (c : Fin 4) : Counted (EagerRows K s) :=
  let p := eagerPivot rows c
  match p.1 with
  | none => (rows, p.2)
  | some q =>
      let pivotInv := (rowsValue rows q c)⁻¹
      let out := Vector.ofFn fun j =>
        let multiplier := rowsValue rows j c * pivotInv
        Vector.ofFn fun i =>
          rowsValue rows j i - multiplier * rowsValue rows q i
      (out, p.2 + 1 + 14 * s)

theorem eagerClearStage_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K]
    (rows : EagerRows K s) (c : Fin 4) :
    rowsValue (eagerClearStage rows c).1 =
      PrimeHowell.clearStage (rowsValue rows) c := by
  rcases hp : eagerPivot rows c with ⟨p, pivotCost⟩
  have hpval : p = PrimeHowell.pivot (rowsValue rows) c := by
    simpa [hp] using eagerPivot_value rows c
  cases p with
  | none =>
      have hpOrig : PrimeHowell.pivot (rowsValue rows) c = none := hpval.symm
      simp [eagerClearStage, hp, PrimeHowell.clearStage, hpOrig]
  | some q =>
      have hpOrig : PrimeHowell.pivot (rowsValue rows) c = some q := hpval.symm
      funext j i
      simp [eagerClearStage, hp, rowsValue, PrimeHowell.clearStage, hpOrig,
        PrimeHowell.clearMap_apply]

def EagerClearStageCostBound (s : ℕ) : ℕ := 15 * s + 1

theorem eagerClearStage_cost {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K]
    (rows : EagerRows K s) (c : Fin 4) :
    (eagerClearStage rows c).2 ≤ EagerClearStageCostBound s := by
  rcases hp : eagerPivot rows c with ⟨p, pivotCost⟩
  have hpCost := eagerPivot_cost rows c
  rw [hp] at hpCost
  cases p <;> simp only [eagerClearStage, hp] <;>
    unfold EagerClearStageCostBound <;> omega

def EagerTwoStageCostBound (s : ℕ) : ℕ :=
  MaterializeCost s + 2 * EagerClearStageCostBound s

/-- Convert the input to arrays, then completely materialize each clearing
stage before the next scan. -/
def eagerTwoStage {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (μ : Fin s → Fin 4 → K) : Counted (EagerRows K s) :=
  let initial := countedMaterialize μ
  let first := eagerClearStage initial.1 0
  let second := eagerClearStage first.1 1
  (second.1, initial.2 + first.2 + second.2)

theorem eagerTwoStage_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : Fin s → Fin 4 → K) :
    rowsValue (eagerTwoStage μ).1 = PrimeHowell.twoStage μ := by
  rw [eagerTwoStage]
  change rowsValue
      (eagerClearStage (eagerClearStage (materialize μ) 0).1 1).1 = _
  rw [eagerClearStage_value]
  rw [eagerClearStage_value, rowsValue_materialize]
  rfl

theorem eagerTwoStage_cost {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : Fin s → Fin 4 → K) :
    (eagerTwoStage μ).2 ≤ EagerTwoStageCostBound s := by
  have hfirst := eagerClearStage_cost (materialize μ) 0
  have hsecond := eagerClearStage_cost
    (eagerClearStage (materialize μ) 0).1 1
  simp only [eagerTwoStage, countedMaterialize]
  unfold EagerTwoStageCostBound
  omega

def EagerFieldHowellCostBound (s : ℕ) : ℕ :=
  EagerTwoStageCostBound s + s + 3

def eagerFieldHowell {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (μ : Fin s → Fin 4 → K) : Counted (Option K) :=
  let two := eagerTwoStage μ
  let p := eagerPivot two.1 3
  match p.1 with
  | none => (none, two.2 + p.2)
  | some i =>
      let r2 := rowsValue two.1 i 2
      let r3 := rowsValue two.1 i 3
      (some (-(r2) / r3), two.2 + p.2 + 3)

theorem eagerFieldHowell_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : Fin s → Fin 4 → K) :
    (eagerFieldHowell μ).1 = PrimeHowell.fieldHowell μ := by
  let two := eagerTwoStage μ
  rcases hp : eagerPivot two.1 3 with ⟨p, pivotCost⟩
  have hpval : p = PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 := by
    calc
      p = PrimeHowell.pivot (rowsValue two.1) 3 := by
        simpa [hp] using eagerPivot_value two.1 3
      _ = PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 := by
        rw [eagerTwoStage_value]
  cases p with
  | none =>
      have hpOrig : PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 = none :=
        hpval.symm
      simp [eagerFieldHowell, two, hp, PrimeHowell.fieldHowell, hpOrig]
  | some q =>
      have hpOrig : PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 = some q :=
        hpval.symm
      simp [eagerFieldHowell, two, hp, PrimeHowell.fieldHowell, hpOrig,
        eagerTwoStage_value]

theorem eagerFieldHowell_cost {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : Fin s → Fin 4 → K) :
    (eagerFieldHowell μ).2 ≤ EagerFieldHowellCostBound s := by
  let two := eagerTwoStage μ
  rcases hp : eagerPivot two.1 3 with ⟨p, pivotCost⟩
  have htwo := eagerTwoStage_cost μ
  have hpCost := eagerPivot_cost two.1 3
  rw [hp] at hpCost
  cases p <;> simp only [eagerFieldHowell, two, hp] <;>
    unfold EagerFieldHowellCostBound <;> omega

def EagerPrimeHowellCostBound (s : ℕ) : ℕ :=
  EagerFieldHowellCostBound s + 1

def eagerPrimeHowell {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) : Counted (Option ℤ) :=
  let result := eagerFieldHowell μ
  match result.1 with
  | none => (none, result.2)
  | some z => (some (z.val : ℤ), result.2 + 1)

theorem eagerPrimeHowell_value {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) :
    (eagerPrimeHowell μ).1 = PrimeHowell.primeHowell μ := by
  rcases hr : eagerFieldHowell μ with ⟨result, cost⟩
  have hvalue := eagerFieldHowell_value μ
  rw [hr] at hvalue
  cases result <;>
    simp [eagerPrimeHowell, hr, PrimeHowell.primeHowell, ← hvalue]

theorem eagerPrimeHowell_spec {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) :
    ECDLP.L114.HowellSpec μ (eagerPrimeHowell μ).1 := by
  rw [eagerPrimeHowell_value]
  exact PrimeHowell.primeHowell_spec μ

theorem eagerPrimeHowell_cost {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) :
    (eagerPrimeHowell μ).2 ≤ EagerPrimeHowellCostBound s := by
  rcases hr : eagerFieldHowell μ with ⟨result, cost⟩
  have hcost := eagerFieldHowell_cost μ
  rw [hr] at hcost
  cases result with
  | none =>
      simp only [eagerPrimeHowell, hr]
      unfold EagerPrimeHowellCostBound
      omega
  | some z =>
      simp only [eagerPrimeHowell, hr]
      exact Nat.add_le_add_right hcost 1

theorem eagerPrimeHowellCostBound_eq (s : ℕ) :
    EagerPrimeHowellCostBound s = 36 * s + 6 := by
  unfold EagerPrimeHowellCostBound EagerFieldHowellCostBound
    EagerTwoStageCostBound EagerClearStageCostBound MaterializeCost
  ring

theorem eagerPrimeHowell_linear_cost {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    (eagerPrimeHowell μ).2 ≤ 36 * s + 6 := by
  rw [← eagerPrimeHowellCostBound_eq]
  exact eagerPrimeHowell_cost μ


/-- Materialize counted input evaluations and retain their supplied charges.
The ledger prices final coordinate and row writes. Counter bookkeeping,
allocation, addressing and the implementations of supplied prices are outside
this ledger. -/
def pricedMaterialize {K : Type*} {s : ℕ}
    (μ : RowEvaluator K s) (coordinateWriteCost rowWriteCost : ℕ) :
    Counted (EagerRows K s) :=
  let evaluated := Vector.ofFn fun j => Vector.ofFn fun i => μ j i
  let values := evaluated.map fun row => row.map Prod.fst
  (values, (∑ j, ∑ i, ((evaluated.get j).get i).2) +
    s * (4 * coordinateWriteCost + rowWriteCost))

theorem pricedMaterialize_value {K : Type*} {s : ℕ}
    (μ : RowEvaluator K s) (coordinateWriteCost rowWriteCost : ℕ) :
    rowsValue (pricedMaterialize μ coordinateWriteCost rowWriteCost).1 =
      PrimeHowellCost.rowsValue μ := by
  funext j i
  simp [pricedMaterialize, rowsValue, PrimeHowellCost.rowsValue]

theorem pricedMaterialize_cost {K : Type*} {s : ℕ}
    (μ : RowEvaluator K s) (coordinateWriteCost rowWriteCost : ℕ) :
    (pricedMaterialize μ coordinateWriteCost rowWriteCost).2 =
      (∑ j, ∑ i, (μ j i).2) + s * (4 * coordinateWriteCost + rowWriteCost) := by
  simp [pricedMaterialize]

theorem pricedMaterialize_cost_le {K : Type*} {s : ℕ}
    (μ : RowEvaluator K s) (coordinateWriteCost rowWriteCost inputBound : ℕ)
    (hInput : RowsCostBound μ inputBound) :
    (pricedMaterialize μ coordinateWriteCost rowWriteCost).2 ≤
      s * (4 * (inputBound + coordinateWriteCost) + rowWriteCost) := by
  rw [pricedMaterialize_cost]
  have hSum : (∑ j, ∑ i, (μ j i).2) ≤ s * (4 * inputBound) := by
    calc
      (∑ j, ∑ i, (μ j i).2) ≤ ∑ _j : Fin s, ∑ _i : Fin 4, inputBound := by
        apply Finset.sum_le_sum
        intro j _
        exact Finset.sum_le_sum fun i _ => hInput j i
      _ = s * (4 * inputBound) := by simp
  nlinarith

theorem pricedMaterialize_fourRows_cost_le {K : Type*}
    (μ : RowEvaluator K 4) (coordinateWriteCost rowWriteCost inputBound : ℕ)
    (hInput : RowsCostBound μ inputBound) :
    (pricedMaterialize μ coordinateWriteCost rowWriteCost).2 ≤
      16 * inputBound + 16 * coordinateWriteCost + 4 * rowWriteCost := by
  have h := pricedMaterialize_cost_le μ coordinateWriteCost rowWriteCost inputBound hInput
  omega


/-- Two clearing stages with the supplied input-evaluation charges included.
Subsequent arithmetic and writes retain the existing unit-work convention. -/
def eagerTwoStageWithInputCost {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (μ : RowEvaluator K s) : Counted (EagerRows K s) :=
  let initial := pricedMaterialize μ 1 1
  let first := eagerClearStage initial.1 0
  let second := eagerClearStage first.1 1
  (second.1, initial.2 + first.2 + second.2)

theorem eagerTwoStageWithInputCost_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : RowEvaluator K s) :
    rowsValue (eagerTwoStageWithInputCost μ).1 =
      PrimeHowell.twoStage (PrimeHowellCost.rowsValue μ) := by
  unfold eagerTwoStageWithInputCost
  rw [eagerClearStage_value, eagerClearStage_value, pricedMaterialize_value]
  rfl

theorem eagerTwoStageWithInputCost_cost_le {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : RowEvaluator K s) (inputBound : ℕ)
    (hInput : RowsCostBound μ inputBound) :
    (eagerTwoStageWithInputCost μ).2 ≤ 4 * s * inputBound + 35 * s + 2 := by
  have hInitial := pricedMaterialize_cost_le μ 1 1 inputBound hInput
  have hFirst := eagerClearStage_cost (pricedMaterialize μ 1 1).1 (0 : Fin 4)
  have hSecond := eagerClearStage_cost
    (eagerClearStage (pricedMaterialize μ 1 1).1 0).1 (1 : Fin 4)
  unfold eagerTwoStageWithInputCost
  unfold EagerClearStageCostBound at hFirst hSecond
  nlinarith


/-- Supplied prices for a whole coordinate access, a zero test, field
arithmetic and a coordinate/row write. Implementations, allocation and
loop/control costs require separate bounds. -/
structure HowellOperationPrices where
  read : ℕ
  zeroTest : ℕ
  inverse : ℕ
  multiply : ℕ
  subtract : ℕ
  write : ℕ

/-- The existing scan counts one inspected coordinate per zero test. -/
def pricedEagerPivot {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (rows : EagerRows K s) (c : Fin 4) (prices : HowellOperationPrices) :
    Counted (Option (Fin s)) :=
  let result := eagerPivot rows c
  (result.1, result.2 * (prices.read + prices.zeroTest))

theorem pricedEagerPivot_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (rows : EagerRows K s) (c : Fin 4)
    (prices : HowellOperationPrices) :
    (pricedEagerPivot rows c prices).1 = PrimeHowell.pivot (rowsValue rows) c := by
  exact eagerPivot_value rows c

theorem pricedEagerPivot_cost_le {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (rows : EagerRows K s) (c : Fin 4)
    (prices : HowellOperationPrices) :
    (pricedEagerPivot rows c prices).2 ≤ s * (prices.read + prices.zeroTest) := by
  exact Nat.mul_le_mul_right _ (eagerPivot_cost rows c)

/-- Successful clearing reads the pivot coordinate once, then one multiplier
coordinate and eight output operands per row. The five writes per row include
four coordinates and the outer row slot. -/
def pricedEagerClearStage {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (rows : EagerRows K s) (c : Fin 4) (prices : HowellOperationPrices) :
    Counted (EagerRows K s) :=
  let p := pricedEagerPivot rows c prices
  match p.1 with
  | none => (rows, p.2)
  | some q =>
    let pivotInv := (rowsValue rows q c)⁻¹
    let out := Vector.ofFn fun j =>
      let multiplier := rowsValue rows j c * pivotInv
      Vector.ofFn fun i => rowsValue rows j i - multiplier * rowsValue rows q i
    (out, p.2 + (9 * s + 1) * prices.read + prices.inverse +
      s * (5 * prices.multiply + 4 * prices.subtract + 5 * prices.write))

def PricedClearStageBound (s : ℕ) (prices : HowellOperationPrices) : ℕ :=
  s * (prices.read + prices.zeroTest) + (9 * s + 1) * prices.read +
    prices.inverse + s * (5 * prices.multiply + 4 * prices.subtract + 5 * prices.write)

theorem pricedEagerClearStage_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (rows : EagerRows K s) (c : Fin 4)
    (prices : HowellOperationPrices) :
    rowsValue (pricedEagerClearStage rows c prices).1 =
      PrimeHowell.clearStage (rowsValue rows) c := by
  rcases hp : pricedEagerPivot rows c prices with ⟨p, pivotCost⟩
  have hpval : p = PrimeHowell.pivot (rowsValue rows) c := by
    simpa [hp] using pricedEagerPivot_value rows c prices
  cases p with
  | none =>
    have hpOrig : PrimeHowell.pivot (rowsValue rows) c = none := hpval.symm
    simp [pricedEagerClearStage, hp, PrimeHowell.clearStage, hpOrig]
  | some q =>
    have hpOrig : PrimeHowell.pivot (rowsValue rows) c = some q := hpval.symm
    funext j i
    simp [pricedEagerClearStage, hp, rowsValue, PrimeHowell.clearStage, hpOrig,
      PrimeHowell.clearMap_apply]

theorem pricedEagerClearStage_cost_le {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (rows : EagerRows K s) (c : Fin 4)
    (prices : HowellOperationPrices) :
    (pricedEagerClearStage rows c prices).2 ≤ PricedClearStageBound s prices := by
  rcases hp : pricedEagerPivot rows c prices with ⟨p, pivotCost⟩
  have h := pricedEagerPivot_cost_le rows c prices
  rw [hp] at h
  cases p <;> simp only [pricedEagerClearStage, hp, PricedClearStageBound] <;> omega

def pricedEagerTwoStage {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (μ : RowEvaluator K s) (prices : HowellOperationPrices) : Counted (EagerRows K s) :=
  let initial := pricedMaterialize μ prices.write prices.write
  let first := pricedEagerClearStage initial.1 0 prices
  let second := pricedEagerClearStage first.1 1 prices
  (second.1, initial.2 + first.2 + second.2)

theorem pricedEagerTwoStage_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : RowEvaluator K s) (prices : HowellOperationPrices) :
    rowsValue (pricedEagerTwoStage μ prices).1 =
      PrimeHowell.twoStage (PrimeHowellCost.rowsValue μ) := by
  unfold pricedEagerTwoStage
  rw [pricedEagerClearStage_value, pricedEagerClearStage_value, pricedMaterialize_value]
  rfl

theorem pricedEagerTwoStage_cost_le {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : RowEvaluator K s) (prices : HowellOperationPrices)
    (inputBound : ℕ) (hInput : RowsCostBound μ inputBound) :
    (pricedEagerTwoStage μ prices).2 ≤
      4 * s * inputBound + (20 * s + 2) * prices.read +
      2 * s * prices.zeroTest + 2 * prices.inverse +
      10 * s * prices.multiply + 8 * s * prices.subtract + 15 * s * prices.write := by
  have hInitial := pricedMaterialize_cost_le μ prices.write prices.write inputBound hInput
  have hFirst := pricedEagerClearStage_cost_le
    (pricedMaterialize μ prices.write prices.write).1 (0 : Fin 4) prices
  have hSecond := pricedEagerClearStage_cost_le
    (pricedEagerClearStage (pricedMaterialize μ prices.write prices.write).1 0 prices).1
    (1 : Fin 4) prices
  unfold pricedEagerTwoStage
  unfold PricedClearStageBound at hFirst hSecond
  nlinarith


/-- Complete field recovery, charging the final pivot scan, two operand reads,
one subtraction from zero, one inversion and one multiplication. -/
def pricedEagerFieldHowell {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (μ : RowEvaluator K s) (prices : HowellOperationPrices) : Counted (Option K) :=
  let two := pricedEagerTwoStage μ prices
  let p := pricedEagerPivot two.1 3 prices
  match p.1 with
  | none => (none, two.2 + p.2)
  | some i =>
    let r2 := rowsValue two.1 i 2
    let r3 := rowsValue two.1 i 3
    (some ((0 - r2) * r3⁻¹), two.2 + p.2 + 2 * prices.read +
      prices.subtract + prices.inverse + prices.multiply)

theorem pricedEagerFieldHowell_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : RowEvaluator K s) (prices : HowellOperationPrices) :
    (pricedEagerFieldHowell μ prices).1 =
      PrimeHowell.fieldHowell (PrimeHowellCost.rowsValue μ) := by
  let two := pricedEagerTwoStage μ prices
  rcases hp : pricedEagerPivot two.1 3 prices with ⟨p, pivotCost⟩
  have hpval : p = PrimeHowell.pivot (PrimeHowell.twoStage (PrimeHowellCost.rowsValue μ)) 3 := by
    calc
      p = PrimeHowell.pivot (rowsValue two.1) 3 := by
        simpa [hp] using pricedEagerPivot_value two.1 3 prices
      _ = _ := by rw [pricedEagerTwoStage_value]
  cases p with
  | none =>
    have hpOrig := hpval.symm
    simp [pricedEagerFieldHowell, two, hp, PrimeHowell.fieldHowell, hpOrig]
  | some q =>
    have hpOrig := hpval.symm
    simp [pricedEagerFieldHowell, two, hp, PrimeHowell.fieldHowell, hpOrig,
      pricedEagerTwoStage_value, div_eq_mul_inv]

def PricedFieldHowellBound (s inputBound : ℕ) (prices : HowellOperationPrices) : ℕ :=
  4 * s * inputBound + (21 * s + 4) * prices.read + 3 * s * prices.zeroTest +
    3 * prices.inverse + (10 * s + 1) * prices.multiply +
    (8 * s + 1) * prices.subtract + 15 * s * prices.write

theorem pricedEagerFieldHowell_cost_le {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : RowEvaluator K s) (prices : HowellOperationPrices)
    (inputBound : ℕ) (hInput : RowsCostBound μ inputBound) :
    (pricedEagerFieldHowell μ prices).2 ≤ PricedFieldHowellBound s inputBound prices := by
  let two := pricedEagerTwoStage μ prices
  rcases hp : pricedEagerPivot two.1 3 prices with ⟨p, pivotCost⟩
  have htwo := pricedEagerTwoStage_cost_le μ prices inputBound hInput
  have hPivot := pricedEagerPivot_cost_le two.1 3 prices
  rw [hp] at hPivot
  cases p <;> simp only [pricedEagerFieldHowell, two, hp, PricedFieldHowellBound] <;> nlinarith

/-- Canonical integer output with an explicit supplied conversion price. -/
def pricedEagerPrimeHowell {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : HowellOperationPrices)
    (conversionCost : ℕ) : Counted (Option ℤ) :=
  let result := pricedEagerFieldHowell μ prices
  match result.1 with
  | none => (none, result.2)
  | some z => (some (z.val : ℤ), result.2 + conversionCost)

theorem pricedEagerPrimeHowell_value {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : HowellOperationPrices)
    (conversionCost : ℕ) :
    (pricedEagerPrimeHowell μ prices conversionCost).1 =
      PrimeHowell.primeHowell (PrimeHowellCost.rowsValue μ) := by
  rcases hr : pricedEagerFieldHowell μ prices with ⟨result, cost⟩
  have hValue := pricedEagerFieldHowell_value μ prices
  rw [hr] at hValue
  cases result <;> simp [pricedEagerPrimeHowell, hr, PrimeHowell.primeHowell, ← hValue]

theorem pricedEagerPrimeHowell_spec {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : HowellOperationPrices)
    (conversionCost : ℕ) :
    ECDLP.L114.HowellSpec (PrimeHowellCost.rowsValue μ)
      (pricedEagerPrimeHowell μ prices conversionCost).1 := by
  rw [pricedEagerPrimeHowell_value]
  exact PrimeHowell.primeHowell_spec _

theorem pricedEagerPrimeHowell_cost_le {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) s) (prices : HowellOperationPrices)
    (conversionCost inputBound : ℕ) (hInput : RowsCostBound μ inputBound) :
    (pricedEagerPrimeHowell μ prices conversionCost).2 ≤
      PricedFieldHowellBound s inputBound prices + conversionCost := by
  rcases hr : pricedEagerFieldHowell μ prices with ⟨result, cost⟩
  have h := pricedEagerFieldHowell_cost_le μ prices inputBound hInput
  rw [hr] at h
  cases result <;> simp only [pricedEagerPrimeHowell, hr] <;> omega

theorem pricedEagerPrimeHowell_fourRows_cost_le {N : ℕ} [NeZero N] [Fact N.Prime]
    (μ : RowEvaluator (ZMod N) 4) (prices : HowellOperationPrices)
    (conversionCost inputBound : ℕ) (hInput : RowsCostBound μ inputBound) :
    (pricedEagerPrimeHowell μ prices conversionCost).2 ≤
      16 * inputBound + 88 * prices.read + 12 * prices.zeroTest +
      3 * prices.inverse + 41 * prices.multiply + 33 * prices.subtract +
      60 * prices.write + conversionCost := by
  exact pricedEagerPrimeHowell_cost_le μ prices conversionCost inputBound hInput

end TensorBoundaryBounds.PrimeHowellEagerCost
