import MachinePrimeHowell

/-!
# Counted prime-order Howell recovery

This file instruments the concrete two-stage prime-order Howell solver with a
unit field-operation counter.  The counted implementation scans the same
finite row order, performs the same two clearing stages, and returns the same
answer as `PrimeHowell.primeHowell`.

The counter charges one unit for a zero test and one unit for each field
negation, inversion, multiplication, or subtraction.  It is therefore an
algebraic operation count, not a bit-complexity theorem for `ZMod` arithmetic.
-/

namespace TensorBoundaryBounds.PrimeHowellCost

abbrev Counted (α : Type*) := α × ℕ
abbrev RowEvaluator (K : Type*) (s : ℕ) := Fin s → Fin 4 → Counted K

def rowsValue {K : Type*} {s : ℕ} (rows : RowEvaluator K s) :
    Fin s → Fin 4 → K :=
  fun j c => (rows j c).1

def RowsCostBound {K : Type*} {s : ℕ}
    (rows : RowEvaluator K s) (bound : ℕ) : Prop :=
  ∀ j c, (rows j c).2 ≤ bound

/-- A counted first-success scan.  Each inspected row charges its row
evaluation cost and one zero test. -/
def scanPivot {K : Type*} {s : ℕ} [Zero K] [DecidableEq K]
    (rows : RowEvaluator K s) (c : Fin 4) :
    List (Fin s) → Counted (Option (Fin s))
  | [] => (none, 0)
  | j :: js =>
      let x := rows j c
      if x.1 = 0 then
        let tail := scanPivot rows c js
        (tail.1, x.2 + 1 + tail.2)
      else
        (some j, x.2 + 1)

theorem scanPivot_value {K : Type*} {s : ℕ} [Zero K] [DecidableEq K]
    (rows : RowEvaluator K s) (c : Fin 4) (indices : List (Fin s)) :
    (scanPivot rows c indices).1 =
      indices.find? (fun j => decide ((rows j c).1 ≠ 0)) := by
  induction indices with
  | nil => rfl
  | cons j js ih =>
      by_cases h : (rows j c).1 = 0
      · simp [scanPivot, h, ih]
      · simp [scanPivot, h]

theorem scanPivot_cost {K : Type*} {s : ℕ} [Zero K] [DecidableEq K]
    (rows : RowEvaluator K s) (c : Fin 4) (indices : List (Fin s))
    (bound : ℕ) (hbound : RowsCostBound rows bound) :
    (scanPivot rows c indices).2 ≤ indices.length * (bound + 1) := by
  induction indices with
  | nil => simp [scanPivot]
  | cons j js ih =>
      have hj := hbound j c
      by_cases h : (rows j c).1 = 0
      · simp only [scanPivot, h, ↓reduceIte, List.length_cons]
        have htail := ih
        nlinarith
      · simp only [scanPivot, h, ↓reduceIte, List.length_cons]
        nlinarith

def countedPivot {K : Type*} {s : ℕ} [Zero K] [DecidableEq K]
    (rows : RowEvaluator K s) (c : Fin 4) : Counted (Option (Fin s)) :=
  scanPivot rows c (List.finRange s)

theorem countedPivot_value {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (rows : RowEvaluator K s) (c : Fin 4) :
    (countedPivot rows c).1 = PrimeHowell.pivot (rowsValue rows) c := by
  rw [countedPivot, PrimeHowell.pivot, Fin.find?_eq_find?_finRange]
  exact scanPivot_value rows c (List.finRange s)

theorem countedPivot_cost {K : Type*} {s : ℕ} [Zero K] [DecidableEq K]
    (rows : RowEvaluator K s) (c : Fin 4) (bound : ℕ)
    (hbound : RowsCostBound rows bound) :
    (countedPivot rows c).2 ≤ s * (bound + 1) := by
  simpa [countedPivot] using
    scanPivot_cost rows c (List.finRange s) bound hbound

/-- One counted clearing stage.  The successful-pivot branch charges one
inverse, two multiplications, and one subtraction. -/
def countedClearStage {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (rows : RowEvaluator K s) (c : Fin 4) (j : Fin s) (i : Fin 4) :
    Counted K :=
  let p := countedPivot rows c
  match p.1 with
  | none =>
      let x := rows j i
      (x.1, p.2 + x.2)
  | some q =>
      let x := rows j i
      let xc := rows j c
      let pc := rows q c
      let pi := rows q i
      (x.1 - (xc.1 * pc.1⁻¹) * pi.1,
        p.2 + x.2 + xc.2 + pc.2 + pi.2 + 4)

theorem countedClearStage_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K]
    (rows : RowEvaluator K s) (c : Fin 4) (j : Fin s) (i : Fin 4) :
    (countedClearStage rows c j i).1 =
      PrimeHowell.clearStage (rowsValue rows) c j i := by
  rcases hp : countedPivot rows c with ⟨p, pivotCost⟩
  have hpval : p = PrimeHowell.pivot (rowsValue rows) c := by
    simpa [hp] using countedPivot_value rows c
  cases p with
  | none =>
      have hpOrig : PrimeHowell.pivot (rowsValue rows) c = none := hpval.symm
      simp [countedClearStage, hp, PrimeHowell.clearStage, hpOrig, rowsValue]
  | some q =>
      have hpOrig : PrimeHowell.pivot (rowsValue rows) c = some q := hpval.symm
      simp [countedClearStage, hp, PrimeHowell.clearStage, hpOrig,
        PrimeHowell.clearMap_apply, rowsValue]

def ClearStageCostBound (s bound : ℕ) : ℕ :=
  s * (bound + 1) + 4 * bound + 4

theorem countedClearStage_cost {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K]
    (rows : RowEvaluator K s) (c : Fin 4) (bound : ℕ)
    (hbound : RowsCostBound rows bound) :
    RowsCostBound (countedClearStage rows c) (ClearStageCostBound s bound) := by
  intro j i
  rcases hp : countedPivot rows c with ⟨p, pivotCost⟩
  have hpCost := countedPivot_cost rows c bound hbound
  rw [hp] at hpCost
  cases p with
  | none =>
      have hx := hbound j i
      simp only [countedClearStage, hp]
      unfold ClearStageCostBound
      omega
  | some q =>
      have hx := hbound j i
      have hxc := hbound j c
      have hpc := hbound q c
      have hpi := hbound q i
      simp only [countedClearStage, hp]
      unfold ClearStageCostBound
      omega

def rawRows {K : Type*} {s : ℕ} (μ : Fin s → Fin 4 → K) :
    RowEvaluator K s :=
  fun j c => (μ j c, 0)

def countedFirstStage {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (μ : Fin s → Fin 4 → K) : RowEvaluator K s :=
  countedClearStage (rawRows μ) 0

def countedTwoStage {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (μ : Fin s → Fin 4 → K) : RowEvaluator K s :=
  countedClearStage (countedFirstStage μ) 1

theorem rawRows_cost {K : Type*} {s : ℕ} (μ : Fin s → Fin 4 → K) :
    RowsCostBound (rawRows μ) 0 := by
  intro j c
  rfl

theorem countedFirstStage_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : Fin s → Fin 4 → K) (j : Fin s) (i : Fin 4) :
    (countedFirstStage μ j i).1 = PrimeHowell.clearStage μ 0 j i := by
  have hraw : rowsValue (rawRows μ) = μ := by
    rfl
  rw [countedFirstStage, countedClearStage_value, hraw]

theorem countedTwoStage_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : Fin s → Fin 4 → K) (j : Fin s) (i : Fin 4) :
    (countedTwoStage μ j i).1 = PrimeHowell.twoStage μ j i := by
  rw [countedTwoStage, countedClearStage_value]
  change PrimeHowell.clearStage (rowsValue (countedFirstStage μ)) 1 j i = _
  have hfirst : rowsValue (countedFirstStage μ) = PrimeHowell.clearStage μ 0 := by
    funext q d
    exact countedFirstStage_value μ q d
  rw [hfirst]
  rfl

def FirstStageCostBound (s : ℕ) : ℕ := ClearStageCostBound s 0
def TwoStageCostBound (s : ℕ) : ℕ :=
  ClearStageCostBound s (FirstStageCostBound s)

theorem countedFirstStage_cost {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : Fin s → Fin 4 → K) :
    RowsCostBound (countedFirstStage μ) (FirstStageCostBound s) := by
  exact countedClearStage_cost (rawRows μ) 0 0 (rawRows_cost μ)

theorem countedTwoStage_cost {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : Fin s → Fin 4 → K) :
    RowsCostBound (countedTwoStage μ) (TwoStageCostBound s) := by
  exact countedClearStage_cost (countedFirstStage μ) 1
    (FirstStageCostBound s) (countedFirstStage_cost μ)

/-- Counted field-level Howell recovery.  The final successful branch charges
one negation, one inversion, and one multiplication for `-r₂/r₃`. -/
def countedFieldHowell {K : Type*} {s : ℕ} [Field K] [DecidableEq K]
    (μ : Fin s → Fin 4 → K) : Counted (Option K) :=
  let rows := countedTwoStage μ
  let p := countedPivot rows 3
  match p.1 with
  | none => (none, p.2)
  | some i =>
      let r2 := rows i 2
      let r3 := rows i 3
      (some (-(r2.1) / r3.1), p.2 + r2.2 + r3.2 + 3)

theorem countedFieldHowell_value {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : Fin s → Fin 4 → K) :
    (countedFieldHowell μ).1 = PrimeHowell.fieldHowell μ := by
  let rows := countedTwoStage μ
  rcases hp : countedPivot rows 3 with ⟨p, pivotCost⟩
  have hpval : p = PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 := by
    calc
      p = PrimeHowell.pivot (rowsValue rows) 3 := by
        simpa [hp] using countedPivot_value rows 3
      _ = PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 := by
        congr 2
        funext j c
        exact countedTwoStage_value μ j c
  cases p with
  | none =>
      have hpOrig : PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 = none :=
        hpval.symm
      simp [countedFieldHowell, rows, hp, PrimeHowell.fieldHowell, hpOrig]
  | some q =>
      have hpOrig : PrimeHowell.pivot (PrimeHowell.twoStage μ) 3 = some q :=
        hpval.symm
      simp [countedFieldHowell, rows, hp, PrimeHowell.fieldHowell, hpOrig,
        countedTwoStage_value]

def FieldHowellCostBound (s : ℕ) : ℕ :=
  s * (TwoStageCostBound s + 1) + 2 * TwoStageCostBound s + 3

theorem countedFieldHowell_cost {K : Type*} {s : ℕ}
    [Field K] [DecidableEq K] (μ : Fin s → Fin 4 → K) :
    (countedFieldHowell μ).2 ≤ FieldHowellCostBound s := by
  let rows := countedTwoStage μ
  rcases hp : countedPivot rows 3 with ⟨p, pivotCost⟩
  have hpCost := countedPivot_cost rows 3 (TwoStageCostBound s)
    (countedTwoStage_cost μ)
  rw [hp] at hpCost
  cases p with
  | none =>
      simp only [countedFieldHowell, rows, hp]
      unfold FieldHowellCostBound
      omega
  | some q =>
      have h2 := countedTwoStage_cost μ q 2
      have h3 := countedTwoStage_cost μ q 3
      simp only [countedFieldHowell, rows, hp]
      unfold FieldHowellCostBound
      omega

/-- The concrete prime-modulus wrapper.  Its successful branch charges one
conversion of the residue representative to an integer; the `none` branch
performs no conversion. -/
def countedPrimeHowell {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) : Counted (Option ℤ) :=
  let result := countedFieldHowell μ
  match result.1 with
  | none => (none, result.2)
  | some z => (some (z.val : ℤ), result.2 + 1)

theorem countedPrimeHowell_value {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) :
    (countedPrimeHowell μ).1 = PrimeHowell.primeHowell μ := by
  rcases hr : countedFieldHowell μ with ⟨result, cost⟩
  have hvalue := countedFieldHowell_value μ
  rw [hr] at hvalue
  cases result <;>
    simp [countedPrimeHowell, hr, PrimeHowell.primeHowell, ← hvalue]

theorem countedPrimeHowell_spec {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) :
    ECDLP.L114.HowellSpec μ (countedPrimeHowell μ).1 := by
  rw [countedPrimeHowell_value]
  exact PrimeHowell.primeHowell_spec μ

def PrimeHowellCostBound (s : ℕ) : ℕ := FieldHowellCostBound s + 1

theorem countedPrimeHowell_cost {N s : ℕ} [NeZero N] [Fact N.Prime]
    (μ : Fin s → Fin 4 → ZMod N) :
    (countedPrimeHowell μ).2 ≤ PrimeHowellCostBound s := by
  rcases hr : countedFieldHowell μ with ⟨result, cost⟩
  have hcost := countedFieldHowell_cost μ
  rw [hr] at hcost
  cases result with
  | none =>
      simp only [countedPrimeHowell, hr]
      unfold PrimeHowellCostBound
      omega
  | some z =>
      simp only [countedPrimeHowell, hr]
      exact Nat.add_le_add_right hcost 1

/-- Exact closed form of the conservative functional-evaluation envelope. -/
theorem primeHowellCostBound_eq (s : ℕ) :
    PrimeHowellCostBound s = s ^ 3 + 11 * s ^ 2 + 39 * s + 44 := by
  unfold PrimeHowellCostBound FieldHowellCostBound TwoStageCostBound
    FirstStageCostBound ClearStageCostBound
  ring

/-- Coarse closed polynomial envelope for the complete counted solver. -/
theorem primeHowellCostBound_polynomial (s : ℕ) :
    PrimeHowellCostBound s ≤ 64 * (s + 1) ^ 3 := by
  unfold PrimeHowellCostBound FieldHowellCostBound TwoStageCostBound
    FirstStageCostBound ClearStageCostBound
  nlinarith [sq_nonneg (s : ℤ), mul_nonneg (Nat.zero_le s) (Nat.zero_le (s * s))]

theorem countedPrimeHowell_polynomial_cost {N s : ℕ}
    [NeZero N] [Fact N.Prime] (μ : Fin s → Fin 4 → ZMod N) :
    (countedPrimeHowell μ).2 ≤ 64 * (s + 1) ^ 3 :=
  (countedPrimeHowell_cost μ).trans (primeHowellCostBound_polynomial s)

end TensorBoundaryBounds.PrimeHowellCost
