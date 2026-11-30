import Mathlib
import ECDLPv2.L114_Main
import MachinePrimeOrderOutput

/-!
# Executable prime-order specialization of Lemma 6.5

For a prime modulus the two Howell valuation-elimination passes are ordinary
field projections.  `primeHowell` performs those two passes, scans the fourth
coordinate, and returns `-r₂/r₃`.  `primeHowell_spec` proves the exact pinned
`ECDLP.L114.HowellSpec`, including completeness of the `none` result.
-/

set_option linter.unusedSectionVars false

namespace TensorBoundaryBounds.PrimeHowell

open Set

variable {q s : ℕ} [NeZero q]

private def closureSubmodule (μ : Fin s → Fin 4 → ZMod q) :
    Submodule (ZMod q) (Fin 4 → ZMod q) where
  carrier := AddSubgroup.closure (Set.range μ)
  zero_mem' := (AddSubgroup.closure (Set.range μ)).zero_mem
  add_mem' := (AddSubgroup.closure (Set.range μ)).add_mem
  smul_mem' a x hx := by
    rw [← ZMod.natCast_zmod_val a, Nat.cast_smul_eq_nsmul]
    exact (AddSubgroup.closure (Set.range μ)).nsmul_mem hx a.val

theorem addClosure_eq_span (μ : Fin s → Fin 4 → ZMod q) :
    AddSubgroup.closure (Set.range μ) =
      (Submodule.span (ZMod q) (Set.range μ)).toAddSubgroup := by
  apply SetLike.ext
  intro x
  change x ∈ closureSubmodule μ ↔ x ∈ Submodule.span (ZMod q) (Set.range μ)
  constructor
  · intro hx
    exact (show closureSubmodule μ ≤ Submodule.span (ZMod q) (Set.range μ) from by
      intro y hy
      exact (Submodule.span (ZMod q) (Set.range μ)).toAddSubgroup.closure_le.mpr
        (fun z hz => Submodule.subset_span hz) hy) hx
  · intro hx
    exact (show Submodule.span (ZMod q) (Set.range μ) ≤ closureSubmodule μ from
      Submodule.span_le.mpr fun z hz => AddSubgroup.subset_closure hz) hx

section Field

variable {K : Type*} [Field K] [DecidableEq K]

def coord (c : Fin 4) : (Fin 4 → K) →ₗ[K] K where
  toFun x := x c
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

def clearMap (c : Fin 4) (p : Fin 4 → K) : (Fin 4 → K) →ₗ[K] (Fin 4 → K) :=
  LinearMap.id - (coord c).smulRight ((p c)⁻¹ • p)

@[simp] theorem clearMap_apply (c : Fin 4) (p x : Fin 4 → K) :
    clearMap c p x = x - (x c * (p c)⁻¹) • p := by
  ext i
  simp [clearMap, coord, mul_smul]

@[simp] theorem clearMap_coord (c : Fin 4) (p x : Fin 4 → K) (hp : p c ≠ 0) :
    clearMap c p x c = 0 := by
  simp [clearMap_apply, hp]

theorem clearMap_eq_self (c : Fin 4) (p x : Fin 4 → K) (hx : x c = 0) :
    clearMap c p x = x := by
  simp [clearMap_apply, hx]

theorem span_clearMap_eq (μ : Fin s → Fin 4 → K) (c : Fin 4)
    (p : Fin 4 → K) (hp : p c ≠ 0) (hpμ : p ∈ Set.range μ) :
    Submodule.span K (Set.range fun i => clearMap c p (μ i)) =
      Submodule.span K (Set.range μ) ⊓ LinearMap.ker (coord c) := by
  apply le_antisymm
  · refine Submodule.span_le.mpr ?_
    intro x hx
    obtain ⟨i, rfl⟩ := hx
    constructor
    · change clearMap c p (μ i) ∈ Submodule.span K (Set.range μ)
      rw [clearMap_apply]
      exact Submodule.sub_mem _ (Submodule.subset_span ⟨i, rfl⟩)
        (Submodule.smul_mem _ _ (Submodule.subset_span hpμ))
    · change clearMap c p (μ i) c = 0
      exact clearMap_coord c p (μ i) hp
  · intro x hx
    have hmap : clearMap c p x ∈
        Submodule.map (clearMap c p) (Submodule.span K (Set.range μ)) :=
      ⟨x, hx.1, rfl⟩
    rw [LinearMap.map_span] at hmap
    have himage : (clearMap c p : (Fin 4 → K) → Fin 4 → K) '' Set.range μ =
        Set.range (fun i => clearMap c p (μ i)) := by
      ext y
      constructor
      · rintro ⟨x, ⟨i, rfl⟩, rfl⟩
        exact ⟨i, rfl⟩
      · rintro ⟨i, rfl⟩
        exact ⟨μ i, ⟨i, rfl⟩, rfl⟩
    rw [himage] at hmap
    have hxc : x c = 0 := by
      have h := hx.2
      change x c = 0 at h
      exact h
    rw [clearMap_eq_self c p x hxc] at hmap
    exact hmap

def pivot (μ : Fin s → Fin 4 → K) (c : Fin 4) : Option (Fin s) :=
  Fin.find? fun i => decide (μ i c ≠ 0)

def clearStage (μ : Fin s → Fin 4 → K) (c : Fin 4) : Fin s → Fin 4 → K :=
  match pivot μ c with
  | none => μ
  | some i =>
      let f := clearMap c (μ i)
      fun j => f (μ j)

theorem pivot_some_nonzero {μ : Fin s → Fin 4 → K} {c : Fin 4} {i : Fin s}
    (h : pivot μ c = some i) : μ i c ≠ 0 := by
  have hi : i ∈ pivot μ c := by simp [h]
  exact of_decide_eq_true (Fin.mem_find?_iff.mp hi).1

theorem pivot_none_zero {μ : Fin s → Fin 4 → K} {c : Fin 4}
    (h : pivot μ c = none) (i : Fin s) : μ i c = 0 := by
  rw [pivot, Fin.find?_decide_eq_dite] at h
  by_cases hex : ∃ j, μ j c ≠ 0
  · simp [hex] at h
  · exact not_ne_iff.mp fun hne => hex ⟨i, hne⟩

theorem clearStage_coord (μ : Fin s → Fin 4 → K) (c : Fin 4) (i : Fin s) :
    clearStage μ c i c = 0 := by
  cases h : pivot μ c with
  | none => simpa [clearStage, h] using pivot_none_zero h i
  | some p =>
      simp only [clearStage, h]
      exact clearMap_coord c (μ p) (μ i) (pivot_some_nonzero h)

theorem span_clearStage_eq (μ : Fin s → Fin 4 → K) (c : Fin 4) :
    Submodule.span K (Set.range (clearStage μ c)) =
      Submodule.span K (Set.range μ) ⊓ LinearMap.ker (coord c) := by
  cases h : pivot μ c with
  | some p =>
      simpa only [clearStage, h] using
        span_clearMap_eq μ c (μ p) (pivot_some_nonzero h) ⟨p, rfl⟩
  | none =>
      rw [show clearStage μ c = μ by simp [clearStage, h]]
      apply le_antisymm
      · intro x hx
        refine ⟨hx, ?_⟩
        have hle : Submodule.span K (Set.range μ) ≤ LinearMap.ker (coord c) := by
          refine Submodule.span_le.mpr ?_
          rintro y ⟨i, rfl⟩
          change μ i c = 0
          exact pivot_none_zero h i
        exact hle hx
      · exact inf_le_left

theorem clearStage_preserves_zero (μ : Fin s → Fin 4 → K) (c d : Fin 4)
    (hμ : ∀ i, μ i d = 0) (i : Fin s) : clearStage μ c i d = 0 := by
  cases h : pivot μ c with
  | none => simpa [clearStage, h] using hμ i
  | some p =>
      simp only [clearStage, h, clearMap_apply]
      simp [hμ]

def twoStage (μ : Fin s → Fin 4 → K) : Fin s → Fin 4 → K :=
  let first := clearStage μ 0
  clearStage first 1

@[simp] theorem twoStage_zero (μ : Fin s → Fin 4 → K) (i : Fin s) :
    twoStage μ i 0 = 0 ∧ twoStage μ i 1 = 0 := by
  constructor
  · exact clearStage_preserves_zero (clearStage μ 0) 1 0 (clearStage_coord μ 0) i
  · exact clearStage_coord (clearStage μ 0) 1 i

theorem span_twoStage_eq (μ : Fin s → Fin 4 → K) :
    Submodule.span K (Set.range (twoStage μ)) =
      (Submodule.span K (Set.range μ) ⊓ LinearMap.ker (coord 0)) ⊓
        LinearMap.ker (coord 1) := by
  rw [twoStage, span_clearStage_eq, span_clearStage_eq]

def target (z : K) : Fin 4 → K := ![0, 0, z, -1]

def fieldHowell (μ : Fin s → Fin 4 → K) : Option K :=
  let rows := twoStage μ
  match pivot rows 3 with
  | none => none
  | some i => some (-(rows i 2) / rows i 3)

def FieldHowellSpec (μ : Fin s → Fin 4 → K) (r : Option K) : Prop :=
  (∀ z, r = some z → target z ∈ Submodule.span K (Set.range μ)) ∧
  (r = none → ¬ ∃ z, target z ∈ Submodule.span K (Set.range μ))

theorem fieldHowell_spec (μ : Fin s → Fin 4 → K) : FieldHowellSpec μ (fieldHowell μ) := by
  constructor
  · intro z hz
    cases hp : pivot (twoStage μ) 3 with
    | none => simp [fieldHowell, hp] at hz
    | some i =>
        have hi3 : twoStage μ i 3 ≠ 0 := pivot_some_nonzero hp
        have hzval : z = -(twoStage μ i 2) / twoStage μ i 3 := by
          simpa only [fieldHowell, hp, Option.some.injEq] using hz.symm
        let a : K := -(twoStage μ i 3)⁻¹
        have hvec : target z = a • twoStage μ i := by
          ext j
          fin_cases j <;> simp [target, a, hzval, div_eq_mul_inv, hi3, mul_comm]
        rw [hvec]
        have hrow : twoStage μ i ∈ Submodule.span K (Set.range (twoStage μ)) :=
          Submodule.subset_span ⟨i, rfl⟩
        have horig : twoStage μ i ∈ Submodule.span K (Set.range μ) := by
          rw [span_twoStage_eq] at hrow
          exact hrow.1.1
        exact Submodule.smul_mem _ a horig
  · intro hnone
    cases hp : pivot (twoStage μ) 3 with
    | some i => simp [fieldHowell, hp] at hnone
    | none =>
        intro hex
        obtain ⟨z, hz⟩ := hex
        have hzero0 : target z ∈ LinearMap.ker (coord 0) := by
          change target z 0 = 0
          simp [target]
        have hzero1 : target z ∈ LinearMap.ker (coord 1) := by
          change target z 1 = 0
          simp [target]
        have hfinal : target z ∈ Submodule.span K (Set.range (twoStage μ)) := by
          rw [span_twoStage_eq]
          exact ⟨⟨hz, hzero0⟩, hzero1⟩
        have hle3 : Submodule.span K (Set.range (twoStage μ)) ≤ LinearMap.ker (coord 3) := by
          refine Submodule.span_le.mpr ?_
          rintro y ⟨i, rfl⟩
          change twoStage μ i 3 = 0
          exact pivot_none_zero hp i
        have hcontra := hle3 hfinal
        change target z 3 = 0 at hcontra
        simp [target] at hcontra

end Field

section ZMod

variable {N : ℕ} [NeZero N] [Fact N.Prime]

def primeHowell (μ : Fin s → Fin 4 → ZMod N) : Option ℤ :=
  (fieldHowell μ).map fun z => (z.val : ℤ)

theorem primeHowell_spec (μ : Fin s → Fin 4 → ZMod N) :
    ECDLP.L114.HowellSpec μ (primeHowell μ) := by
  have hfield := fieldHowell_spec μ
  constructor
  · intro z hz
    cases hr : fieldHowell μ with
    | none => simp [primeHowell, hr] at hz
    | some w =>
        have hzw : z = (w.val : ℤ) := by
          simpa only [primeHowell, hr, Option.map_some, Option.some.injEq] using hz.symm
        have hw := hfield.1 w hr
        rw [addClosure_eq_span]
        rw [hzw]
        simpa [target, ZMod.natCast_zmod_val] using hw
  · intro hnone
    have hfieldNone : fieldHowell μ = none := by
      cases hr : fieldHowell μ with
      | none => rfl
      | some w => simp [primeHowell, hr] at hnone
    intro hex
    apply hfield.2 hfieldNone
    obtain ⟨z, hz⟩ := hex
    refine ⟨(z : ZMod N), ?_⟩
    rw [addClosure_eq_span] at hz
    simpa [target] using hz

end ZMod

end TensorBoundaryBounds.PrimeHowell

namespace TensorBoundaryBounds

open Classical in
/-- The prime-order machine round with its deterministic local solver filled
in.  There is no remaining `HowellSpec` premise: `PrimeHowell.primeHowell`
constructs the unique local result from the collected kernel rows. -/
theorem machineRoundSpec_primeOrder_howell_output
    {p : ℕ} [Fact p.Prime] (hp2 : p ≠ 2) (n a b : ℕ)
    (a_lt : a < p) (b_lt : b < p)
    (T : Finset (ZMod p))
    (cardBelow : T.card < p)
    (minimalRoot : (T.card - 1) ^ (n + 1) < p)
    (rootCovers : p ≤ T.card ^ (n + 1))
    (memberBound : ∀ x ∈ T, x.val ≤ T.card)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    {N s draws : ℕ} [Fact N.Prime] [NeZero N] [NeZero draws]
    (H1 H2 P Q : (ECDLP.L51.Wc p a b).toAffine.Point)
    (hN : ∀ R : (ECDLP.L51.Wc p a b).toAffine.Point, N • R = 0)
    (hsurj : Function.Surjective (ECDLP.L114.evG ![H1, H2, P, Q] hN))
    (enoughSlack : 4 ≤ s)
    (largeOrder :
      8 * sInf {B | p ≤ B ^ (n + 1)} ≤ N)
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card (ECDLP.L51.Wc p a b).toAffine.Point ≤
      (((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card : ℝ))
    (enoughDraws :
      2 * (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ)) ≤
        c * draws)
    (d : ℤ) (hQ : Q = d • P) :
    let B := sInf {B | p ≤ B ^ (n + 1)}
    let q : Fin 1 → ℕ := fun _ => N
    let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
      intro i
      fin_cases i
      simp [q, ECDLP.L114.cofac]
    let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
    let R := machineRoundSpec (N := N) (s := s) (draws := draws)
      n a b V hN nonsingular
    let Ω := Fin draws → (Fin 4 → ZMod N)
    ∃ ν : ℕ, ν < 8 * B ∧ ∃ tags : Ω,
      R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift ν) [] draws tags) ∧
      ¬ (N : ℤ) ∣
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift ν) [] draws tags) -
          Matrix.scalar (Fin (2 * B)) (ν : ℤ)).det ∧
      let μ : Fin 1 → Fin s → Fin 4 → ZMod N := fun i =>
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
      let res : Fin 1 → Option ℤ := fun i => PrimeHowell.primeHowell (μ i)
      ∃ o, ECDLP.L114.runFinal q P Q res = some o ∧ o • P = Q := by
  dsimp only
  let B := sInf {B | p ≤ B ^ (n + 1)}
  let q : Fin 1 → ℕ := fun _ => N
  let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
    intro i
    fin_cases i
    simp [q, ECDLP.L114.cofac]
  let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  have success := machineRoundSpec_primeOrder_output hp2 n a b
    a_lt b_lt T cardBelow minimalRoot rootCovers memberBound nonsingular
    H1 H2 P Q hN hsurj enoughSlack largeOrder c cNonnegative cAtMostOne
    coverage enoughDraws d hQ
  dsimp only at success
  obtain ⟨ν, hν, tags, hAcc, hBlock, hFinish⟩ := success
  let μ : Fin 1 → Fin s → Fin 4 → ZMod N := fun i =>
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
  let res : Fin 1 → Option ℤ := fun i => PrimeHowell.primeHowell (μ i)
  refine ⟨ν, hν, tags, hAcc, hBlock, ?_⟩
  exact hFinish res fun i => PrimeHowell.primeHowell_spec (μ i)

end TensorBoundaryBounds
