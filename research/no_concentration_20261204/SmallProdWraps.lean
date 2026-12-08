/-
  SmallProdWraps.lean — the wrap ledger on the `c = 0` row.

  `SmallProdUpper.lean` handled the case `X² ≤ 2p` for the square family
  (cube side equal to the pattern threshold), where the quotient `⌊xy/p⌋`
  is at most `1`.  This file separates the two scales: the input cube has
  side `X = 2^f` (free low bits of `x, y`) and the row is `z < Z = 2^(b−l)`
  (the top `l` bits of `z` fixed to zero).  Every fibre point lies in the
  strip

      q·p ≤ x·y < q·p + Z,     q = ⌊xy/p⌋,

  and `q < ⌊(X²−1)/p⌋ + 1`.  Each strip contributes at most
  `Z·(1 + log X) + 3X` (for fixed `x`, the admissible `y` lie in an interval
  of length `Z/x`; the `3X` covers the `x = 0` row), so

      fibre ≤ W · (Z·(1 + log X) + 3X),    W = ⌊(X²−1)/p⌋ + 1.

  Proved here:

    * `stripXZ` — the strip `a ≤ xy < a + Z` on the cube `x, y < X`.
    * `row_interval_le` — one row of a strip has at most `Z/x + 2` values.
    * `sum_div_gen` — `Σ_{x<X} Z/x ≤ Z·(1 + log X)`.
    * `stripXZ_card_real_le` — each strip is at most `Z·(1 + log X) + 3X`.
    * `fibreXZ_subset_wraps` — the `W`-strip cover.
    * `fibreXZ_card_wraps` — `fibre ≤ W·(Z·(1 + log X) + 3X)`.
    * `fibreXZ_upper` — at `X = 2^f`, `Z = 2^g`, the same with logarithms
      evaluated.
    * Toys: `W` at `X = 16` is `2` for `p = 211` and `3` for `p = 113`.

  What this gives.  In the chain's regime `d = 2f`, `d − l = b/2` (so
  `Z = 2^(b−l) = 2^(3b/2−2f)`) and `p > 2^(b−1)`, `W ≤ 2^(2f−b+1)`, and the
  ratio of the bound to the target `2^(d−l) = 2^(2f−l)` is

      2·(1 + f·log 2) + 3·2^(3f−3b/2+1).

  At the critical `f = b/2` this is `O(b)`, recovering section 44 up to
  constants; for `f > b/2` the second term is the price of the wraps.  With
  the budget `4·ε ≤ b` the method covers `f ≤ 7b/12`, i.e. pattern sizes
  `l ≤ 2b/3`.  What it does not do: bound the fibre when `W` is large.
  That is the open `hScale`.

  Imports `SmallProdUpper`.  Audit: see small_prod_wraps_audit.log.
-/

import SmallProdUpper

open Classical

namespace SmallProdWraps

open SmallProd SmallProdUpper

/-! ## 1. The cube, the fibre and the strips -/

/-- The cube `x, y < X`. -/
def cubeX (X : ℕ) : Finset (ℕ × ℕ) := Finset.range X ×ˢ Finset.range X

/-- The fibre of the row `z < Z` (the top bits of `z` fixed to zero). -/
noncomputable def fibreXZ (X Z p : ℕ) : Finset (ℕ × ℕ) :=
  (cubeX X).filter (fun r => r.1 * r.2 % p < Z)

/-- The strip `a ≤ xy < a + Z`. -/
noncomputable def stripXZ (X Z a : ℕ) : Finset (ℕ × ℕ) :=
  (cubeX X).filter (fun r => a ≤ r.1 * r.2 ∧ r.1 * r.2 < a + Z)

/-! ## 2. One row of a strip -/

/-- A row of a strip: for `x > 0` and any `a`, the number of `y < X` with
`a ≤ x·y < a + Z` is at most `Z/x + 2`. -/
theorem row_interval_le (X Z a x : ℕ) (hx : 0 < x) :
    ((Finset.range X).filter (fun y => a ≤ x * y ∧ x * y < a + Z)).card
      ≤ Z / x + 2 := by
  classical
  have hsub : (Finset.range X).filter (fun y => a ≤ x * y ∧ x * y < a + Z)
      ⊆ Finset.Ico (a / x) ((a + Z) / x + 1) := by
    intro y hy
    simp only [Finset.mem_filter, Finset.mem_range] at hy
    obtain ⟨-, ha, hlt⟩ := hy
    rw [Finset.mem_Ico]
    constructor
    · have h := Nat.div_le_div_right (c := x) ha
      rwa [Nat.mul_div_right y hx] at h
    · have h := Nat.div_le_div_right (c := x) (le_of_lt hlt)
      rw [Nat.mul_div_right y hx] at h
      omega
  calc ((Finset.range X).filter (fun y => a ≤ x * y ∧ x * y < a + Z)).card
      ≤ (Finset.Ico (a / x) ((a + Z) / x + 1)).card := Finset.card_le_card hsub
    _ = (a + Z) / x + 1 - a / x := by rw [Nat.card_Ico]
    _ ≤ Z / x + 2 := by
        have hadd : (a + Z) / x ≤ a / x + Z / x + 1 := by
          rw [Nat.add_div hx]
          split <;> omega
        rw [Nat.sub_le_iff_le_add']
        omega

/-! ## 3. The harmonic sum -/

/-- `Σ_{x<X} Z/x ≤ Z·(1 + log X)` (in ℝ, with `Z/0 = 0`). -/
theorem sum_div_gen (X Z : ℕ) (hX : 1 ≤ X) :
    (∑ x ∈ Finset.range X, (Z : ℝ) / (x : ℝ))
      ≤ (Z : ℝ) * (1 + Real.log X) := by
  classical
  have hzero : (∑ x ∈ Finset.range X, (Z : ℝ) / (x : ℝ))
      = ∑ x ∈ Finset.Ico 1 X, (Z : ℝ) / (x : ℝ) := by
    rw [Finset.range_eq_Ico,
      Finset.sum_eq_sum_Ico_succ_bot (by omega) (fun x => (Z : ℝ) / (x : ℝ))]
    simp
  rw [hzero, Finset.sum_Ico_eq_sum_range (fun x => (Z : ℝ) / (x : ℝ)) 1 X]
  have hterm : ∀ k ∈ Finset.range (X - 1),
      (Z : ℝ) / ((1 + k : ℕ) : ℝ) ≤ (Z : ℝ) * ((1 + k : ℕ) : ℝ)⁻¹ := by
    intro k _
    rw [div_eq_mul_inv]
  calc (∑ k ∈ Finset.range (X - 1), (Z : ℝ) / ((1 + k : ℕ) : ℝ))
      ≤ ∑ k ∈ Finset.range (X - 1), (Z : ℝ) * ((1 + k : ℕ) : ℝ)⁻¹ :=
        Finset.sum_le_sum hterm
    _ = (Z : ℝ) * (harmonic (X - 1) : ℝ) := by
        rw [← Finset.mul_sum]
        congr 1
        have hh : (harmonic (X - 1) : ℝ)
            = ∑ k ∈ Finset.range (X - 1), ((k + 1 : ℕ) : ℝ)⁻¹ := by
          rw [harmonic]
          push_cast
          rfl
        rw [hh]
        refine Finset.sum_congr rfl (fun k _ => ?_)
        rw [Nat.add_comm]
    _ ≤ (Z : ℝ) * (1 + Real.log X) := by
        by_cases hX1 : X = 1
        · subst hX1
          simp
        · have hX2 : 2 ≤ X := by omega
          have h := harmonic_le_one_add_log (X - 1)
          have hlogmono : Real.log ((X - 1 : ℕ) : ℝ) ≤ Real.log (X : ℝ) := by
            have hpos : (0 : ℝ) < ((X - 1 : ℕ) : ℝ) := by
              have h' : 0 < X - 1 := Nat.sub_pos_of_lt (by omega)
              exact_mod_cast h'
            refine Real.log_le_log hpos ?_
            exact_mod_cast (Nat.sub_le X 1)
          have hZ0 : (0 : ℝ) ≤ Z := Nat.cast_nonneg Z
          nlinarith

/-! ## 4. One strip -/

/-- Each strip is at most `Z·(1 + log X) + 3X` (the `3X` covers the
`x = 0` row, which is present only for `a = 0` but costs nothing otherwise). -/
theorem stripXZ_card_real_le (X Z a : ℕ) (hX : 1 ≤ X) :
    ((stripXZ X Z a).card : ℝ) ≤ (Z : ℝ) * (1 + Real.log X) + 3 * X := by
  classical
  let f : ℕ → ℕ := fun x =>
    ((Finset.range X).filter (fun y => a ≤ x * y ∧ x * y < a + Z)).card
  have hrowfun : (stripXZ X Z a).card = ∑ x ∈ Finset.range X, f x := by
    rw [stripXZ, cubeX, Finset.card_filter, Finset.sum_product]
    refine Finset.sum_congr rfl (fun x _ => ?_)
    rw [Finset.sum_boole]
    rfl
  have hsplit : (∑ x ∈ Finset.range X, f x) = f 0 + ∑ x ∈ Finset.Ico 1 X, f x := by
    rw [Finset.range_eq_Ico,
      Finset.sum_eq_sum_Ico_succ_bot (by omega) f]
  have hf0 : (f 0 : ℝ) ≤ X := by
    have h : f 0 ≤ X :=
      (Finset.card_le_card (Finset.filter_subset _ _)).trans_eq (Finset.card_range X)
    exact_mod_cast h
  have hIco : (∑ x ∈ Finset.Ico 1 X, (f x : ℝ))
      ≤ ∑ x ∈ Finset.Ico 1 X, ((Z : ℝ) / (x : ℝ) + 2) := by
    refine Finset.sum_le_sum (fun x hx => ?_)
    rw [Finset.mem_Ico] at hx
    have hx0 : 0 < x := hx.1
    have h := row_interval_le X Z a x hx0
    have hcast : (f x : ℝ) ≤ ((Z / x + 2 : ℕ) : ℝ) := by exact_mod_cast h
    refine hcast.trans ?_
    have hle : ((Z / x : ℕ) : ℝ) ≤ (Z : ℝ) / (x : ℝ) := Nat.cast_div_le
    push_cast
    linarith
  have hIco_le : (∑ x ∈ Finset.Ico 1 X, ((Z : ℝ) / (x : ℝ) + 2))
      ≤ ∑ x ∈ Finset.range X, ((Z : ℝ) / (x : ℝ) + 2) := by
    refine Finset.sum_le_sum_of_subset_of_nonneg ?_ ?_
    · intro x hx
      rw [Finset.mem_Ico] at hx
      rw [Finset.mem_range]
      omega
    · intro x _ _
      positivity
  have hsum : (∑ x ∈ Finset.range X, ((Z : ℝ) / (x : ℝ) + 2))
      = (∑ x ∈ Finset.range X, ((Z : ℝ) / (x : ℝ))) + 2 * X := by
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_range, nsmul_eq_mul]
    ring
  have hZ : (∑ x ∈ Finset.range X, ((Z : ℝ) / (x : ℝ)))
      ≤ (Z : ℝ) * (1 + Real.log X) :=
    sum_div_gen X Z hX
  have hcardR : ((stripXZ X Z a).card : ℝ)
      = (f 0 : ℝ) + ∑ x ∈ Finset.Ico 1 X, (f x : ℝ) := by
    rw [hrowfun, hsplit, Nat.cast_add, Nat.cast_sum]
  rw [hcardR]
  nlinarith [hf0, hIco, hIco_le, hsum, hZ]

/-! ## 5. The wrap cover and the ledger -/

/-- Every fibre point lies in the strip of its quotient, and the quotient is
below `⌊(X²−1)/p⌋ + 1`. -/
theorem fibreXZ_subset_wraps (X Z p : ℕ) (hX : 1 ≤ X) :
    fibreXZ X Z p ⊆
      (Finset.range ((X * X - 1) / p + 1)).biUnion (fun q => stripXZ X Z (q * p)) := by
  classical
  intro r hr
  obtain ⟨hcube, hmod⟩ := Finset.mem_filter.mp hr
  obtain ⟨h1, h2⟩ := Finset.mem_product.mp hcube
  rw [Finset.mem_range] at h1 h2
  simp only [Finset.mem_biUnion, Finset.mem_range]
  refine ⟨r.1 * r.2 / p, ?_, ?_⟩
  · have hxy : r.1 * r.2 ≤ X * X - 1 := by
      have hlt : r.1 * r.2 < X * X := by
        rcases Nat.eq_zero_or_pos r.2 with h | h
        · rw [h, Nat.mul_zero]
          exact Nat.mul_pos (by omega) (by omega)
        · exact lt_of_lt_of_le (Nat.mul_lt_mul_of_pos_right h1 h)
            (Nat.mul_le_mul (le_refl X) h2.le)
      omega
    have hle := Nat.div_le_div_right hxy (c := p)
    omega
  · simp only [stripXZ, Finset.mem_filter]
    refine ⟨Finset.mem_product.mpr
      ⟨Finset.mem_range.mpr h1, Finset.mem_range.mpr h2⟩, ?_, ?_⟩
    · exact Nat.div_mul_le_self (r.1 * r.2) p
    · have hmod' : r.1 * r.2 % p = r.1 * r.2 - (r.1 * r.2 / p) * p := by
        rw [Nat.mod_eq_sub_mul_div]
        rw [Nat.mul_comm p (r.1 * r.2 / p)]
      rw [hmod'] at hmod
      have hqle : (r.1 * r.2 / p) * p ≤ r.1 * r.2 :=
        Nat.div_mul_le_self (r.1 * r.2) p
      omega

/-- **The wrap ledger.**  The fibre of the `z < Z` row is at most the wrap
count times the single-strip bound. -/
theorem fibreXZ_card_wraps (X Z p : ℕ) (hX : 1 ≤ X) (_hp : 0 < p) :
    ((fibreXZ X Z p).card : ℝ) ≤
      ((((X * X - 1) / p + 1 : ℕ)) : ℝ)
        * ((Z : ℝ) * (1 + Real.log X) + 3 * X) := by
  classical
  set Q : ℕ := (X * X - 1) / p + 1 with hQ
  have hcover : fibreXZ X Z p ⊆
      (Finset.range Q).biUnion (fun q => stripXZ X Z (q * p)) := by
    rw [hQ]
    exact fibreXZ_subset_wraps X Z p hX
  have hcard : (fibreXZ X Z p).card
      ≤ ∑ q ∈ Finset.range Q, (stripXZ X Z (q * p)).card :=
    (Finset.card_le_card hcover).trans Finset.card_biUnion_le
  have hterm : ∀ q ∈ Finset.range Q,
      ((stripXZ X Z (q * p)).card : ℝ) ≤ (Z : ℝ) * (1 + Real.log X) + 3 * X :=
    fun q _ => stripXZ_card_real_le X Z (q * p) hX
  have hcast : ((fibreXZ X Z p).card : ℝ)
      ≤ ∑ q ∈ Finset.range Q, ((stripXZ X Z (q * p)).card : ℝ) := by
    have h := (Nat.cast_le (α := ℝ)).mpr hcard
    rw [Nat.cast_sum] at h
    exact h
  calc ((fibreXZ X Z p).card : ℝ)
      ≤ ∑ q ∈ Finset.range Q, ((stripXZ X Z (q * p)).card : ℝ) := hcast
    _ ≤ ∑ q ∈ Finset.range Q, ((Z : ℝ) * (1 + Real.log X) + 3 * X) :=
        Finset.sum_le_sum hterm
    _ = (Q : ℝ) * ((Z : ℝ) * (1 + Real.log X) + 3 * X) := by
        rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]

/-- The ledger at `X = 2^f`, `Z = 2^g`. -/
theorem fibreXZ_upper (f g p : ℕ) (_hf : 1 ≤ f) (hp : 0 < p) :
    ((fibreXZ (2 ^ f) (2 ^ g) p).card : ℝ) ≤
      ((((2 ^ f * 2 ^ f - 1) / p + 1 : ℕ)) : ℝ)
        * ((2 : ℝ) ^ g * (1 + (f : ℝ) * Real.log 2) + 3 * (2 : ℝ) ^ f) := by
  have hX : 1 ≤ 2 ^ f := Nat.one_le_two_pow
  have h := fibreXZ_card_wraps (2 ^ f) (2 ^ g) p hX hp
  have hpowX : ((2 ^ f : ℕ) : ℝ) = (2 : ℝ) ^ f := by push_cast; ring
  have hpowZ : ((2 ^ g : ℕ) : ℝ) = (2 : ℝ) ^ g := by push_cast; ring
  rw [hpowX, hpowZ] at h
  have hlog : Real.log ((2 : ℝ) ^ f) = (f : ℝ) * Real.log 2 := Real.log_pow 2 f
  rw [hlog] at h
  exact h

/-! ## 6. Toys -/

/-- `X = 16`, `p = 211`: `(255)/211 + 1 = 2` strips. -/
theorem toy_wraps_211 : (16 * 16 - 1) / 211 + 1 = 2 := by decide

/-- `X = 16`, `p = 113`: `(255)/113 + 1 = 3` strips. -/
theorem toy_wraps_113 : (16 * 16 - 1) / 113 + 1 = 3 := by decide

end SmallProdWraps
