/-
  SmallProdUpper.lean — the matching upper bound on the small-product family.

  `SmallProd.lean` showed the fibre is at least `2^k·(k-1)·log 2/4` on the
  low-`k` cube (the row "the top bits of `z` are zero"), so the excess is at
  least `log₂k - 3` bits.  This file gives the matching upper bound.

  At `b = 2k` and `p > 2^(2k-1)` the quotient `⌊xy/p⌋` is at most `1` for
  `x, y < 2^k` (since `xy < 2^(2k) ≤ 2p`).  So the fibre of the low-`k`
  pattern is the union of exactly two strips:

      { xy < 2^k }  ∪  { p ≤ xy < p + 2^k },

  the small products and one strip just above `p`.  Each strip is bounded by
  the row/divisor count: for fixed `x`, the admissible `y` lie in an interval
  of length `N/x`, and `Σ_{x< N} N/x ≤ N·(1 + log N)`.

  Proved here:

    * `row1_le` — one strip row has at most `N/x + 2` values of `y`.
    * `divSum_upper` — `Σ_{x≤M} ⌊M/x⌋ ≤ M·(1 + log M)`.
    * `strip0L_card_le`, `strip1L_card_le` — each strip is at most
      `N·(1 + log N) + 2N` (in ℝ).
    * `fibreModL_card_le` — the whole fibre is at most
      `2N·(1 + log N) + 6N`.
    * `fibreMod_upper` — at `N = 2^k`, at most `2^k·(2k·log 2 + 8)`.
    * `excess_two_sided` — with `SmallProd.fibre_lower`, the ratio to `2^k`
      lies between `(k−1)·log 2/4` and `2k·log 2 + 8`: the excess is `Θ(log k)`.

  What this gives.  On this family the strip decomposition closes: the wrap
  count is `2`, and the divisor/row count supplies the matching upper bound.
  The open `hScale` is exactly the case where the wrap count is not bounded
  (the quotient takes many values), which needs a different argument.  This
  file does not treat that case.

  Imports `SmallProd`.  Audit: see small_prod_upper_audit.log.
-/

import SmallProd

open Classical

namespace SmallProdUpper

open SmallProd

/-! ## 1. The two-strip decomposition -/

/-- The cube `x, y < L`. -/
def cubeL (L : ℕ) : Finset (ℕ × ℕ) := Finset.range L ×ˢ Finset.range L

/-- The fibre of the low-`L` pattern: `x·y mod p < L`. -/
noncomputable def fibreModL (L p : ℕ) : Finset (ℕ × ℕ) :=
  (cubeL L).filter (fun r => r.1 * r.2 % p < L)

/-- The small-product strip. -/
noncomputable def strip0L (L : ℕ) : Finset (ℕ × ℕ) :=
  (cubeL L).filter (fun r => r.1 * r.2 < L)

/-- The strip `p ≤ x·y < p + L`. -/
noncomputable def strip1L (L p : ℕ) : Finset (ℕ × ℕ) :=
  (cubeL L).filter (fun r => p ≤ r.1 * r.2 ∧ r.1 * r.2 < p + L)

/-- **The decomposition.**  If `L² ≤ 2p` and `x, y < L`, the quotient
`⌊xy/p⌋` is `0` or `1`, so the fibre is the union of the two strips. -/
theorem fibreModL_subset (L p : ℕ) (hL : 1 ≤ L) (_hp : 0 < p) (hpL : L * L ≤ 2 * p) :
    fibreModL L p ⊆ strip0L L ∪ strip1L L p := by
  classical
  intro r hr
  simp only [fibreModL, strip0L, strip1L, cubeL, Finset.mem_filter,
    Finset.mem_product, Finset.mem_range, Finset.mem_union] at hr ⊢
  obtain ⟨⟨h1, h2⟩, hmod⟩ := hr
  have hxy : r.1 * r.2 < L * L := by
    rcases Nat.eq_zero_or_pos r.2 with h | h
    · rw [h, Nat.mul_zero]
      exact Nat.mul_pos (by omega) (by omega)
    · exact lt_of_lt_of_le (Nat.mul_lt_mul_of_pos_right h1 h)
        (Nat.mul_le_mul (le_refl L) h2.le)
  have h2p : r.1 * r.2 < 2 * p := lt_of_lt_of_le hxy hpL
  by_cases hlt : r.1 * r.2 < p
  · left
    refine ⟨⟨h1, h2⟩, ?_⟩
    rwa [Nat.mod_eq_of_lt hlt] at hmod
  · right
    have hp_le : p ≤ r.1 * r.2 := le_of_not_gt hlt
    have hdiv : r.1 * r.2 / p = 1 := by
      refine Nat.div_eq_of_lt_le (by simpa using hp_le) ?_
      simpa [one_mul] using h2p
    have hmod' : r.1 * r.2 % p = r.1 * r.2 - p := by
      rw [Nat.mod_eq_sub_mul_div, hdiv, mul_one]
    refine ⟨⟨h1, h2⟩, hp_le, ?_⟩
    rw [hmod'] at hmod
    omega

/-! ## 2. The upper bounds on the two strips -/

/-- The divisor sum is at most `M·(1 + log M)`. -/
theorem divSum_upper (M : ℕ) :
    (∑ x ∈ Finset.Icc 1 M, ((M / x : ℕ) : ℝ)) ≤ (M : ℝ) * (1 + Real.log M) := by
  classical
  have hterm : ∀ x ∈ Finset.Icc 1 M, ((M / x : ℕ) : ℝ) ≤ (M : ℝ) * (x : ℝ)⁻¹ := by
    intro x _
    have h : ((M / x : ℕ) : ℝ) ≤ (M : ℝ) / (x : ℝ) := Nat.cast_div_le
    simpa [div_eq_mul_inv] using h
  have hsum : (∑ x ∈ Finset.Icc 1 M, ((M / x : ℕ) : ℝ))
      ≤ ∑ x ∈ Finset.Icc 1 M, (M : ℝ) * (x : ℝ)⁻¹ :=
    Finset.sum_le_sum hterm
  have hharm : (harmonic M : ℝ) = ∑ x ∈ Finset.Icc 1 M, ((x : ℝ))⁻¹ := by
    rw [harmonic_eq_sum_Icc]
    push_cast
    rfl
  calc (∑ x ∈ Finset.Icc 1 M, ((M / x : ℕ) : ℝ))
      ≤ ∑ x ∈ Finset.Icc 1 M, (M : ℝ) * (x : ℝ)⁻¹ := hsum
    _ = (M : ℝ) * (harmonic M : ℝ) := by
        rw [hharm, Finset.mul_sum]
    _ ≤ (M : ℝ) * (1 + Real.log M) := by
        have h := harmonic_le_one_add_log M
        have hM0 : (0 : ℝ) ≤ M := Nat.cast_nonneg M
        nlinarith

/-- The positive pairs `x, y ≥ 1`, `xy ≤ L-1`. -/
noncomputable def smallPairsL (L : ℕ) : Finset (ℕ × ℕ) :=
  ((Finset.Icc 1 (L - 1)) ×ˢ (Finset.Icc 1 (L - 1))).filter
    (fun r => r.1 * r.2 ≤ L - 1)

/-- The hyperbola count for `L`. -/
theorem card_smallPairsL (L : ℕ) :
    (smallPairsL L).card = ∑ x ∈ Finset.Icc 1 (L - 1), (L - 1) / x := by
  classical
  rw [smallPairsL, Finset.card_filter, Finset.sum_product]
  refine Finset.sum_congr rfl (fun x hx => ?_)
  rw [Finset.sum_boole]
  rw [Finset.mem_Icc] at hx
  have hx0 : 0 < x := by omega
  have hset : (Finset.Icc 1 (L - 1)).filter (fun y => x * y ≤ L - 1)
      = Finset.Icc 1 ((L - 1) / x) := by
    ext y
    rw [Finset.mem_filter, Finset.mem_Icc, Finset.mem_Icc]
    constructor
    · rintro ⟨⟨hy1, -⟩, hxy⟩
      exact ⟨hy1, (Nat.le_div_iff_mul_le hx0).mpr (by simpa [Nat.mul_comm] using hxy)⟩
    · rintro ⟨hy1, hyN⟩
      refine ⟨⟨hy1, ?_⟩, (by simpa [Nat.mul_comm] using (Nat.le_div_iff_mul_le hx0).mp hyN)⟩
      have hle := Nat.div_le_self (L - 1) x
      omega
  rw [hset]
  simp

/-- The small-product strip sits in the positive pairs plus the two axes. -/
theorem strip0L_subset (L : ℕ) (hL : 1 ≤ L) :
    strip0L L ⊆ smallPairsL L
      ∪ (cubeL L).filter (fun r => r.1 = 0)
      ∪ (cubeL L).filter (fun r => r.2 = 0) := by
  intro r hr
  obtain ⟨hcube, hxy⟩ := Finset.mem_filter.mp hr
  obtain ⟨h1, h2⟩ := Finset.mem_product.mp hcube
  rw [Finset.mem_range] at h1 h2
  rw [Finset.mem_union, Finset.mem_union]
  by_cases hx0 : r.1 = 0
  · exact Or.inl (Or.inr (Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨Finset.mem_range.mpr h1, Finset.mem_range.mpr h2⟩, hx0⟩))
  · by_cases hy0 : r.2 = 0
    · exact Or.inr (Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨Finset.mem_range.mpr h1, Finset.mem_range.mpr h2⟩, hy0⟩)
    · refine Or.inl (Or.inl (Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨?_, ?_⟩, ?_⟩))
      · rw [Finset.mem_Icc]; omega
      · rw [Finset.mem_Icc]; omega
      · omega

/-- The small-product strip is at most `L(1 + log L) + 2L` (in ℝ). -/
theorem strip0L_card_real_le (L : ℕ) (hL : 2 ≤ L) :
    ((strip0L L).card : ℝ) ≤ (L : ℝ) * (1 + Real.log L) + 2 * L := by
  classical
  have hcard0 : (strip0L L).card ≤ (smallPairsL L).card + L + L := by
    refine (Finset.card_le_card (strip0L_subset L (by omega))).trans ?_
    have h1 := Finset.card_union_le (smallPairsL L ∪ (cubeL L).filter (fun r => r.1 = 0))
      ((cubeL L).filter (fun r => r.2 = 0))
    have h2 := Finset.card_union_le (smallPairsL L)
      ((cubeL L).filter (fun r => r.1 = 0))
    have hzx : ((cubeL L).filter (fun r => r.1 = 0)).card ≤ L := by
      have hsub : (cubeL L).filter (fun r => r.1 = 0)
          ⊆ ({0} : Finset ℕ) ×ˢ Finset.range L := by
        intro r hr
        simp only [cubeL, Finset.mem_filter, Finset.mem_product, Finset.mem_range,
          Finset.mem_singleton] at hr ⊢
        exact ⟨hr.2, hr.1.2⟩
      calc ((cubeL L).filter (fun r => r.1 = 0)).card
          ≤ (({0} : Finset ℕ) ×ˢ Finset.range L).card := Finset.card_le_card hsub
        _ = L := by simp
    have hzy : ((cubeL L).filter (fun r => r.2 = 0)).card ≤ L := by
      have hsub : (cubeL L).filter (fun r => r.2 = 0)
          ⊆ Finset.range L ×ˢ ({0} : Finset ℕ) := by
        intro r hr
        simp only [cubeL, Finset.mem_filter, Finset.mem_product, Finset.mem_range,
          Finset.mem_singleton] at hr ⊢
        exact ⟨hr.1.1, hr.2⟩
      calc ((cubeL L).filter (fun r => r.2 = 0)).card
          ≤ (Finset.range L ×ˢ ({0} : Finset ℕ)).card := Finset.card_le_card hsub
        _ = L := by simp
    omega
  have hD := divSum_upper (L - 1)
  have hcardD : (smallPairsL L).card = ∑ x ∈ Finset.Icc 1 (L - 1), (L - 1) / x :=
    card_smallPairsL L
  have hlogmono : Real.log ((L - 1 : ℕ) : ℝ) ≤ Real.log (L : ℝ) := by
    refine Real.log_le_log ?_ ?_
    · exact_mod_cast (by omega : 0 < L - 1)
    · exact_mod_cast (Nat.sub_le L 1)
  have hcast : ((smallPairsL L).card : ℝ) ≤ (L : ℝ) * (1 + Real.log L) := by
    rw [hcardD]
    have hsum : ((∑ x ∈ Finset.Icc 1 (L - 1), (L - 1) / x : ℕ) : ℝ)
        = ∑ x ∈ Finset.Icc 1 (L - 1), (((L - 1) / x : ℕ) : ℝ) := by push_cast; rfl
    rw [hsum]
    refine hD.trans ?_
    have hsize : ((L - 1 : ℕ) : ℝ) ≤ (L : ℝ) := by
      exact_mod_cast (Nat.sub_le L 1)
    have hfac1 : (0 : ℝ) ≤ 1 + Real.log ((L - 1 : ℕ) : ℝ) := by
      have hlog0 : (0 : ℝ) ≤ Real.log ((L - 1 : ℕ) : ℝ) :=
        Real.log_nonneg (by exact_mod_cast (by omega : 1 ≤ L - 1))
      linarith
    refine mul_le_mul hsize ?_ hfac1 (Nat.cast_nonneg L)
    linarith [hlogmono]
  have hcast0 : (0 : ℝ) ≤ ((strip0L L).card : ℝ) := Nat.cast_nonneg _
  have : ((strip0L L).card : ℝ) ≤ ((smallPairsL L).card : ℝ) + L + L := by
    exact_mod_cast hcard0
  nlinarith

/-- One row of the second strip: at most `L/x + 2` values of `y`. -/
theorem row1_le (L p x : ℕ) (hp : 0 < p) :
    ((Finset.range L).filter (fun y => p ≤ x * y ∧ x * y < p + L)).card ≤ L / x + 2 := by
  classical
  by_cases hx : x = 0
  · subst hx
    have hempty : (Finset.range L).filter (fun y => p ≤ 0 * y ∧ 0 * y < p + L) = ∅ := by
      refine Finset.filter_false_of_mem ?_
      intro y _
      simp only [Nat.zero_mul, not_and]
      intro h
      omega
    rw [hempty]
    simp
  · have hx0 : 0 < x := Nat.pos_of_ne_zero hx
    have hsub : (Finset.range L).filter (fun y => p ≤ x * y ∧ x * y < p + L)
        ⊆ Finset.Ico (p / x) ((p + L) / x + 1) := by
      intro y hy
      simp only [Finset.mem_filter, Finset.mem_range] at hy
      obtain ⟨-, hp_le, hlt⟩ := hy
      rw [Finset.mem_Ico]
      constructor
      · have h := Nat.div_le_div_right (c := x) hp_le
        rwa [Nat.mul_div_right y hx0] at h
      · have h := Nat.div_le_div_right (c := x) (le_of_lt hlt)
        rw [Nat.mul_div_right y hx0] at h
        omega
    calc ((Finset.range L).filter (fun y => p ≤ x * y ∧ x * y < p + L)).card
        ≤ (Finset.Ico (p / x) ((p + L) / x + 1)).card := Finset.card_le_card hsub
      _ = (p + L) / x + 1 - p / x := by rw [Nat.card_Ico]
      _ ≤ L / x + 2 := by
          have hadd : (p + L) / x ≤ p / x + L / x + 1 := by
            rw [Nat.add_div hx0]
            split <;> omega
          rw [Nat.sub_le_iff_le_add']
          omega

/-- The second strip is at most `L(1 + log L) + 2L` (in ℝ). -/
theorem strip1L_card_real_le (L p : ℕ) (hp : 0 < p) :
    ((strip1L L p).card : ℝ) ≤ (L : ℝ) * (1 + Real.log L) + 2 * L := by
  classical
  have hnat : (strip1L L p).card ≤ ∑ x ∈ Finset.range L, (L / x + 2) := by
    rw [strip1L, cubeL, Finset.card_filter, Finset.sum_product]
    refine Finset.sum_le_sum (fun x _ => ?_)
    rw [Finset.sum_boole]
    exact row1_le L p x hp
  have hsumdiv : (∑ x ∈ Finset.range L, ((L / x : ℕ) : ℝ))
      ≤ (L : ℝ) * (1 + Real.log L) := by
    by_cases hL : L = 0
    · subst hL
      simp
    · have hL1 : 1 ≤ L := Nat.one_le_iff_ne_zero.mpr hL
      have hzero : (∑ x ∈ Finset.range L, ((L / x : ℕ) : ℝ))
          = ∑ x ∈ Finset.Ico 1 L, ((L / x : ℕ) : ℝ) := by
        rw [Finset.range_eq_Ico,
          Finset.sum_eq_sum_Ico_succ_bot (by omega) (fun x => ((L / x : ℕ) : ℝ))]
        simp
      rw [hzero, Finset.sum_Ico_eq_sum_range (fun x => ((L / x : ℕ) : ℝ)) 1 L]
      have hterm : ∀ k ∈ Finset.range (L - 1),
          ((L / (1 + k) : ℕ) : ℝ) ≤ (L : ℝ) * ((1 + k : ℕ) : ℝ)⁻¹ := by
        intro k _
        have h : ((L / (1 + k) : ℕ) : ℝ) ≤ (L : ℝ) / ((1 + k : ℕ) : ℝ) :=
          Nat.cast_div_le
        simpa [div_eq_mul_inv] using h
      calc (∑ k ∈ Finset.range (L - 1), ((L / (1 + k) : ℕ) : ℝ))
          ≤ ∑ k ∈ Finset.range (L - 1), (L : ℝ) * ((1 + k : ℕ) : ℝ)⁻¹ :=
            Finset.sum_le_sum hterm
        _ = (L : ℝ) * (harmonic (L - 1) : ℝ) := by
            rw [← Finset.mul_sum]
            congr 1
            have hh : (harmonic (L - 1) : ℝ)
                = ∑ k ∈ Finset.range (L - 1), ((k + 1 : ℕ) : ℝ)⁻¹ := by
              rw [harmonic]
              push_cast
              rfl
            rw [hh]
            refine Finset.sum_congr rfl (fun k _ => ?_)
            rw [Nat.add_comm]
        _ ≤ (L : ℝ) * (1 + Real.log L) := by
            rcases Nat.lt_or_ge L 2 with hlt | hge
            · have hLeq : L = 1 := by omega
              subst hLeq
              simp
            · have h := harmonic_le_one_add_log (L - 1)
              have hlogmono : Real.log ((L - 1 : ℕ) : ℝ) ≤ Real.log (L : ℝ) := by
                have hpos : (0 : ℝ) < ((L - 1 : ℕ) : ℝ) := by
                  have h' : 0 < L - 1 := Nat.sub_pos_of_lt (by omega)
                  exact_mod_cast h'
                refine Real.log_le_log hpos ?_
                exact_mod_cast (Nat.sub_le L 1)
              have hL0 : (0 : ℝ) ≤ L := Nat.cast_nonneg L
              nlinarith
  have hcast : ((strip1L L p).card : ℝ)
      ≤ (∑ x ∈ Finset.range L, ((L / x + 2 : ℕ) : ℝ)) := by
    have h := (Nat.cast_le (α := ℝ)).mpr hnat
    rw [Nat.cast_sum] at h
    simpa using h
  have hsplit : (∑ x ∈ Finset.range L, ((L / x + 2 : ℕ) : ℝ))
      = (∑ x ∈ Finset.range L, ((L / x : ℕ) : ℝ)) + 2 * L := by
    push_cast
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_range]
    ring
  rw [hsplit] at hcast
  nlinarith [hsumdiv]

/-- **The whole fibre is at most `2L(1 + log L) + 4L`** (in ℝ), when
`L² ≤ 2p`. -/
theorem fibreModL_card_real_le (L p : ℕ) (hL : 2 ≤ L) (hp : 0 < p)
    (hpL : L * L ≤ 2 * p) :
    ((fibreModL L p).card : ℝ) ≤ 2 * (L : ℝ) * (1 + Real.log L) + 4 * L := by
  classical
  have hcard : (fibreModL L p).card ≤ (strip0L L).card + (strip1L L p).card :=
    (Finset.card_le_card (fibreModL_subset L p (by omega) hp hpL)).trans
      (Finset.card_union_le _ _)
  have hcast : ((fibreModL L p).card : ℝ)
      ≤ ((strip0L L).card : ℝ) + ((strip1L L p).card : ℝ) := by
    exact_mod_cast hcard
  have h0 := strip0L_card_real_le L hL
  have h1 := strip1L_card_real_le L p hp
  nlinarith

/-! ## 3. The specialization to `L = 2^k` -/

/-- The small-product fibre is contained in the modular fibre. -/
theorem fibre_le_fibreMod (k p : ℕ) (hp : 2 ^ k ≤ p) :
    SmallProd.fibre k ≤ (fibreModL (2 ^ k) p).card := by
  classical
  have hsub : (SmallProd.cube k).filter (fun r => r.1 * r.2 < 2 ^ k)
      ⊆ fibreModL (2 ^ k) p := by
    intro r hr
    simp only [SmallProd.cube, fibreModL, cubeL, Finset.mem_filter,
      Finset.mem_product, Finset.mem_range] at hr ⊢
    exact ⟨hr.1, by rw [Nat.mod_eq_of_lt (lt_of_lt_of_le hr.2 hp)]; exact hr.2⟩
  simpa [SmallProd.fibre, fibreModL, cubeL, SmallProd.cube] using Finset.card_le_card hsub

/-- **The upper bound** at `L = 2^k`: at most `2^k·(2k·log 2 + 8)`. -/
theorem fibreMod_upper (k p : ℕ) (hk : 4 ≤ k) (hpk : 2 ^ k ≤ p)
    (hp2 : 2 ^ (2 * k) ≤ 2 * p) :
    ((fibreModL (2 ^ k) p).card : ℝ)
      ≤ (2 : ℝ) ^ k * (2 * (k : ℝ) * Real.log 2 + 8) := by
  classical
  have hL : 2 ≤ 2 ^ k := by
    calc 2 = 2 ^ 1 := by norm_num
      _ ≤ 2 ^ k := Nat.pow_le_pow_right (by norm_num) (by omega)
  have hp0 : 0 < p := lt_of_lt_of_le (by positivity : 0 < 2 ^ k) hpk
  have hpL : 2 ^ k * 2 ^ k ≤ 2 * p := by
    have hsq : 2 ^ k * 2 ^ k = 2 ^ (2 * k) := by
      rw [← pow_add]
      congr 1
      omega
    rwa [hsq]
  have h := fibreModL_card_real_le (2 ^ k) p hL hp0 hpL
  have hpowcast : ((2 ^ k : ℕ) : ℝ) = (2 : ℝ) ^ k := by
    push_cast
    ring
  rw [hpowcast] at h
  have hlog : Real.log ((2 : ℝ) ^ k) = (k : ℝ) * Real.log 2 := Real.log_pow 2 k
  rw [hlog] at h
  have hP : (0 : ℝ) ≤ (2 : ℝ) ^ k := by positivity
  nlinarith [h, hP]

/-- **The excess is `Θ(log k)` on this family.**  With `SmallProd.fibre_lower`,
the ratio of the fibre to the strip target `2^k` lies between
`(k−1)·log 2/4` and `2k·log 2 + 8`. -/
theorem excess_two_sided (k p : ℕ) (hk : 4 ≤ k) (hpk : 2 ^ k ≤ p)
    (hp2 : 2 ^ (2 * k) ≤ 2 * p) :
    (2 : ℝ) ^ k * (((k : ℝ) - 1) * Real.log 2 / 4)
        ≤ ((fibreModL (2 ^ k) p).card : ℝ)
      ∧ ((fibreModL (2 ^ k) p).card : ℝ)
        ≤ (2 : ℝ) ^ k * (2 * (k : ℝ) * Real.log 2 + 8) := by
  constructor
  · have hlow := SmallProd.fibre_lower k hk
    have hle := fibre_le_fibreMod k p hpk
    have hcast : (SmallProd.fibre k : ℝ) ≤ ((fibreModL (2 ^ k) p).card : ℝ) := by
      exact_mod_cast hle
    nlinarith [hlow, hcast]
  · exact fibreMod_upper k p hk hpk hp2

/-! ## Toys -/

/-- `L = 16`, `p = 211`: the small products give 76 points and the strip
`211 ≤ xy < 227` adds `15·15 = 225`, so the fibre has 77. -/
theorem toy_card : (fibreModL 16 211).card = 77 := by decide

/-- The two-sided bound at `k = 4`, `p = 211`. -/
theorem toy_two_sided :
    (2 : ℝ) ^ 4 * (((4 : ℝ) - 1) * Real.log 2 / 4)
        ≤ ((fibreModL 16 211).card : ℝ)
      ∧ ((fibreModL 16 211).card : ℝ)
        ≤ (2 : ℝ) ^ 4 * (2 * (4 : ℝ) * Real.log 2 + 8) :=
  excess_two_sided 4 211 (by norm_num) (by norm_num) (by norm_num)

end SmallProdUpper
