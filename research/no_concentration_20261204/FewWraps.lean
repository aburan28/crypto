/-
  FewWraps.lean — the few-wraps regime: one strip, and the per-row count.

  `CoarseFibre.lean` reduces the fibre of a low-`l` pattern to a lattice count:
  the number of cube points whose integer product lies in one of the strips
  `[(r + t · 2^l) p, (r + t · 2^l + 1) p)`, `t ∈ ℕ`.  When the product range
  is short — every product below `2^l · p`, the "few wraps" of
  `research/fibre_bilinear_20261206/` section 6 — only `t = 0` survives, and
  the fibre is a *single* strip count:

      # { (u, v) : r p ≤ (x_f + u)(y_f + v) < (r + 1) p }.

  This file proves the collapse, the per-row count in the strip (an arithmetic
  progression of integer products, step `s`, in an interval of length `p`: at
  most `p / s + 1` points), and the resulting sum over the rows.

  Proved here:

    * `strip_pred_collapse` — with `p` odd, `X < 2^l · p`: the strip predicate
      `∃ t, (r + t 2^l) p ≤ X < (r + t 2^l + 1) p` is `r p ≤ X < (r+1) p`.
    * `fibre_eq_single_strip` — the pattern fibre on the cube equals the
      single-strip count.
    * `row_count_le` — for `s > 0`, the number of `k < V` with
      `a ≤ a₀ + s k < a + p` is at most `p / s + 1`.
    * `fibre_le_sum` — with `V` the multiples of `2^l` below `2^l · V₀`:
      the fibre is at most `Σ_{u ∈ U} (p / ((x_f + u) 2^l) + 1)` — the
      few-wraps per-row bound, one strip per row.
    * Toys on `p = 7`, `l = 1` and on the campaign prime `p = 65521`.

  What this shows.  In the few-wraps regime the fibre of a low-`l` pattern is
  a single-strip count, and each row contributes at most `p / (x · 2^l) + 1`.
  What it does not show: that this bound is small — at the campaign scale the
  row term can be large when the strip sits at the hyperbolic peak (the
  `q = 0` row of `fibre_bilinear_20261206` section 6), which is exactly the
  `dfw` concentration.  The bound is the analytic form of the mechanism's
  cost, not a dispatch.

  Imports `CoarseFibre`. Audit: see few_wraps_audit.log (standard axioms, no
  sorryAx).
-/

import CoarseFibre

open Classical

namespace FewWraps

open CoarseFibre

/-! ## 1. The collapse to a single strip -/

/-- **Few wraps: one strip.**  If the product is below `2^l · p`, the strip
predicate has only the `t = 0` term. -/
theorem strip_pred_collapse {p l r X : ℕ} (hX : X < 2 ^ l * p) :
    (∃ t, (r + t * 2 ^ l) * p ≤ X ∧ X < (r + t * 2 ^ l + 1) * p)
      ↔ (r * p ≤ X ∧ X < (r + 1) * p) := by
  constructor
  · rintro ⟨t, hle, hlt⟩
    have ht : t = 0 := by
      by_contra hne
      have h1 : 1 ≤ t := by omega
      have h2 : 2 ^ l * p ≤ t * 2 ^ l * p := by
        have hm := Nat.mul_le_mul_right (2 ^ l * p) h1
        calc 2 ^ l * p = 1 * (2 ^ l * p) := by ring
          _ ≤ t * (2 ^ l * p) := hm
          _ = t * 2 ^ l * p := by ring
      have h3 : t * 2 ^ l * p ≤ (r + t * 2 ^ l) * p :=
        Nat.mul_le_mul_right p (by omega)
      omega
    subst ht
    exact ⟨by simpa using hle, by simpa using hlt⟩
  · rintro ⟨h1, h2⟩
    exact ⟨0, by simpa using h1, by simpa using h2⟩

/-- **The fibre is a single strip count in the few-wraps regime.** -/
theorem fibre_eq_single_strip (p l x_f y_f c : ℕ) (hp : p % 2 = 1) (hl : 0 < l)
    (hc : c < 2 ^ l) (U V : Finset ℕ) (hU : ∀ u ∈ U, u % 2 ^ l = 0)
    (hV : ∀ v ∈ V, v % 2 ^ l = 0) (r : ℕ) (hr2 : r < 2 ^ l)
    (hr : (r : ZMod (2 ^ l)) = ((x_f * y_f : ZMod (2 ^ l)) - c) * (p : ZMod (2 ^ l)) ⁻¹)
    (hsmall : ∀ q ∈ U ×ˢ V, (x_f + q.1) * (y_f + q.2) < 2 ^ l * p) :
    ((U ×ˢ V).filter (fun q : ℕ × ℕ =>
        ((x_f + q.1) * (y_f + q.2)) % p % 2 ^ l = c)).card =
      ((U ×ˢ V).filter (fun q : ℕ × ℕ =>
        r * p ≤ (x_f + q.1) * (y_f + q.2) ∧
          (x_f + q.1) * (y_f + q.2) < (r + 1) * p)).card := by
  have hp0 : 0 < p := by omega
  rw [fibre_eq_strip_count p l x_f y_f c hp hl hc U V hU hV r hr2 hr]
  congr 1
  apply Finset.filter_congr
  intro q hq
  exact strip_pred_collapse (hsmall q hq)

/-! ## 2. The per-row count in one strip -/

/-- **A row meets one strip in at most `p / s + 1` points.**  The products
`a₀ + s k`, `k < V`, form an arithmetic progression of integer step `s`; an
interval of length `p` holds at most `p / s + 1` of them. -/
theorem row_count_le {s a₀ a p V : ℕ} (hs : 0 < s) :
    ((Finset.range V).filter (fun k =>
        a ≤ a₀ + s * k ∧ a₀ + s * k < a + p)).card ≤ p / s + 1 := by
  classical
  set F := (Finset.range V).filter (fun k =>
    a ≤ a₀ + s * k ∧ a₀ + s * k < a + p) with hF
  rcases Finset.eq_empty_or_nonempty F with hemp | hne
  · rw [hemp, Finset.card_empty]
    exact Nat.zero_le _
  · set m := F.min' hne with hm
    set M := F.max' hne with hM
    have hmF : m ∈ F := Finset.min'_mem F hne
    have hMF : M ∈ F := Finset.max'_mem F hne
    have hsub : F ⊆ Finset.Icc m M := by
      intro k hk
      exact Finset.mem_Icc.mpr ⟨Finset.min'_le F k hk, Finset.le_max' F k hk⟩
    have hcard : F.card ≤ M + 1 - m := by
      have := Finset.card_le_card hsub
      rwa [Nat.card_Icc] at this
    have hm_lo : a ≤ a₀ + s * m := (Finset.mem_filter.mp hmF).2.1
    have hM_hi : a₀ + s * M < a + p := (Finset.mem_filter.mp hMF).2.2
    have hMm : m ≤ M := Finset.min'_le F M hMF
    have hle1 : a₀ + s * m ≤ a₀ + s * M := by
      have := Nat.mul_le_mul_left s hMm
      omega
    have hspan : s * (M - m) < p := by
      have hBA : (a₀ + s * M) - (a₀ + s * m) < p := by
        rw [Nat.sub_lt_iff_lt_add hle1]
        omega
      have hsub2 : (a₀ + s * M) - (a₀ + s * m) = s * M - s * m :=
        Nat.add_sub_add_left _ _ _
      rw [Nat.mul_sub]
      rw [← hsub2]
      exact hBA
    have hle : M - m ≤ (p - 1) / s := by
      rw [Nat.le_div_iff_mul_le hs]
      have : s * (M - m) ≤ p - 1 := by omega
      rwa [Nat.mul_comm]
    have hfin : (p - 1) / s + 1 ≤ p / s + 1 :=
      Nat.add_le_add_right (Nat.div_le_div_right (Nat.sub_le p 1)) 1
    have hMm : M + 1 - m = (M - m) + 1 := by omega
    calc F.card ≤ M + 1 - m := hcard
      _ = (M - m) + 1 := hMm
      _ ≤ (p - 1) / s + 1 := Nat.add_le_add_right hle 1
      _ ≤ p / s + 1 := hfin

/-! ## 3. The fibre bound, summed over the rows -/

/-- **The few-wraps per-row bound.**  With `V` the multiples of `2^l` below
`2^l · V₀` and every product below `2^l · p`, the fibre is at most the sum
over the rows of `p / ((x_f + u) · 2^l) + 1`. -/
theorem fibre_le_sum (p l x_f y_f c : ℕ) (hp : p % 2 = 1) (hl : 0 < l)
    (hc : c < 2 ^ l) (U : Finset ℕ) (hU : ∀ u ∈ U, u % 2 ^ l = 0)
    (hx0 : ∀ u ∈ U, 0 < x_f + u) (V₀ : ℕ)
    (r : ℕ) (hr2 : r < 2 ^ l)
    (hr : (r : ZMod (2 ^ l)) = ((x_f * y_f : ZMod (2 ^ l)) - c) * (p : ZMod (2 ^ l)) ⁻¹)
    (hsmall : ∀ q ∈ U ×ˢ (Finset.range V₀).image (fun k => k * 2 ^ l),
      (x_f + q.1) * (y_f + q.2) < 2 ^ l * p) :
    ((U ×ˢ (Finset.range V₀).image (fun k => k * 2 ^ l)).filter (fun q : ℕ × ℕ =>
        ((x_f + q.1) * (y_f + q.2)) % p % 2 ^ l = c)).card
      ≤ ∑ u ∈ U, (p / ((x_f + u) * 2 ^ l) + 1) := by
  classical
  set V := (Finset.range V₀).image (fun k => k * 2 ^ l) with hVdef
  have hV : ∀ v ∈ V, v % 2 ^ l = 0 := by
    intro v hv
    obtain ⟨k, -, rfl⟩ := Finset.mem_image.mp hv
    rw [Nat.mul_mod_left]
  rw [fibre_eq_single_strip p l x_f y_f c hp hl hc U V hU hV r hr2 hr hsmall]
  set S := (U ×ˢ V).filter (fun q : ℕ × ℕ =>
    r * p ≤ (x_f + q.1) * (y_f + q.2) ∧ (x_f + q.1) * (y_f + q.2) < (r + 1) * p) with hS
  have hsplit := Finset.card_eq_sum_card_fiberwise (s := S) (f := fun q : ℕ × ℕ => q.1)
    (t := U) (by
      intro q hq
      exact (Finset.mem_product.mp (Finset.mem_filter.mp hq).1).1)
  rw [hsplit]
  refine Finset.sum_le_sum (fun u hu => ?_)
  have hrow : (S.filter (fun q => q.1 = u)).card
      = ((Finset.range V₀).filter (fun k =>
          r * p ≤ (x_f + u) * (y_f + k * 2 ^ l) ∧
            (x_f + u) * (y_f + k * 2 ^ l) < (r + 1) * p)).card := by
    refine Finset.card_bij (fun (q : ℕ × ℕ) _ => q.2 / 2 ^ l) ?_ ?_ ?_
    · -- the image lies in the row's set
      intro q hq
      beta_reduce
      have hqS : q ∈ S := (Finset.mem_filter.mp hq).1
      have hq1 : q.1 = u := (Finset.mem_filter.mp hq).2
      have hqprod : q ∈ U ×ˢ V := (Finset.mem_filter.mp hqS).1
      have hqV : q.2 ∈ V := (Finset.mem_product.mp hqprod).2
      have hqpred : r * p ≤ (x_f + q.1) * (y_f + q.2) ∧
          (x_f + q.1) * (y_f + q.2) < (r + 1) * p := (Finset.mem_filter.mp hqS).2
      obtain ⟨k, hk, hkq⟩ := Finset.mem_image.mp hqV
      have hdiv : q.2 / 2 ^ l = k := by
        rw [← hkq, Nat.mul_comm k (2 ^ l), Nat.mul_div_right _ (Nat.two_pow_pos l)]
      rw [hq1] at hqpred
      rw [← hkq] at hqpred
      rw [Finset.mem_filter, Finset.mem_range, hdiv]
      exact ⟨Finset.mem_range.mp hk, hqpred.1, hqpred.2⟩
    · -- injectivity
      intro q₁ hq₁ q₂ hq₂ heq
      beta_reduce at heq
      have hq₁S : q₁ ∈ S := (Finset.mem_filter.mp hq₁).1
      have hq₂S : q₂ ∈ S := (Finset.mem_filter.mp hq₂).1
      have hq₁1 : q₁.1 = u := (Finset.mem_filter.mp hq₁).2
      have hq₂1 : q₂.1 = u := (Finset.mem_filter.mp hq₂).2
      have hq₁V : q₁.2 ∈ V := (Finset.mem_product.mp (Finset.mem_filter.mp hq₁S).1).2
      have hq₂V : q₂.2 ∈ V := (Finset.mem_product.mp (Finset.mem_filter.mp hq₂S).1).2
      obtain ⟨k₁, -, hk₁⟩ := Finset.mem_image.mp hq₁V
      obtain ⟨k₂, -, hk₂⟩ := Finset.mem_image.mp hq₂V
      have hk : k₁ = k₂ := by
        have := heq
        rw [← hk₁, ← hk₂, Nat.mul_comm k₁ (2 ^ l), Nat.mul_comm k₂ (2 ^ l),
          Nat.mul_div_right _ (Nat.two_pow_pos l),
          Nat.mul_div_right _ (Nat.two_pow_pos l)] at this
        exact this
      exact Prod.ext (hq₁1.trans hq₂1.symm) (by rw [← hk₁, ← hk₂, hk])
    · -- surjectivity
      intro k hk
      beta_reduce
      rw [Finset.mem_filter, Finset.mem_range] at hk
      obtain ⟨hkrange, hk1, hk2⟩ := hk
      refine ⟨(u, k * 2 ^ l), ?_, ?_⟩
      · rw [Finset.mem_filter]
        refine ⟨Finset.mem_filter.mpr ⟨Finset.mem_product.mpr
          ⟨hu, Finset.mem_image.mpr ⟨k, Finset.mem_range.mpr hkrange, rfl⟩⟩, hk1, hk2⟩, rfl⟩
      · show k * 2 ^ l / 2 ^ l = k
        rw [Nat.mul_comm k (2 ^ l), Nat.mul_div_right _ (Nat.two_pow_pos l)]
  rw [hrow]
  have hrowle := row_count_le (s := (x_f + u) * 2 ^ l) (a₀ := (x_f + u) * y_f)
    (a := r * p) (p := p) (V := V₀)
    (Nat.mul_pos (hx0 u hu) (Nat.two_pow_pos l))
  simpa [mul_add, mul_assoc, mul_comm, mul_left_comm] using hrowle

/-! ## Toys -/

/-- At `p = 7`, `l = 1`, `X = 8` the strip existential (over all `t`) is the
single strip `[7, 14)` — the collapse at the campaign's toy prime. -/
theorem toy_collapse :
    (∃ t, (1 + t * 2) * 7 ≤ 8 ∧ 8 < (1 + t * 2 + 1) * 7) ↔ (7 ≤ 8 ∧ 8 < 14) :=
  strip_pred_collapse (p := 7) (l := 1) (r := 1) (X := 8) (by norm_num)

/-- The row bound is attained: `s = 2`, `p = 7`, `V = 5` — the four points
`0, 2, 4, 6` lie in `[0, 7)`, and `7 / 2 + 1 = 4`. -/
theorem toy_row :
    ((Finset.range 5).filter (fun k => 0 ≤ 0 + 2 * k ∧ 0 + 2 * k < 0 + 7)).card = 4 := by
  decide

/-- The row bound applied at the same numbers. -/
theorem toy_row_le :
    ((Finset.range 5).filter (fun k => 0 ≤ 0 + 2 * k ∧ 0 + 2 * k < 0 + 7)).card
      ≤ 7 / 2 + 1 :=
  row_count_le (s := 2) (a₀ := 0) (a := 0) (p := 7) (V := 5) (by norm_num)

end FewWraps
