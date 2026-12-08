/-
  RectangleOneSided.lean — the rectangle bound from ONE good row and good
  columns, and its row-exception form.

  RectangleFibre.rectangle_bound needs the fibre bound on every row of a
  rectangle.  Its proof does not: it picks one `s ∈ S` (to bound `T` by
  `|completes s|`) and one `t ∈ T` (to bound `S` by `|completesLeft t|`).
  This file states that one-sided form and the case the four-row family of
  `research/fibre_bilinear_20261206/` needs: at most `R` rows exceed the
  good fibre bound `E₁`, every row is at most `F`, and every column is at
  most `E₂`; then the rectangle has at most `max (R * F) (E₁ * E₂)`
  points — with no loss term in `E₁ * E₂`.

  Proved here:

    * `completes_card_le` — a row completes at most `card β` elements (the
      trivial `F`; in the chain `F = 2 ^ d`).
    * `rectangle_bound_one_sided` — `(∃ s ∈ S, |completes s| ≤ E₁)` and
      `(∀ t ∈ T, |completesLeft t| ≤ E₂)` give `|S| * |T| ≤ E₁ * E₂`
      (the symmetric form `rectangle_bound_all_rows_one_column` likewise).
    * `rectangle_bound_of_row_exceptions` — with an exception set `D ⊇`
      the rows whose fibre exceeds `E₁`, `|D| ≤ R`, all rows below `F`:
      `|S| * |T| ≤ max (R * F) (E₁ * E₂)`.
    * `regime_le` — the arithmetic of README section 4: `d = b / 2 + l`,
      `b + l ≤ m`, `d ≤ 2 * b - m` imply `l ≤ (b + 1) / 4`.
    * `full_fibre_le_budget` — `l ≤ b / 4` puts a full fibre `2 ^ (b/2 + l)`
      inside `2 ^ (b/2 + b\4)`, the lossless budget of the chain.
    * `toy_*` — on `Fin 4` with `rel s t ↔ t = 0 ∨ s = t`: the rectangle
      `univ × {0}` has 4 points; the one-sided bound with `E₁ = 1`,
      `E₂ = 4` is attained, and `rectangle_bound` with `E = 1` does not
      apply (row `0` completes 4 elements): the one-sided hypothesis is
      strictly weaker and exact here.

  What this does not show: that a given rectangle has a good row.  That is
  the dispatch content (README section 21) and stays a hypothesis.

  Audit: see rectangle_one_sided_audit.log (standard axioms, no sorryAx).
-/

import RectangleFibre

open Classical

namespace RectangleOneSided

open RectangleFibre

section TrivialRow

variable {α β : Type*} [Fintype β]

/-- The trivial row bound: a row completes at most `card β` elements. -/
theorem completes_card_le (rel : α → β → Prop) (s : α) :
    (completes rel s).card ≤ Fintype.card β := by
  have h : (completes rel s).card ≤ (Finset.univ : Finset β).card :=
    Finset.card_le_card (Finset.filter_subset _ _)
  simpa using h

end TrivialRow

section TrivialCol

variable {α β : Type*} [Fintype α]

/-- The symmetric trivial bound: a column is completed by at most `card α`
elements. -/
theorem completesLeft_card_le (rel : α → β → Prop) (t : β) :
    (completesLeft rel t).card ≤ Fintype.card α := by
  have h : (completesLeft rel t).card ≤ (Finset.univ : Finset α).card :=
    Finset.card_le_card (Finset.filter_subset _ _)
  simpa using h

end TrivialCol

section Main

variable {α β : Type*} [Fintype α] [Fintype β]

/-- **One good row and all good columns.** If some `s₀ ∈ S` completes at most
`E₁` elements and every `t ∈ T` is completed by at most `E₂` elements, then
`S × T` has at most `E₁ * E₂` points. -/
theorem rectangle_bound_one_sided (rel : α → β → Prop) (S : Finset α) (T : Finset β)
    (E₁ E₂ : ℕ) (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hrow : ∃ s ∈ S, (completes rel s).card ≤ E₁)
    (hcol : ∀ t ∈ T, (completesLeft rel t).card ≤ E₂) :
    S.card * T.card ≤ E₁ * E₂ := by
  rcases Finset.eq_empty_or_nonempty T with hT | hT
  · rw [hT, Finset.card_empty]; simp
  · obtain ⟨s₀, hs₀, hs₀le⟩ := hrow
    obtain ⟨t₀, ht₀⟩ := hT
    have hTle : T.card ≤ E₁ := by
      have hsub : T ⊆ completes rel s₀ := by
        intro t ht
        simp only [completes, Finset.mem_filter, Finset.mem_univ, true_and]
        exact hrect s₀ hs₀ t ht
      exact le_trans (Finset.card_le_card hsub) hs₀le
    have hSle : S.card ≤ E₂ := by
      have hsub : S ⊆ completesLeft rel t₀ := by
        intro s hs
        simp only [completesLeft, Finset.mem_filter, Finset.mem_univ, true_and]
        exact hrect s hs t₀ ht₀
      exact le_trans (Finset.card_le_card hsub) (hcol t₀ ht₀)
    calc S.card * T.card ≤ E₂ * E₁ := Nat.mul_le_mul hSle hTle
      _ = E₁ * E₂ := Nat.mul_comm E₂ E₁

/-- The symmetric form: all rows good and one good column. -/
theorem rectangle_bound_all_rows_one_column (rel : α → β → Prop) (S : Finset α) (T : Finset β)
    (E₁ E₂ : ℕ) (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hrow : ∀ s ∈ S, (completes rel s).card ≤ E₁)
    (hcol : ∃ t ∈ T, (completesLeft rel t).card ≤ E₂) :
    S.card * T.card ≤ E₁ * E₂ := by
  rcases Finset.eq_empty_or_nonempty S with hS | hS
  · rw [hS, Finset.card_empty]; simp
  · obtain ⟨t₀, ht₀, ht₀le⟩ := hcol
    obtain ⟨s₀, hs₀⟩ := hS
    have hTle : T.card ≤ E₁ := by
      have hsub : T ⊆ completes rel s₀ := by
        intro t ht
        simp only [completes, Finset.mem_filter, Finset.mem_univ, true_and]
        exact hrect s₀ hs₀ t ht
      exact le_trans (Finset.card_le_card hsub) (hrow s₀ hs₀)
    have hSle : S.card ≤ E₂ := by
      have hsub : S ⊆ completesLeft rel t₀ := by
        intro s hs
        simp only [completesLeft, Finset.mem_filter, Finset.mem_univ, true_and]
        exact hrect s hs t₀ ht₀
      exact le_trans (Finset.card_le_card hsub) ht₀le
    calc S.card * T.card ≤ E₂ * E₁ := Nat.mul_le_mul hSle hTle
      _ = E₁ * E₂ := Nat.mul_comm E₂ E₁

/-- **Row exceptions, one-sided columns.** At most `R` rows exceed the good
bound `E₁` (the set `D` contains them), every row is at most `F`, and every
column is at most `E₂`: the rectangle has at most `max (R * F) (E₁ * E₂)`
points.  No loss term enters the second product: the chain needs only ONE
good row per rectangle. -/
theorem rectangle_bound_of_row_exceptions (rel : α → β → Prop) (S : Finset α) (T : Finset β)
    (D : Finset α) (R E₁ E₂ F : ℕ) (hR : D.card ≤ R)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hrow : ∀ s ∈ S, s ∉ D → (completes rel s).card ≤ E₁)
    (hall : ∀ s ∈ S, (completes rel s).card ≤ F)
    (hcol : ∀ t ∈ T, (completesLeft rel t).card ≤ E₂) :
    S.card * T.card ≤ max (R * F) (E₁ * E₂) := by
  by_cases hgood : ∃ s ∈ S, s ∉ D
  · obtain ⟨s₀, hs₀, hs₀D⟩ := hgood
    have hle : S.card * T.card ≤ E₁ * E₂ :=
      rectangle_bound_one_sided rel S T E₁ E₂ hrect ⟨s₀, hs₀, hrow s₀ hs₀ hs₀D⟩ hcol
    exact le_trans hle (le_max_right _ _)
  · -- every row of `S` lies in `D`
    have hSsub : S ⊆ D := by
      intro s hs
      by_contra hsD
      exact hgood ⟨s, hs, hsD⟩
    have hSle : S.card ≤ R := le_trans (Finset.card_le_card hSsub) hR
    rcases Finset.eq_empty_or_nonempty S with hS | hS
    · rw [hS, Finset.card_empty]; simp
    · obtain ⟨s₀, hs₀⟩ := hS
      have hTle : T.card ≤ F := by
        have hsub : T ⊆ completes rel s₀ := by
          intro t ht
          simp only [completes, Finset.mem_filter, Finset.mem_univ, true_and]
          exact hrect s₀ hs₀ t ht
        exact le_trans (Finset.card_le_card hsub) (hall s₀ hs₀)
      exact le_trans (Nat.mul_le_mul hSle hTle) (le_max_left _ _)

/-- **The arithmetic of the carry-free regime** (README section 4): a cube
with `d = b / 2 + l`, lowest free positions with `b + l ≤ m` and
`d ≤ 2 * b - m` has `l ≤ (b + 1) / 4`. -/
theorem regime_le {b l m d : ℕ} (hm : b + l ≤ m) (hd : d = b / 2 + l) (hdm : d ≤ 2 * b - m) :
    l ≤ (b + 1) / 4 := by
  omega

/-- **A full fibre is inside the budget** when `l ≤ b / 4`: `2 ^ (b/2 + l)`
is at most `2 ^ (b/2 + b/4)`, the bound the lossless chain allows. -/
theorem full_fibre_le_budget {b l : ℕ} (h : l ≤ b / 4) :
    2 ^ (b / 2 + l) ≤ 2 ^ (b / 2 + b / 4) :=
  Nat.pow_le_pow_right (by norm_num) (by omega)

end Main

section Toy

/-- A relation on `Fin 4`: row `0` completes everything, the other rows only
themselves (`rel s t ↔ t = 0 ∨ s = t`). -/
def toyRel (s t : Fin 4) : Prop := t = 0 ∨ s = t

instance : DecidableRel toyRel := fun s t => by
  unfold toyRel; infer_instance

/-- Row `0` completes exactly `{0}`. -/
theorem toy_row_zero : completes toyRel (0 : Fin 4) = {0} := by
  ext t
  simp [completes, toyRel, eq_comm]

/-- Row `1` completes `{0, 1}`. -/
theorem toy_row_one : completes toyRel (1 : Fin 4) = {0, 1} := by
  ext t
  simp [completes, toyRel, eq_comm]

/-- The rectangle `univ × {0}` has four points. -/
theorem toy_card : (Finset.univ : Finset (Fin 4)).card * ({0} : Finset (Fin 4)).card = 4 := by
  decide

/-- The one-sided bound is attained with `E₁ = 1` (row `0` completes only
`{0}`) and `E₂ = 4` (column `0` is completed by all four): `4 ≤ 1 * 4`. -/
theorem toy_one_sided :
    (Finset.univ : Finset (Fin 4)).card * ({0} : Finset (Fin 4)).card ≤ 1 * 4 :=
  rectangle_bound_one_sided toyRel Finset.univ {0} 1 4
    (by intro s _ t ht; rw [Finset.mem_singleton] at ht; exact Or.inl ht)
    ⟨0, Finset.mem_univ 0, by rw [toy_row_zero]; simp⟩
    (by intro t _; simpa using completesLeft_card_le toyRel t)

/-- The one-sided bound is also sharp here: a column bound `E₂ = 2` would give
`4 ≤ 1 * 2` and fails. -/
theorem toy_sharp :
    ¬ ((Finset.univ : Finset (Fin 4)).card * ({0} : Finset (Fin 4)).card ≤ 1 * 2) := by
  decide

/-- `rectangle_bound` with the same `E = 1` does not apply: row `1` completes
two elements, so the all-rows hypothesis fails.  The one-sided hypothesis is
strictly weaker. -/
theorem toy_all_rows_fails : ¬ ∀ s ∈ (Finset.univ : Finset (Fin 4)),
    (completes toyRel s).card ≤ 1 := by
  intro h
  have h1 := h 1 (Finset.mem_univ 1)
  rw [toy_row_one] at h1
  simp at h1

end Toy

end RectangleOneSided
