/-
  RectangleExcept.lean — the rectangle bound with a few exceptional rows
  and columns.

  RectangleFibre.rectangle_bound bounds a rectangle `S × T` inside a
  relation by `E * E` when EVERY row of `S` is completed by at most `E`
  elements and every column of `T` completes at most `E` elements. In the
  door-4 chain the rows whose cube is degenerate fail the first hypothesis:
  for the row with `x = 2^j` (the D3 family) the completing set has
  `2 ^ (d − m)` elements, `m` the number of pattern positions on free bits
  (D3Counting.d3_count), which exceeds `E` when `m` is small.

  What keeps the bound is that such rows are few. In the split of the README,
  section 2, a row is an assignment to the `2b − d` input bits `I_A`. A row
  fixes an operand only when all `b` of its bits are in `I_A` (`d ≤ b`), and
  the rows with that operand equal to one value are then `2 ^ (b − d)`: its
  other input bits. So the rows with an operand in `D₀ = {0} ∪ {±2^j}` (the
  zero rows of D1, the rows of D3) number at most `|D₀| * 2 ^ (b − d)`,
  which is `(2b + 1) * 2 ^ (b − d)`; a row completes at most the `2 ^ d`
  assignments to `I_B`. The same holds for columns, and only when `d = b`
  can both sides fix an operand.

  Proved here, for an abstract relation:

    * `rectangle_bound_of_fibres_with_exceptions` — for `S × T` in the
      relation, at most `R` exceptional rows and `R'` exceptional columns,
      fibre bounds `E₁` on the other rows and `E₂` on the other columns, a
      bound `F` on the completing set of every row and `F'` on that of
      every column:

          |S| · |T| ≤ max (R * F) (max (R' * F') ((R + E₂) * E₁)).

      If some row is not exceptional, all of `T` lies in its completing
      set; if then some column is not exceptional, every row completes it
      or is exceptional; if every column is exceptional, `T` is small and
      one column bounds `S`. If every row is exceptional, `S` is small and
      one row bounds `T`.
    * `rectangle_bound_of_fibres_with_row_exceptions` — no exceptional
      column: `|S| · |T| ≤ max (R * F) ((R + E₂) * E₁)`.
    * `rectangle_bound_of_fibres_with_exceptions'` — the chain's shape:
      `R * F ≤ (2b + 1) * 2 ^ b`, `R' * F' ≤ (2b + 1) * 2 ^ b`,
      `E * E ≤ 2 ^ (b + 2ε)` and `E ≤ F` give
      `|S| · |T| ≤ (2b + 2) * 2 ^ (b + 2ε)`.

  What this shows and what it does not. Rectangles through D1 and D3 rows
  and columns cost a factor `2b + 2` on top of the fibre bounds (the
  anti-concentration form (star)) for the other rows and columns. It does
  not touch D2 and D4, which are not few-row families. Not formalised here:
  the counts `R`, `R'` and the bounds `F`, `F'` in the model of MpModel.lean,
  and the composition with the cover. The fibre bounds are hScale. In the
  chain `E ≤ F` is `b / 2 + ε ≤ d`.

  The toy instantiations at the end of the file apply the process rule of
  README section 14 to this file: the hypotheses of each theorem hold on a
  relation on `Fin 3`, and the bound of the row-exceptions lemma is attained
  there.

  Self-contained after RectangleFibre.lean. Audit:
  rectangle_except_audit.log (standard axioms, no sorryAx).
-/

import RectangleFibre

open Classical

namespace RectangleExcept

open RectangleFibre

variable {α β : Type*} [Fintype α] [Fintype β]

/-- `T` lies in the completing set of every row of `S`, and `S` in the
completing set of every column of `T`. -/
lemma sides_subset (rel : α → β → Prop) (S : Finset α) (T : Finset β)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t) :
    (∀ s ∈ S, T ⊆ completes rel s) ∧ (∀ t ∈ T, S ⊆ completesLeft rel t) := by
  refine ⟨fun s hs => ?_, fun t ht => ?_⟩
  · intro t ht
    simp only [completes, Finset.mem_filter, Finset.mem_univ, true_and]
    exact hrect s hs t ht
  · intro s hs
    simp only [completesLeft, Finset.mem_filter, Finset.mem_univ, true_and]
    exact hrect s hs t ht

/-- **The rectangle bound with a few exceptional rows and columns.** The
rows in `D` and the columns in `D'` are exempt from the fibre bounds `E₁`
and `E₂`; every row's completing set is bounded by `F`, every column's by
`F'`. -/
theorem rectangle_bound_of_fibres_with_exceptions (rel : α → β → Prop) (S : Finset α)
    (T : Finset β) (D : Finset α) (D' : Finset β) (R R' E₁ E₂ F F' : ℕ)
    (hR : D.card ≤ R) (hR' : D'.card ≤ R')
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hA : ∀ s ∈ S, s ∉ D → (completes rel s).card ≤ E₁)
    (hB : ∀ t ∈ T, t ∉ D' → (completesLeft rel t).card ≤ E₂)
    (hF : ∀ s ∈ S, (completes rel s).card ≤ F)
    (hF' : ∀ t ∈ T, (completesLeft rel t).card ≤ F') :
    S.card * T.card ≤ max (R * F) (max (R' * F') ((R + E₂) * E₁)) := by
  rcases Finset.eq_empty_or_nonempty S with hS | hS
  · rw [hS, Finset.card_empty]; simp
  rcases Finset.eq_empty_or_nonempty T with hT | hT
  · rw [hT, Finset.card_empty]; simp
  obtain ⟨hTS, hST⟩ := sides_subset rel S T hrect
  by_cases hg : ∃ s ∈ S, s ∉ D
  · -- a non-exceptional row bounds all of T
    obtain ⟨s₁, hs₁, hs₁D⟩ := hg
    have h1 : T.card ≤ E₁ :=
      le_trans (Finset.card_le_card (hTS s₁ hs₁)) (hA s₁ hs₁ hs₁D)
    by_cases hg' : ∃ t ∈ T, t ∉ D'
    · -- a non-exceptional column bounds S together with D
      obtain ⟨t₁, ht₁, ht₁D⟩ := hg'
      have hsub : S ⊆ D ∪ completesLeft rel t₁ := by
        intro s hs
        by_cases hsD : s ∈ D
        · exact Finset.mem_union_left _ hsD
        · exact Finset.mem_union_right _ (hST t₁ ht₁ hs)
      have h2 : S.card ≤ R + E₂ :=
        le_trans (Finset.card_le_card hsub)
          (le_trans (Finset.card_union_le _ _) (by
            have := hR
            have := hB t₁ ht₁ ht₁D
            omega))
      exact le_trans (Nat.mul_le_mul h2 h1) (le_max_of_le_right (le_max_right _ _))
    · -- every column is exceptional: T is small, and one column bounds S
      have hsub : T ⊆ D' := by
        intro t ht
        by_contra htD'
        apply hg'
        exact ⟨t, ht, htD'⟩
      obtain ⟨t₀, ht₀⟩ := hT
      have hS' : S.card ≤ F' :=
        le_trans (Finset.card_le_card (hST t₀ ht₀)) (hF' t₀ ht₀)
      have hT' : T.card ≤ R' := le_trans (Finset.card_le_card hsub) hR'
      exact le_trans (Nat.mul_le_mul hS' hT')
        (le_trans (le_of_eq (Nat.mul_comm (F') (R'))) (le_max_of_le_right (le_max_left _ _)))
  · -- every row is exceptional: S is small, and one row bounds T by F
    have hsub : S ⊆ D := by
      intro s hs
      by_contra hsD
      apply hg
      exact ⟨s, hs, hsD⟩
    obtain ⟨s₀, hs₀⟩ := hS
    exact le_trans
      (Nat.mul_le_mul (le_trans (Finset.card_le_card hsub) hR)
        (le_trans (Finset.card_le_card (hTS s₀ hs₀)) (hF s₀ hs₀)))
      (le_max_left _ _)

/-- **No exceptional column.** -/
theorem rectangle_bound_of_fibres_with_row_exceptions (rel : α → β → Prop) (S : Finset α)
    (T : Finset β) (D : Finset α) (R E₁ E₂ F : ℕ)
    (hR : D.card ≤ R)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hA : ∀ s ∈ S, s ∉ D → (completes rel s).card ≤ E₁)
    (hB : ∀ t ∈ T, (completesLeft rel t).card ≤ E₂)
    (hF : ∀ s ∈ S, (completes rel s).card ≤ F) :
    S.card * T.card ≤ max (R * F) ((R + E₂) * E₁) := by
  have h := rectangle_bound_of_fibres_with_exceptions rel S T D ∅ R 0 E₁ E₂ F E₂ hR
    (Finset.card_empty.le) hrect hA (fun t ht _ => hB t ht) hF hB
  simpa using h

/-- **The chain's shape.** With `R * F` and `R' * F'` at most
`(2b + 1) * 2 ^ b`, the fibre bound `E` on both sides with
`E * E ≤ 2 ^ (b + 2ε)`, and `E ≤ F`, the rectangle has at most
`(2b + 2) * 2 ^ (b + 2ε)` points: the rectangle bound up to a factor
`2b + 2`. -/
theorem rectangle_bound_of_fibres_with_exceptions' (rel : α → β → Prop) (S : Finset α)
    (T : Finset β) (D : Finset α) (D' : Finset β) (b eps R R' E F F' : ℕ)
    (hRF : R * F ≤ (2 * b + 1) * 2 ^ b) (hR'F' : R' * F' ≤ (2 * b + 1) * 2 ^ b)
    (hEE : E * E ≤ 2 ^ (b + 2 * eps)) (hEF : E ≤ F)
    (hR : D.card ≤ R) (hR' : D'.card ≤ R')
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hA : ∀ s ∈ S, s ∉ D → (completes rel s).card ≤ E)
    (hB : ∀ t ∈ T, t ∉ D' → (completesLeft rel t).card ≤ E)
    (hF : ∀ s ∈ S, (completes rel s).card ≤ F)
    (hF' : ∀ t ∈ T, (completesLeft rel t).card ≤ F') :
    S.card * T.card ≤ (2 * b + 2) * 2 ^ (b + 2 * eps) := by
  have hb : (2 * b + 1) * 2 ^ b ≤ (2 * b + 2) * 2 ^ (b + 2 * eps) :=
    le_trans (Nat.mul_le_mul_right _ (by omega))
      (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by norm_num) (by omega)))
  have hgen := rectangle_bound_of_fibres_with_exceptions rel S T D D' R R' E E F F'
    hR hR' hrect hA hB hF hF'
  refine le_trans hgen (max_le (le_trans hRF hb) (max_le (le_trans hR'F' hb) ?_))
  rw [add_mul]
  refine le_trans (Nat.add_le_add (le_trans (Nat.mul_le_mul_left _ hEF) hRF) hEE) ?_
  calc (2 * b + 1) * 2 ^ b + 2 ^ (b + 2 * eps)
      ≤ (2 * b + 1) * 2 ^ (b + 2 * eps) + 2 ^ (b + 2 * eps) :=
        Nat.add_le_add_right
          (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by norm_num) (by omega))) _
    _ = (2 * b + 2) * 2 ^ (b + 2 * eps) := by ring

/-! ### Toy instantiations

The process rule of README section 14: a theorem's hypotheses are
instantiated once on a toy model before the theorem is called closed. -/

/-- A toy relation on `Fin 3`: row `0` completes every column, every other
row only itself. Row `0` is the one exceptional row (`3` completions where
the other rows have `1`); every column completes `2` rows. -/
def toyRel : Fin 3 → Fin 3 → Prop := fun s t => s = 0 ∨ s = t

/-- A toy relation with an exceptional row and an exceptional column: row
`0` and column `0` complete everything, and `s` completes `t` when one of
them is `0` or they are equal. -/
def toyRelBoth : Fin 3 → Fin 3 → Prop := fun s t => s = 0 ∨ t = 0 ∨ s = t

theorem completes_toyRel_zero : completes toyRel 0 = Finset.univ := by
  ext t
  simp [completes, toyRel]

theorem completes_toyRel_ne_zero {s : Fin 3} (hs : s ≠ 0) : completes toyRel s = {s} := by
  ext t
  simp only [completes, Finset.mem_filter, Finset.mem_univ, true_and, toyRel, Finset.mem_singleton]
  constructor
  · intro h
    rcases h with h | h
    · exact absurd h hs
    · exact h.symm
  · exact fun h => Or.inr h.symm

theorem completesLeft_toyRel (t : Fin 3) : completesLeft toyRel t = {0, t} := by
  ext s
  simp only [completesLeft, Finset.mem_filter, Finset.mem_univ, true_and, toyRel,
    Finset.mem_insert, Finset.mem_singleton]

theorem completes_toyRelBoth_zero : completes toyRelBoth 0 = Finset.univ := by
  ext t
  simp [completes, toyRelBoth]

theorem completes_toyRelBoth_ne_zero {s : Fin 3} (hs : s ≠ 0) :
    completes toyRelBoth s = {0, s} := by
  ext t
  simp only [completes, Finset.mem_filter, Finset.mem_univ, true_and, toyRelBoth,
    Finset.mem_insert, Finset.mem_singleton]
  constructor
  · rintro (h | h | h)
    · exact absurd h hs
    · exact Or.inl h
    · exact Or.inr h.symm
  · rintro (h | h)
    · exact Or.inr (Or.inl h)
    · exact Or.inr (Or.inr h.symm)

theorem completesLeft_toyRelBoth_zero : completesLeft toyRelBoth 0 = Finset.univ := by
  ext s
  simp [completesLeft, toyRelBoth]

theorem completesLeft_toyRelBoth_ne_zero {t : Fin 3} (ht : t ≠ 0) :
    completesLeft toyRelBoth t = {0, t} := by
  ext s
  simp only [completesLeft, Finset.mem_filter, Finset.mem_univ, true_and, toyRelBoth,
    Finset.mem_insert, Finset.mem_singleton]
  constructor
  · rintro (h | h | h)
    · exact Or.inl h
    · exact absurd h ht
    · exact Or.inr h
  · rintro (h | h)
    · exact Or.inl h
    · exact Or.inr (Or.inr h)

theorem card_completes_toyRel_ne_zero {s : Fin 3} (hs : s ≠ 0) :
    (completes toyRel s).card ≤ 1 := by
  rw [completes_toyRel_ne_zero hs]
  simp

theorem card_completes_toyRel : ∀ s : Fin 3, (completes toyRel s).card ≤ 3 := by
  intro s
  rcases eq_or_ne s 0 with rfl | hs0
  · rw [completes_toyRel_zero]; simp
  · rw [completes_toyRel_ne_zero hs0]; simp

theorem card_completesLeft_toyRel : ∀ t : Fin 3, (completesLeft toyRel t).card ≤ 2 := by
  intro t
  rw [completesLeft_toyRel t]
  exact le_trans (Finset.card_insert_le _ _) (by simp)

theorem card_completes_toyRelBoth_ne_zero {s : Fin 3} (hs : s ≠ 0) :
    (completes toyRelBoth s).card ≤ 2 := by
  rw [completes_toyRelBoth_ne_zero hs]
  exact le_trans (Finset.card_insert_le _ _) (by simp)

theorem card_completes_toyRelBoth : ∀ s : Fin 3, (completes toyRelBoth s).card ≤ 3 := by
  intro s
  rcases eq_or_ne s 0 with rfl | hs0
  · rw [completes_toyRelBoth_zero]; simp
  · rw [completes_toyRelBoth_ne_zero hs0]
    exact le_trans (Finset.card_insert_le _ _) (by simp)

theorem card_completesLeft_toyRelBoth_ne_zero {t : Fin 3} (ht : t ≠ 0) :
    (completesLeft toyRelBoth t).card ≤ 2 := by
  rw [completesLeft_toyRelBoth_ne_zero ht]
  exact le_trans (Finset.card_insert_le _ _) (by simp)

theorem card_completesLeft_toyRelBoth : ∀ t : Fin 3, (completesLeft toyRelBoth t).card ≤ 3 := by
  intro t
  rcases eq_or_ne t 0 with rfl | ht0
  · rw [completesLeft_toyRelBoth_zero]; simp
  · rw [completesLeft_toyRelBoth_ne_zero ht0]
    exact le_trans (Finset.card_insert_le _ _) (by simp)

/-- The row-exceptions lemma on `toyRel`: row `0` is the exception and the
bound is `max (1 * 3) ((1 + 2) * 1) = 3`. -/
theorem toy_row_exceptions (S T : Finset (Fin 3)) (hrect : ∀ s ∈ S, ∀ t ∈ T, toyRel s t) :
    S.card * T.card ≤ 3 := by
  have hA : ∀ s ∈ S, s ∉ ({0} : Finset (Fin 3)) → (completes toyRel s).card ≤ 1 := by
    intro s _ hs0
    exact card_completes_toyRel_ne_zero fun h => hs0 (Finset.mem_singleton.mpr h)
  have h := rectangle_bound_of_fibres_with_row_exceptions toyRel S T {0} 1 1 2 3
    (by simp) hrect hA (fun t _ => card_completesLeft_toyRel t) (fun s _ => card_completes_toyRel s)
  norm_num at h
  exact h

/-- On `toyRel` the bound `3` is attained, by the rectangle `{0} × univ`.
`RectangleFibre.rectangle_bound` would need `E = 3` for it, and give `9`. -/
theorem toy_row_exceptions_tight :
    ({0} : Finset (Fin 3)).card * (Finset.univ : Finset (Fin 3)).card = 3
      ∧ (∀ s ∈ ({0} : Finset (Fin 3)), ∀ t ∈ (Finset.univ : Finset (Fin 3)), toyRel s t)
      ∧ (completes toyRel 0).card = 3 := by
  refine ⟨by simp, fun s hs _ _ => Or.inl (Finset.mem_singleton.mp hs), ?_⟩
  rw [completes_toyRel_zero]; simp

/-- The two-sided lemma on `toyRelBoth`: row `0` and column `0` are the
exceptions and the bound is `max (1 * 3) (max (1 * 3) ((1 + 2) * 2)) = 6`.
The hypothesis of the row-exceptions lemma is false on this relation:
column `0` completes `3` rows. -/
theorem toy_both_exceptions (S T : Finset (Fin 3))
    (hrect : ∀ s ∈ S, ∀ t ∈ T, toyRelBoth s t) : S.card * T.card ≤ 6 := by
  have hA : ∀ s ∈ S, s ∉ ({0} : Finset (Fin 3)) → (completes toyRelBoth s).card ≤ 2 := by
    intro s _ hs0
    exact card_completes_toyRelBoth_ne_zero fun h => hs0 (Finset.mem_singleton.mpr h)
  have hB : ∀ t ∈ T, t ∉ ({0} : Finset (Fin 3)) →
      (completesLeft toyRelBoth t).card ≤ 2 := by
    intro t _ ht0
    exact card_completesLeft_toyRelBoth_ne_zero fun h => ht0 (Finset.mem_singleton.mpr h)
  have h := rectangle_bound_of_fibres_with_exceptions toyRelBoth S T {0} {0}
    1 1 2 2 3 3 (by simp) (by simp) hrect hA hB (fun s _ => card_completes_toyRelBoth s)
    (fun t _ => card_completesLeft_toyRelBoth t)
  norm_num at h
  exact h

/-- On `toyRelBoth` column `0` completes `3` rows. -/
theorem toy_column_zero_completes_three : (completesLeft toyRelBoth 0).card = 3 := by
  rw [completesLeft_toyRelBoth_zero]; simp

/-- The chain-shape corollary on `toyRelBoth`, with `b = 4`, `eps = 0`,
`R = R' = 1`, `F = F' = 3` and `E = 2`: each of its arithmetic hypotheses
is evaluated. -/
theorem toy_chain_shape (S T : Finset (Fin 3))
    (hrect : ∀ s ∈ S, ∀ t ∈ T, toyRelBoth s t) : S.card * T.card ≤ 160 := by
  have hA : ∀ s ∈ S, s ∉ ({0} : Finset (Fin 3)) → (completes toyRelBoth s).card ≤ 2 := by
    intro s _ hs0
    exact card_completes_toyRelBoth_ne_zero fun h => hs0 (Finset.mem_singleton.mpr h)
  have hB : ∀ t ∈ T, t ∉ ({0} : Finset (Fin 3)) →
      (completesLeft toyRelBoth t).card ≤ 2 := by
    intro t _ ht0
    exact card_completesLeft_toyRelBoth_ne_zero fun h => ht0 (Finset.mem_singleton.mpr h)
  have h := rectangle_bound_of_fibres_with_exceptions' toyRelBoth S T {0} {0} 4 0
    1 1 2 3 3
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by simp) (by simp)
    hrect hA hB (fun s _ => card_completes_toyRelBoth s)
    (fun t _ => card_completesLeft_toyRelBoth t)
  norm_num at h
  exact h

end RectangleExcept
