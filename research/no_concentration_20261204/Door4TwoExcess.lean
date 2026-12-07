/-
  Door4TwoExcess.lean — the door-4 chain with a different excess on each
  side.

  The fibre analysis bounds the two sides of a rectangle separately, and
  the two bounds need not carry the same excess: the row side may have
  `eps₁` and the column side `eps₂`.  Nothing in the chain requires them
  to be equal — only their sum enters:

      |S| * |T| ≤ 2 ^ (b + eps₁ + eps₂),

  and the price of the split is `eps₁ + eps₂ ≤ 2 * eps`.  This file
  proves that composition:

    * `rectangle_bound_two` — rows at most `A`, columns at most `C`, a
      rectangle at most `A * C` (`RectangleFibre.rectangle_bound` is the
      case `A = C`);
    * `rectangle_bound_two_excess` — the fibre form, `2 ^ (b + e₁ + e₂)`;
    * `one_sided_two_excess` — one good row at `2 ^ (d - l + e₁)` and all
      columns at `2 ^ (d - l + e₂)` give the same product;
    * `row_exceptions_two_excess` — the row-exception form of
      `RectangleOneSided`, priced at `2 ^ (b + E)` by an explicit
      exceptional-mass hypothesis;
    * `cover_lower_excess`, `tw_lower_excess`, `door1_closed_of_excess` —
      the cover/treewidth chain with an arbitrary total excess `E`, and
      the kill `E ≤ 2 * eps`;
    * `door1_closed_of_two_excess_fibres` — the packaged theorem.

  A toy records that the sum condition cannot be dropped: at `b = 6`,
  `eps = 1`, excesses `(1, 2)` admit a cover satisfying the size
  hypotheses (`8 * 512 = 2 ^ (2 * 6)`, `512 = 2 ^ (6 + 1 + 2)`) while
  failing the `hNC` conclusion (`8 < 2 ^ (6 - 2)`).

  Imports Door4Chain, RectangleFibre, RectangleOneSided (Mathlib-only
  below them).
-/

import Door4Chain
import RectangleFibre
import RectangleOneSided

open Classical Door4Chain RectangleFibre RectangleOneSided

namespace Door4TwoExcess

variable {α β : Type*} [Fintype α] [Fintype β]

/-! ## 1. The rectangle bound with two exponents -/

/-- **Two excesses on the two sides.**  If the rows of `S` complete at
most `A` elements and the columns of `T` at most `C`, a rectangle inside
the relation has at most `A * C` points: a column bounds `S.card`, a row
bounds `T.card`.  (`RectangleFibre.rectangle_bound` is the case
`A = C`.) -/
theorem rectangle_bound_two (rel : α → β → Prop) (S : Finset α) (T : Finset β) (A C : ℕ)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hA : ∀ s ∈ S, (completes rel s).card ≤ A)
    (hB : ∀ t ∈ T, (completesLeft rel t).card ≤ C) :
    S.card * T.card ≤ A * C := by
  rcases Finset.eq_empty_or_nonempty S with hS | hS
  · rw [hS, Finset.card_empty]; simp
  · rcases Finset.eq_empty_or_nonempty T with hT | hT
    · rw [hT, Finset.card_empty]; simp
    · obtain ⟨s₀, hs₀⟩ := hS
      obtain ⟨t₀, ht₀⟩ := hT
      have hTle : T.card ≤ A := by
        have hsub : T ⊆ completes rel s₀ := by
          intro t ht
          simp only [completes, Finset.mem_filter, Finset.mem_univ, true_and]
          exact hrect s₀ hs₀ t ht
        exact le_trans (Finset.card_le_card hsub) (hA s₀ hs₀)
      have hSle : S.card ≤ C := by
        have hsub : S ⊆ completesLeft rel t₀ := by
          intro s hs
          simp only [completesLeft, Finset.mem_filter, Finset.mem_univ, true_and]
          exact hrect s hs t₀ ht₀
        exact le_trans (Finset.card_le_card hsub) (hB t₀ ht₀)
      calc S.card * T.card ≤ C * A := Nat.mul_le_mul hSle hTle
        _ = A * C := Nat.mul_comm C A

/-- **The two-excess fibre bound.**  With `d - l = b / 2`, rows bounded by
`2 ^ (d - l + e₁)` and columns by `2 ^ (d - l + e₂)`, the rectangle has at
most `2 ^ (b + e₁ + e₂)` points. -/
theorem rectangle_bound_two_excess (rel : α → β → Prop) (S : Finset α) (T : Finset β)
    (b d l e₁ e₂ : ℕ) (hl : d - l = b / 2)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hA : ∀ s ∈ S, (completes rel s).card ≤ 2 ^ (d - l + e₁))
    (hB : ∀ t ∈ T, (completesLeft rel t).card ≤ 2 ^ (d - l + e₂)) :
    S.card * T.card ≤ 2 ^ (b + e₁ + e₂) := by
  have h1 := rectangle_bound_two rel S T (2 ^ (d - l + e₁)) (2 ^ (d - l + e₂)) hrect hA hB
  rw [← pow_add] at h1
  refine le_trans h1 (Nat.pow_le_pow_right (by norm_num) ?_)
  have hd : 2 * (d - l) ≤ b := by
    rw [hl]
    omega
  omega

/-- **One good row and all good columns, two excesses.**  If some `s ∈ S`
completes at most `2 ^ (d - l + e₁)` and every `t ∈ T` is completed by at
most `2 ^ (d - l + e₂)` elements, the rectangle has at most
`2 ^ (b + e₁ + e₂)` points.  This is the shape of the one-sided chain
hypothesis: the two factors may come from different sides with different
excesses. -/
theorem one_sided_two_excess (rel : α → β → Prop) (S : Finset α) (T : Finset β)
    (b d l e₁ e₂ : ℕ) (hl : d - l = b / 2)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hrow : ∃ s ∈ S, (completes rel s).card ≤ 2 ^ (d - l + e₁))
    (hcol : ∀ t ∈ T, (completesLeft rel t).card ≤ 2 ^ (d - l + e₂)) :
    S.card * T.card ≤ 2 ^ (b + e₁ + e₂) := by
  have h1 := rectangle_bound_one_sided rel S T (2 ^ (d - l + e₁)) (2 ^ (d - l + e₂))
    hrect hrow hcol
  rw [← pow_add] at h1
  refine le_trans h1 (Nat.pow_le_pow_right (by norm_num) ?_)
  have hd : 2 * (d - l) ≤ b := by
    rw [hl]
    omega
  omega

/-- **Row exceptions, two excesses.**  At most `R` rows of `S` exceed the
good bound `2 ^ A` (the set `D` contains them), every row is at most `F`,
every column at most `2 ^ C`.  If the exceptional mass fits the total
excess (`R * F ≤ 2 ^ (b + E)`) and the two exponents fit it
(`A + C ≤ b + E`), the rectangle fits `2 ^ (b + E)`. -/
theorem row_exceptions_two_excess (rel : α → β → Prop) (S : Finset α) (T : Finset β)
    (D : Finset α) (R F A C b E : ℕ) (hR : D.card ≤ R)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hrow : ∀ s ∈ S, s ∉ D → (completes rel s).card ≤ 2 ^ A)
    (hall : ∀ s ∈ S, (completes rel s).card ≤ F)
    (hcol : ∀ t ∈ T, (completesLeft rel t).card ≤ 2 ^ C)
    (hRF : R * F ≤ 2 ^ (b + E)) (hAC : A + C ≤ b + E) :
    S.card * T.card ≤ 2 ^ (b + E) := by
  have h := rectangle_bound_of_row_exceptions rel S T D R (2 ^ A) (2 ^ C) F hR hrect
    hrow hall hcol
  refine le_trans h (max_le hRF ?_)
  rw [← pow_add]
  exact Nat.pow_le_pow_right (by norm_num) hAC

/-! ## 2. The chain with an arbitrary total excess -/

/-- **Cover lower bound with total excess `E`.**  If `cover` rectangles of
at most `maxRect` edges cover `2 ^ (2 * b)` edges, and
`maxRect ≤ 2 ^ (b + E)` with `E ≤ b`, then `cover ≥ 2 ^ (b - E)`.
(`Door4Chain.cover_lower` is the case `E = 2 * eps`.) -/
theorem cover_lower_excess (b E cover maxRect : ℕ) (hE : E ≤ b)
    (hcover : cover * maxRect ≥ 2 ^ (2 * b))
    (hmax : maxRect ≤ 2 ^ (b + E)) :
    cover ≥ 2 ^ (b - E) := by
  have hmul : cover * 2 ^ (b + E) ≥ 2 ^ (2 * b) :=
    hcover.trans (Nat.mul_le_mul_left cover hmax)
  have hsplit : 2 ^ (2 * b) = 2 ^ (b - E) * 2 ^ (b + E) := by
    rw [← Nat.pow_add]
    congr 1
    omega
  rw [hsplit] at hmul
  exact Nat.le_of_mul_le_mul_right hmul (Nat.two_pow_pos _)

/-- Treewidth lower bound with total excess `E`.  (`Door4Chain.tw_lower` is
the case `E = 2 * eps`.) -/
theorem tw_lower_excess (b E w cover : ℕ)
    (hbridge : cover ≤ 2 ^ (w + 1)) (hcover : cover ≥ 2 ^ (b - E)) :
    w + 1 ≥ b - E := by
  have hp : (2 : ℕ) ^ (b - E) ≤ 2 ^ (w + 1) := hcover.trans hbridge
  have := (Nat.pow_le_pow_iff_right (by norm_num)).mp hp
  omega

/-- **The chain with an arbitrary total excess.**  If the rectangles have at
most `2 ^ (b + E)` points and `E ≤ 2 * eps` with `4 * eps ≤ b`, the
treewidth budget `w ≤ b / 3` is unreachable.  The price of a two-excess
split is exactly its sum `eps₁ + eps₂`. -/
theorem door1_closed_of_excess (b E eps w : ℕ) (hE : E ≤ 2 * eps) (heps : 4 * eps ≤ b)
    (hb : 8 ≤ b) (hw : w + 1 ≥ b - E) : ¬ (w ≤ b / 3) := by
  have h1 : b - E ≥ b / 2 := by omega
  have h2 : b / 3 < b / 2 := by omega
  omega

/-! ## 3. The packaged theorem -/

/-- **Door 1 is closed, with a different excess on each side.**  Same as
`Door4FromFibres.door1_closed_of_fibres`, but the good rectangles carry
`2 ^ (d - l + eps₁)` per row and `2 ^ (d - l + eps₂)` per column; the
price is `eps₁ + eps₂ ≤ 2 * eps`.  The dispatched (non-`Good`) rectangles
keep the uniform `2 ^ (b + 2 * eps)`. -/
theorem door1_closed_of_two_excess_fibres (rel : α → β → Prop)
    (Good : Finset α → Finset β → Prop)
    (b d l eps₁ eps₂ eps w cover : ℕ) (hl : d - l = b / 2)
    (he : eps₁ + eps₂ ≤ 2 * eps) (heps : 4 * eps ≤ b) (hb : 8 ≤ b)
    (hcard : (points rel).card = 2 ^ (2 * b))
    (hfib : ∀ S T, Good S T → (∀ s ∈ S, ∀ t ∈ T, rel s t) →
      ((∀ s ∈ S, (completes rel s).card ≤ 2 ^ (d - l + eps₁)) ∧
        (∀ t ∈ T, (completesLeft rel t).card ≤ 2 ^ (d - l + eps₂))))
    (hdisp : ∀ S T, ¬ Good S T → (∀ s ∈ S, ∀ t ∈ T, rel s t) →
      S.card * T.card ≤ 2 ^ (b + 2 * eps))
    (S : Fin cover → Finset α) (T : Fin cover → Finset β)
    (hmono : ∀ i, ∀ s ∈ S i, ∀ t ∈ T i, rel s t)
    (hcover : ∀ s t, rel s t → ∃ i, s ∈ S i ∧ t ∈ T i)
    (hbridge : cover ≤ 2 ^ (w + 1)) :
    ¬ (w ≤ b / 3) := by
  have hbe : 2 * eps ≤ b := by omega
  have hNC : 2 ^ (b - 2 * eps) ≤ cover := by
    refine cover_ge_of_covered rel hbe hcard S T hcover fun i => ?_
    by_cases hg : Good (S i) (T i)
    · obtain ⟨h1, h2⟩ := hfib (S i) (T i) hg (hmono i)
      have hrect := rectangle_bound_two_excess rel (S i) (T i) b d l eps₁ eps₂ hl
        (hmono i) h1 h2
      exact le_trans hrect (Nat.pow_le_pow_right (by norm_num) (by omega))
    · exact hdisp (S i) (T i) hg (hmono i)
  exact door4_chain b eps w cover hNC hbridge heps hb

/-! ## 4. Toys -/

/-- The price bounds the SUM, not each side: at `eps = 1` the split
`(0, 2)` is allowed even though the second side exceeds `eps` alone. -/
theorem toy_split_price : (0 : ℕ) + 2 ≤ 2 * 1 ∧ ¬ (2 ≤ (1 : ℕ)) := by
  norm_num

/-- The sum condition cannot be dropped.  At `b = 6`, `eps = 1`, excesses
`(1, 2)` (sum 3 > 2): a cover of `8` rectangles of `512 = 2 ^ (6 + 1 + 2)`
points does cover `8 * 512 = 2 ^ (2 * 6)` points, yet
`8 < 2 ^ (6 - 2 * 1) = 16`.  The symmetric `hNC` does not follow. -/
theorem toy_price_necessary :
    (8 : ℕ) * 512 ≥ 2 ^ (2 * 6) ∧ (512 : ℕ) ≤ 2 ^ (6 + (1 + 2)) ∧
      ¬ ((8 : ℕ) ≥ 2 ^ (6 - 2 * 1)) := by
  norm_num

/-- The chain at `b = 8`, `eps = 1`, total excess `E = 2` (the split
`(0, 2)`): `w + 1 ≥ 6`, so the budget `w ≤ 8 / 3 = 2` is unreachable. -/
theorem toy_chain_closes : ¬ ((5 : ℕ) ≤ 8 / 3) :=
  door1_closed_of_excess 8 2 1 5 (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- A relation on `Fin 2` in which every row completes `{0}`: the row bound
is `A = 1`, the column bound `C = 2`, and `univ × {0}` has `2 = 1 * 2`
points.  The two factors of `rectangle_bound_two` really can differ. -/
def toyRelTwo (_s t : Fin 2) : Prop := t = 0

instance : DecidableRel toyRelTwo := fun s t => by unfold toyRelTwo; infer_instance

/-- The asymmetric product is attained: `2 ≤ 1 * 2`. -/
theorem toy_two_factors :
    (Finset.univ : Finset (Fin 2)).card * ({0} : Finset (Fin 2)).card ≤ 1 * 2 := by
  refine rectangle_bound_two toyRelTwo Finset.univ {0} 1 2 ?_ ?_ ?_
  · intro s _ t ht
    rw [Finset.mem_singleton] at ht
    exact ht
  · intro s _
    have h : completes toyRelTwo s = {0} := by
      ext t
      simp [completes, toyRelTwo]
    rw [h]
    simp
  · intro t ht
    rw [Finset.mem_singleton] at ht
    subst ht
    have h : completesLeft toyRelTwo (0 : Fin 2) = Finset.univ := by
      ext s
      simp [completesLeft, toyRelTwo]
    rw [h]
    simp

end Door4TwoExcess
