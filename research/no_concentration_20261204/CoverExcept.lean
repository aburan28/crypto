/-
  CoverExcept.lean — the row-exception rectangle bound composed with the cover
  (README section 17, the piece section 16 left open).

  `RectangleExcept.rectangle_bound_of_fibres_with_row_exceptions` bounds a
  rectangle through exceptional rows by `max (R · F) ((R + E₂) · E₁)`, and its
  chain-shape corollary by `(2b + 2) · 2^(b + 2ε)`.  The cover argument needs
  a *uniform* per-rectangle bound: the max of the exceptional mass and the
  fibre mass.  This file states the composition:

    * `maxRect_le` — if `R · F ≤ 2^(b + E)` and `E₁ · E₂ ≤ 2^(b + E)` then
      `max (R · F) (E₁ · E₂) ≤ 2^(b + E)`;
    * `cover_ge_with_exceptions` — a cover by `cover` rectangles each of size
      at most `max (R · F) (E₁ · E₂)`, with both masses at most `2^(b + E)`,
      of a relation with `2^(2b)` points: `cover ≥ 2^(b − E)`;
    * `tw_with_exceptions` — `w + 1 ≥ b − E`, hence (`E ≤ 2 eps`, `4 eps ≤ b`)
      `w > b/3`;
    * `exceptions_price` — the section-16 arithmetic: if `2b + 1 ≤ 2^E` and
      `R · F ≤ (2b + 1) · 2^b` then `R · F ≤ 2^(b + E)` (the `R`, `F` of
      `RowCounts.lean`).

  The point: the exceptional rows cost `log₂(2b+1)` bits of excess on top of
  the fibre excess, and the chain closes whenever
  `2 eps ≥ max (⌈log₂(2b+1)⌉, 2 eps_fibre)` and `4 eps ≤ b`.  At `b = 16`
  that is `eps = 3` (`12 ≤ 16`).  This is the composition; it does not make
  the exceptional rows cheaper, and it does not touch the model link.

  Toys: `b = 16` with `eps = 3`; the arithmetic `2·16+1 = 33 ≤ 64`.

  Imports `Door4TwoExcess` (for the chain).  Audit: cover_except_audit.log
  (standard axioms, no sorryAx).
-/

import Mathlib
import Door4TwoExcess

open Classical

namespace CoverExcept

open Door4TwoExcess RectangleFibre

variable {α β : Type*} [Fintype α] [Fintype β]

/-- **The exceptional max fits the uniform bound.** -/
theorem maxRect_le {RF E₁ E₂ b E : ℕ} (hRF : RF ≤ 2 ^ (b + E)) (hE : E₁ * E₂ ≤ 2 ^ (b + E)) :
    max RF (E₁ * E₂) ≤ 2 ^ (b + E) :=
  max_le hRF hE

/-- **The cover bound with row exceptions.**  Rectangles of size at most
`max (R·F) (E₁·E₂)`, both at most `2^(b+E)`: the cover has at least
`2^(b−E)` members. -/
theorem cover_ge_with_exceptions (rel : α → β → Prop) {b E cover RF E₁ E₂ : ℕ}
    (hE : E ≤ b) (hcard : (points rel).card = 2 ^ (2 * b))
    (S : Fin cover → Finset α) (T : Fin cover → Finset β)
    (hcover : ∀ s t, rel s t → ∃ i, s ∈ S i ∧ t ∈ T i)
    (hRF : RF ≤ 2 ^ (b + E)) (hEfib : E₁ * E₂ ≤ 2 ^ (b + E))
    (hsize : ∀ i, (S i).card * (T i).card ≤ max RF (E₁ * E₂)) :
    cover ≥ 2 ^ (b - E) := by
  refine cover_lower_excess b E cover (2 ^ (b + E)) hE ?_ (le_refl _)
  have h1 : (points rel).card ≤ cover * max RF (E₁ * E₂) :=
    cover_lower rel cover S T _ hcover hsize
  rw [hcard] at h1
  exact h1.trans (Nat.mul_le_mul_left cover (maxRect_le hRF hEfib))

/-- **The treewidth bound with row exceptions.** -/
theorem tw_with_exceptions {b E eps w cover : ℕ} (hE : E ≤ 2 * eps) (heps : 4 * eps ≤ b)
    (hb : 8 ≤ b) (hcover : cover ≥ 2 ^ (b - E)) (hbridge : cover ≤ 2 ^ (w + 1)) :
    ¬ (w ≤ b / 3) := by
  have hw : w + 1 ≥ b - E := tw_lower_excess b E w cover hbridge hcover
  exact door1_closed_of_excess b E eps w hE heps hb hw

/-- **The exceptional price.**  `R · F ≤ (2b+1) · 2^b` and `2b+1 ≤ 2^E` give
`R · F ≤ 2^(b + E)`: the exceptional rows cost `E` bits. -/
theorem exceptions_price {R F b E : ℕ} (hRF : R * F ≤ (2 * b + 1) * 2 ^ b)
    (hE : 2 * b + 1 ≤ 2 ^ E) : R * F ≤ 2 ^ (b + E) := by
  refine hRF.trans ?_
  calc (2 * b + 1) * 2 ^ b ≤ 2 ^ E * 2 ^ b := Nat.mul_le_mul_right _ hE
    _ = 2 ^ (b + E) := by rw [← pow_add]; congr 1; omega

/-! ## Instances -/

/-- At `b = 16` the exceptional rows cost `6` bits: `2·16+1 = 33 ≤ 64`. -/
theorem toy_price : (2 * 16 + 1 : ℕ) ≤ 2 ^ 6 := by norm_num

/-- At `b = 16`, `eps = 3`: the exceptions fit `2^(16+6)` and the chain's
budget `4 · 3 = 12 ≤ 16` holds. -/
theorem toy_chain {w cover : ℕ} (hcover : cover ≥ 2 ^ (16 - 6))
    (hbridge : cover ≤ 2 ^ (w + 1)) : ¬ (w ≤ 16 / 3) :=
  tw_with_exceptions (b := 16) (E := 6) (eps := 3) (by norm_num) (by norm_num)
    (by norm_num) hcover hbridge

/-- The product form of the toy: `33 · 2^16 ≤ 2^(16+6)`. -/
theorem toy_product : (2 * 16 + 1) * 2 ^ 16 ≤ 2 ^ (16 + 6) := by norm_num

end CoverExcept
