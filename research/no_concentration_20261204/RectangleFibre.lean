/-
  RectangleFibre.lean — the two counting steps between the fibre form of
  `hNC` and the rectangle form that Door4Chain.lean assumes: README
  section 2, steps 2-6 (a rectangle's sides lie in fibres) and step 8
  (a cover of a relation of size `m` by rectangles of size at most `r`
  needs at least `m / r` rectangles).

  In the split model of Door4Chain (BitProduct), the A-part of the
  z-pattern is carried by the A-assignment alone (`zA s`) and the B-part
  by the B-assignment alone (`zB t`): README section 2, step 3 ("the
  pattern `u(s)` is well defined") is the model. A pair `(s, t)` lies in
  the relation when the glued z equals `f` of the glued `x, y`; the
  fibres below count the assignments that complete a given side
  assignment to a point of the relation — in the concrete model, the
  fibre of the z-pattern over the full opposite cube.

  Proved here, in an abstract relation `rel : α → β → Prop`:
    * `sides_bounded`   — if `S × T` lies in `rel` and each `s ∈ S` is
      completed by at most `E` elements (and symmetrically for `t ∈ T`),
      then each nonempty side has at most `E` elements.
    * `rectangle_bound` — the rectangle has at most `E²` points; with
      `E = 2 ^ (d - l + eps)` and `d - l = b / 2` this is at most
      `2 ^ (b + 2 * eps)`: the rectangle form of `hNC`.
    * `cover_lower`     — a relation of size `m` covered by `n`
      rectangles of size at most `r` has `m ≤ n * r`; with `m = 2 ^ (2b)`
      and `r = 2 ^ (b + 2eps)` this gives `cover ≥ 2 ^ (b - 2eps)`, the
      `hNC` hypothesis of Door4Chain.door4_chain.

  What the hypotheses encode. The fibre bounds are (star) for the cubes
  `{s} × β` and `α × {t}` at the patterns `zA s`, `zB t`, with `d` the
  number of free opposite bits and `l` the pattern size. They hold only
  outside the degenerate families (D1-D4); that a given rectangle's
  cubes avoid them is the dispatch content and stays a hypothesis here.

  Audit: see rectangle_fibre_audit.log (standard axioms, no sorryAx).
-/

import Mathlib

open Classical

namespace RectangleFibre

variable {α β : Type*} [Fintype α] [Fintype β]

/-- The elements that complete `s` to a point of the relation. -/
noncomputable def completes (rel : α → β → Prop) (s : α) : Finset β :=
  Finset.univ.filter fun t => rel s t

/-- The elements that `t` completes. -/
noncomputable def completesLeft (rel : α → β → Prop) (t : β) : Finset α :=
  Finset.univ.filter fun s => rel s t

/-- **The geometry step** (README section 2, steps 2-5). If `S × T` lies
in the relation, every `s ∈ S` is completed by at most `E` elements and
every `t ∈ T` completes at most `E` elements, then a nonempty side has at
most `E` elements: with `t₀ ∈ T`, the whole of `S` completes `t₀`. -/
theorem sides_bounded (rel : α → β → Prop) (S : Finset α) (T : Finset β) (E : ℕ)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hA : ∀ s ∈ S, (completes rel s).card ≤ E)
    (hB : ∀ t ∈ T, (completesLeft rel t).card ≤ E) :
    (T.Nonempty → S.card ≤ E) ∧ (S.Nonempty → T.card ≤ E) := by
  constructor
  · intro hTn
    obtain ⟨t₀, ht₀⟩ := hTn
    have hsub : S ⊆ completesLeft rel t₀ := by
      intro s hs
      simp only [completesLeft, Finset.mem_filter, Finset.mem_univ, true_and]
      exact hrect s hs t₀ ht₀
    exact le_trans (Finset.card_le_card hsub) (hB t₀ ht₀)
  · intro hSn
    obtain ⟨s₀, hs₀⟩ := hSn
    have hsub : T ⊆ completes rel s₀ := by
      intro t ht
      simp only [completes, Finset.mem_filter, Finset.mem_univ, true_and]
      exact hrect s₀ hs₀ t ht
    exact le_trans (Finset.card_le_card hsub) (hA s₀ hs₀)

/-- **The rectangle form.** A rectangle inside the relation has at most
`E * E` points; with `E = 2 ^ (d - l + eps)` and `d - l = b / 2`, at most
`2 ^ (b + 2 * eps)` points. -/
theorem rectangle_bound (rel : α → β → Prop) (S : Finset α) (T : Finset β) (E : ℕ)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hA : ∀ s ∈ S, (completes rel s).card ≤ E)
    (hB : ∀ t ∈ T, (completesLeft rel t).card ≤ E) :
    S.card * T.card ≤ E * E := by
  rcases Finset.eq_empty_or_nonempty S with hS | hS
  · rw [hS, Finset.card_empty]; simp
  · rcases Finset.eq_empty_or_nonempty T with hT | hT
    · rw [hT, Finset.card_empty]; simp
    · obtain ⟨h1, h2⟩ := sides_bounded rel S T E hrect hA hB
      exact Nat.mul_le_mul (h1 hT) (h2 hS)

/-- **The rectangle form of `hNC`** in the split model: fibre bounds
`2 ^ (d - l + eps)` on the completing sets, with `d - l = b / 2`, bound
every rectangle by `2 ^ (b + 2 * eps)`. -/
theorem rectangle_bound_of_fibres (rel : α → β → Prop) (S : Finset α) (T : Finset β)
    (b d l eps : ℕ) (hl : d - l = b / 2)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, rel s t)
    (hA : ∀ s ∈ S, (completes rel s).card ≤ 2 ^ (d - l + eps))
    (hB : ∀ t ∈ T, (completesLeft rel t).card ≤ 2 ^ (d - l + eps)) :
    S.card * T.card ≤ 2 ^ (b + 2 * eps) := by
  have h1 : S.card * T.card ≤ 2 ^ (d - l + eps) * 2 ^ (d - l + eps) :=
    rectangle_bound rel S T _ hrect hA hB
  have h2 : d - l + eps + (d - l + eps) = b / 2 + eps + (b / 2 + eps) := by rw [hl]
  have h3 : b / 2 + eps + (b / 2 + eps) ≤ b + 2 * eps := by omega
  rw [← Nat.pow_add] at h1
  rw [h2] at h1
  exact le_trans h1 (Nat.pow_le_pow_right (by norm_num) h3)

/-- The points of the relation, as a finite set. -/
noncomputable def points (rel : α → β → Prop) : Finset (α × β) :=
  Finset.univ.filter fun p => rel p.1 p.2

/-- **The cover count** (README section 2, step 8). If every point of the
relation lies in one of `n` rectangles, each of size at most `r`, the
relation has at most `n * r` points. -/
theorem cover_lower (rel : α → β → Prop) (n : ℕ) (S : Fin n → Finset α) (T : Fin n → Finset β)
    (r : ℕ)
    (hcover : ∀ s t, rel s t → ∃ i, s ∈ S i ∧ t ∈ T i)
    (hsize : ∀ i, (S i).card * (T i).card ≤ r) :
    (points rel).card ≤ n * r := by
  have hsub : points rel ⊆ Finset.univ.biUnion fun i => (S i) ×ˢ (T i) := by
    intro p hp
    simp only [points, Finset.mem_filter, Finset.mem_univ, true_and] at hp
    obtain ⟨i, hiS, hiT⟩ := hcover p.1 p.2 hp
    exact Finset.mem_biUnion.mpr ⟨i, Finset.mem_univ i, Finset.mem_product.mpr ⟨hiS, hiT⟩⟩
  calc (points rel).card ≤ (Finset.univ.biUnion fun i => (S i) ×ˢ (T i)).card :=
        Finset.card_le_card hsub
    _ ≤ ∑ i ∈ Finset.univ, ((S i) ×ˢ (T i)).card := Finset.card_biUnion_le
    _ = ∑ i ∈ Finset.univ, (S i).card * (T i).card := by simp [Finset.card_product]
    _ ≤ ∑ _i ∈ Finset.univ, r := Finset.sum_le_sum fun i _ => hsize i
    _ = n * r := by simp

/-- **The `hNC` hypothesis of Door4Chain, from the numbers**: a relation
with `2 ^ (2 * b)` points covered by `cover` rectangles of size at most
`2 ^ (b + 2 * eps)` has `cover ≥ 2 ^ (b - 2 * eps)` (given `2 * eps ≤ b`,
as Door4Chain.cover_lower assumes). -/
theorem cover_ge_of_covered (rel : α → β → Prop) {b cover eps : ℕ} (hbe : 2 * eps ≤ b)
    (hcard : (points rel).card = 2 ^ (2 * b))
    (S : Fin cover → Finset α) (T : Fin cover → Finset β)
    (hcover : ∀ s t, rel s t → ∃ i, s ∈ S i ∧ t ∈ T i)
    (hsize : ∀ i, (S i).card * (T i).card ≤ 2 ^ (b + 2 * eps)) :
    2 ^ (b - 2 * eps) ≤ cover := by
  have h1 : 2 ^ (2 * b) ≤ cover * 2 ^ (b + 2 * eps) := by
    rw [← hcard]
    exact cover_lower rel cover S T _ hcover hsize
  by_contra hcon
  push_neg at hcon
  have hpos : 0 < 2 ^ (b + 2 * eps) := Nat.two_pow_pos _
  have h2 : cover * 2 ^ (b + 2 * eps) < 2 ^ (b - 2 * eps) * 2 ^ (b + 2 * eps) :=
    mul_lt_mul_of_pos_right hcon hpos
  rw [← Nat.pow_add] at h2
  have h3 : b - 2 * eps + (b + 2 * eps) = 2 * b := by omega
  rw [h3] at h2
  exact Nat.lt_irrefl _ (lt_of_le_of_lt h1 h2)

end RectangleFibre
