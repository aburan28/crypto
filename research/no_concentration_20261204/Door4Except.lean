/-
  Door4Except.lean — the door-4 chain with a factor on the rectangle bound:
  `hdisp` with exceptions, through to the model.

  MpModel.door1_closed_of_mp leaves two inputs: `hfib`, the fibre bounds on
  the rectangles of a kind `Good`, and `hdisp`, the bound `2 ^ (b + 2ε)` on
  every other rectangle. RectangleExcept.lean (README section 16) bounds the
  rectangles through a few exceptional rows and columns by
  `(2b + 2) * 2 ^ (b + 2ε)` instead, from the fibre bounds on the other rows
  and columns. This file lets the chain carry that factor.

  Proved here:

    * Arithmetic. `loss K = log₂ K + 1` is the price, in bits, of a factor
      `K ≥ 1` on the rectangle bound (`K < 2 ^ loss K`).
      `tw_lower_of_factor`: if `2 ^ (2b)` points need at most `2 ^ (w + 1)`
      rectangles of at most `K * 2 ^ (b + 2ε)` points, then
      `w + 1 + loss K ≥ b − 2ε`. `door1_closed_with_loss`: with
      `4ε + 2L ≤ b` and `b ≥ 8`, `w + 1 + L ≥ b − 2ε` gives `¬ (w ≤ b / 3)`.
    * `rectangle_bound_of_three_kinds` — a rectangle that is `Good`, or of
      the kind `Exc` (at most `R` exceptional rows and `R'` exceptional
      columns, in the sense of RectangleExcept), or dispatched by `hdisp`,
      has at most `(2b + 2) * 2 ^ (b + 2ε)` points.
    * `door1_closed_of_fibres_with_exceptions` — Door4FromFibres's chain
      from fibre bounds, with the third kind of rectangle. The chain loses
      `loss (2b + 2)` bits: the hypothesis on `eps` becomes
      `4ε + 2 * loss (2b + 2) ≤ b`.
    * `door1_closed_of_classes_with_factor` — Door4Classes's count per
      separator assignment, with a factor `K` on the rectangle bound.
    * `door1_closed_of_split_with_exceptions`,
      `door1_closed_of_tree_decomposition_with_exceptions`,
      `door1_closed_of_mp_with_exceptions` — the chain's end for the model,
      as in Door4Classes and MpModel, with the three kinds of rectangle.

  What this shows and what it does not. In `door1_closed_of_mp_with_exceptions`
  the input `hdisp` is required for the rectangles that are neither `Good`
  nor `Exc` only. For an `Exc` rectangle the input is the fibre bounds off
  the exceptional rows and columns together with the four numbers `R`, `R'`,
  `F`, `F'` and their side conditions (`R * F` and `R' * F'` at most
  `(2b + 1) * 2 ^ b`, and the fibre bound at most `F`). In the split of
  README section 2 those numbers are, for the rows that fix an operand at
  `0` or `±2^j`, `R = (2b + 1) * 2 ^ (b − d)` and `F = 2 ^ d`; that they
  bound the exceptional sets and the completing sets in the model is NOT
  formalised here. The fibre bounds are hScale on the non-degenerate rows
  and columns; D2 and D4 stay with `hdisp`.

  The toy instantiations (process rule of README section 14) are at the two
  levels that carry an argument, the arithmetic and the abstract chain; the
  constraint-system and model levels replay the proofs of Door4Classes and
  MpModel and inherit their open toy (NEXT.md). Checked like MpModel.lean,
  with MpModel.olean and RectangleExcept.olean compiled first. Audit:
  door4_except_audit.log (standard axioms, no sorryAx).
-/

import MpModel
import RectangleExcept

open Classical Bridge0 BagSeparator BridgeSep Door4FromFibres RectangleFibre Door4Network
  Door4Classes MpModel

-- The `constructorNameAsVariable` linter (Lean 4.28.0) fails with a
-- recursion-depth error on some declarations of the toy section once
-- `card_points_toyBlocks` precedes them; each passes on its own. It is
-- advisory (a binder named like a constructor of its type), and no binder in
-- this file is, so it is switched off here rather than the toy rewritten.
set_option linter.constructorNameAsVariable false

namespace Door4Except

/-! ## 1. The price of a factor on the rectangle bound -/

/-- The loss, in bits, caused by a factor `K ≥ 1` on the rectangle bound:
`K < 2 ^ loss K`. -/
def loss (K : ℕ) : ℕ := Nat.log2 K + 1

theorem lt_two_pow_loss {K : ℕ} (hK : 1 ≤ K) : K < 2 ^ loss K :=
  (Nat.log2_lt (n := K) (by omega)).mp (Nat.lt_succ_self _)

/-- `x ≤ K * x` for a factor `K ≥ 1`. -/
theorem one_le_factor {K : ℕ} (hK : 1 ≤ K) (x : ℕ) : x ≤ K * x :=
  le_trans (le_of_eq (Nat.one_mul x).symm) (Nat.mul_le_mul_right x hK)

/-- `K * 2 ^ n ≤ 2 ^ (n + loss K)`. -/
theorem mul_two_pow_le_two_pow_add_loss {K : ℕ} (hK : 1 ≤ K) (n : ℕ) :
    K * 2 ^ n ≤ 2 ^ (n + loss K) := by
  rw [Nat.pow_add]
  calc K * 2 ^ n ≤ 2 ^ loss K * 2 ^ n :=
        Nat.mul_le_mul_right _ (le_of_lt (lt_two_pow_loss hK))
    _ = 2 ^ n * 2 ^ loss K := Nat.mul_comm _ _

/-- **`Door4Chain.door1_closed` with a loss.** With `4ε + 2L ≤ b` and
`b ≥ 8`, `w + 1 + L ≥ b − 2ε` rules out `w ≤ b / 3`: the loss `L` is paid
from the slack `b / 2` that `4ε ≤ b` leaves. -/
theorem door1_closed_with_loss (b eps w L : ℕ) (heps : 4 * eps + 2 * L ≤ b) (hb : 8 ≤ b)
    (hw : w + 1 + L ≥ b - 2 * eps) : ¬ (w ≤ b / 3) := by
  intro hle
  omega

/-- **The treewidth step with a factor.** If `2 ^ (2b)` points need at most
`2 ^ (w + 1)` rectangles of at most `K * 2 ^ (b + 2ε)` points, with
`2ε ≤ b`, then `w + 1 + loss K ≥ b − 2ε`. -/
theorem tw_lower_of_factor (b eps w K : ℕ) (hK : 1 ≤ K) (hbe : 2 * eps ≤ b)
    (hcov : 2 ^ (2 * b) ≤ 2 ^ (w + 1) * (K * 2 ^ (b + 2 * eps))) :
    w + 1 + loss K ≥ b - 2 * eps := by
  have h1 : 2 ^ (2 * b) ≤ 2 ^ (w + 1) * 2 ^ ((b + 2 * eps) + loss K) :=
    le_trans hcov (Nat.mul_le_mul_left _ (mul_two_pow_le_two_pow_add_loss hK _))
  rw [← Nat.pow_add] at h1
  have h3 : 2 * b ≤ (w + 1) + ((b + 2 * eps) + loss K) :=
    (Nat.pow_le_pow_iff_right (a := 2) (by norm_num)).mp h1
  omega

/-! ### Toy: the arithmetic with numbers

`K = 22` (the chain's `2b + 2` at `b = 10`) costs `loss 22 = 5` bits. -/

theorem toy_loss : loss 22 = 5 := by
  unfold loss
  have h : Nat.log2 22 = 4 := by decide
  omega

theorem toy_heps : 4 * 0 + 2 * loss (2 * 10 + 2) ≤ 10 := by
  have h : 2 * 10 + 2 = 22 := by norm_num
  rw [h, toy_loss]

theorem toy_tw_lower_of_factor : 9 + 1 + loss (2 * 10 + 2) ≥ 10 - 2 * 0 :=
  tw_lower_of_factor 10 0 9 (2 * 10 + 2) (by omega : 1 ≤ 2 * 10 + 2) (by omega : 2 * 0 ≤ 10)
    (by norm_num : 2 ^ (2 * 10) ≤ 2 ^ (9 + 1) * ((2 * 10 + 2) * 2 ^ (10 + 2 * 0)))

/-- At `b = 10`, `eps = 0`, `w = 9` the loss is exactly paid by the slack:
`4 * 0 + 2 * loss 22 = 10`. -/
theorem toy_door1_closed_with_loss : ¬ (9 ≤ 10 / 3) :=
  door1_closed_with_loss 10 0 9 (loss (2 * 10 + 2)) toy_heps (by norm_num : 8 ≤ 10)
    toy_tw_lower_of_factor

/-! ## 2. From fibre bounds, with a third kind of rectangle -/

section Abstract

variable {α β : Type*} [Fintype α] [Fintype β]

/-- **A rectangle of one of three kinds.** If it is `Good`, or `Exc` (at
most `R` exceptional rows and `R'` exceptional columns), or dispatched by
`hdisp`, it has at most `(2b + 2) * 2 ^ (b + 2ε)` points. -/
theorem rectangle_bound_of_three_kinds (rel : α → β → Prop)
    (Good Exc : Finset α → Finset β → Prop)
    (b d l eps R R' F F' : ℕ) (hl : d - l = b / 2) (hEF : 2 ^ (d - l + eps) ≤ F)
    (hRF : R * F ≤ (2 * b + 1) * 2 ^ b) (hR'F' : R' * F' ≤ (2 * b + 1) * 2 ^ b)
    (hfib : ∀ U V, Good U V → (∀ u ∈ U, ∀ v ∈ V, rel u v) →
      ((∀ u ∈ U, (completes rel u).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ v ∈ V, (completesLeft rel v).card ≤ 2 ^ (d - l + eps))))
    (hexc : ∀ U V, Exc U V → (∀ u ∈ U, ∀ v ∈ V, rel u v) →
      ∃ D : Finset α, ∃ D' : Finset β, D.card ≤ R ∧ D'.card ≤ R' ∧
        (∀ u ∈ U, u ∉ D → (completes rel u).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ v ∈ V, v ∉ D' → (completesLeft rel v).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ u ∈ U, (completes rel u).card ≤ F) ∧
        (∀ v ∈ V, (completesLeft rel v).card ≤ F'))
    (hdisp : ∀ U V, ¬ Good U V → ¬ Exc U V → (∀ u ∈ U, ∀ v ∈ V, rel u v) →
      U.card * V.card ≤ 2 ^ (b + 2 * eps))
    (U : Finset α) (V : Finset β) (hrect : ∀ u ∈ U, ∀ v ∈ V, rel u v) :
    U.card * V.card ≤ (2 * b + 2) * 2 ^ (b + 2 * eps) := by
  have hK : 1 ≤ 2 * b + 2 := by omega
  by_cases hg : Good U V
  · obtain ⟨h1, h2⟩ := hfib U V hg hrect
    exact le_trans (rectangle_bound_of_fibres rel U V b d l eps hl hrect h1 h2)
      (one_le_factor hK _)
  by_cases hx : Exc U V
  · obtain ⟨D, D', hR, hR', hA, hB, hF, hF'⟩ := hexc U V hx hrect
    have hEE : 2 ^ (d - l + eps) * 2 ^ (d - l + eps) ≤ 2 ^ (b + 2 * eps) := by
      rw [← Nat.pow_add]
      exact Nat.pow_le_pow_right (by norm_num) (by omega)
    exact RectangleExcept.rectangle_bound_of_fibres_with_exceptions' rel U V D D' b eps R R'
      (2 ^ (d - l + eps)) F F' hRF hR'F' hEE hEF hR hR' hrect hA hB hF hF'
  · exact le_trans (hdisp U V hg hx hrect) (one_le_factor hK _)

/-- **Door 1 is closed from fibre bounds with exceptions** — the form of
`Door4FromFibres.door1_closed_of_fibres` with a third kind of rectangle.
A `Good` rectangle is bounded by the fibre bounds, an `Exc` rectangle by
RectangleExcept, any other by `hdisp`. The chain loses `loss (2 * b + 2)`
bits, so the hypothesis on `eps` is `4ε + 2 * loss (2b + 2) ≤ b`. -/
theorem door1_closed_of_fibres_with_exceptions (rel : α → β → Prop)
    (Good Exc : Finset α → Finset β → Prop)
    (b d l eps w cover R R' F F' : ℕ) (hl : d - l = b / 2)
    (heps : 4 * eps + 2 * loss (2 * b + 2) ≤ b) (hb : 8 ≤ b)
    (hcard : (points rel).card = 2 ^ (2 * b))
    (hEF : 2 ^ (d - l + eps) ≤ F)
    (hRF : R * F ≤ (2 * b + 1) * 2 ^ b) (hR'F' : R' * F' ≤ (2 * b + 1) * 2 ^ b)
    (hfib : ∀ U V, Good U V → (∀ u ∈ U, ∀ v ∈ V, rel u v) →
      ((∀ u ∈ U, (completes rel u).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ v ∈ V, (completesLeft rel v).card ≤ 2 ^ (d - l + eps))))
    (hexc : ∀ U V, Exc U V → (∀ u ∈ U, ∀ v ∈ V, rel u v) →
      ∃ D : Finset α, ∃ D' : Finset β, D.card ≤ R ∧ D'.card ≤ R' ∧
        (∀ u ∈ U, u ∉ D → (completes rel u).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ v ∈ V, v ∉ D' → (completesLeft rel v).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ u ∈ U, (completes rel u).card ≤ F) ∧
        (∀ v ∈ V, (completesLeft rel v).card ≤ F'))
    (hdisp : ∀ U V, ¬ Good U V → ¬ Exc U V → (∀ u ∈ U, ∀ v ∈ V, rel u v) →
      U.card * V.card ≤ 2 ^ (b + 2 * eps))
    (S : Fin cover → Finset α) (T : Fin cover → Finset β)
    (hmono : ∀ i, ∀ s ∈ S i, ∀ t ∈ T i, rel s t)
    (hcover : ∀ s t, rel s t → ∃ i, s ∈ S i ∧ t ∈ T i)
    (hbridge : cover ≤ 2 ^ (w + 1)) :
    ¬ (w ≤ b / 3) := by
  have hcov : 2 ^ (2 * b) ≤ cover * ((2 * b + 2) * 2 ^ (b + 2 * eps)) := by
    rw [← hcard]
    exact cover_lower rel cover S T _ hcover fun i =>
      rectangle_bound_of_three_kinds rel Good Exc b d l eps R R' F F' hl hEF hRF hR'F' hfib
        hexc hdisp (S i) (T i) (hmono i)
  have hK : 1 ≤ 2 * b + 2 := by omega
  have hbe : 2 * eps ≤ b := by omega
  exact door1_closed_with_loss b eps w (loss (2 * b + 2)) heps hb
    (tw_lower_of_factor b eps w (2 * b + 2) hK hbe
      (le_trans hcov (Nat.mul_le_mul_right _ hbridge)))

/-! ### Toy: the abstract theorem on a block relation -/

/-- A row and a column is a block index (a 10-bit string) with an element
of a 32-element block; `(i, e)` completes `(j, f)` iff `i = j`. So there
are `2 ^ 10 * 32 * 32 = 2 ^ 20` points, each row completes `32` columns,
and a rectangle with both sides nonempty lies in one block. -/
def toyBlocks : (Fin (2 ^ 10) × Fin 32) → (Fin (2 ^ 10) × Fin 32) → Prop :=
  fun u v => u.1 = v.1

theorem toyBlocks_iff (u v : Fin (2 ^ 10) × Fin 32) : toyBlocks u v ↔ u.1 = v.1 := Iff.rfl

/-- The points of `toyBlocks`: `2 ^ 20`, by a bijection with the triples
`(i, e, f)`. -/
theorem card_points_toyBlocks : (points toyBlocks).card = 2 ^ (2 * 10) := by
  have h : (Finset.univ : Finset (Fin (2 ^ 10) × Fin 32 × Fin 32)).card
      = (points toyBlocks).card := by
    refine Finset.card_bij (fun q _ => ((q.1, q.2.1), (q.1, q.2.2))) ?_ ?_ ?_
    · intro q _
      simp [points, toyBlocks_iff]
    · intro q₁ _ q₂ _ h
      obtain ⟨i₁, e₁, g₁⟩ := q₁
      obtain ⟨i₂, e₂, g₂⟩ := q₂
      simp only [Prod.mk.injEq] at h
      obtain ⟨⟨h1, h2⟩, -, h4⟩ := h
      rw [h1, h2, h4]
    · intro q hq
      simp only [points, Finset.mem_filter, Finset.mem_univ, true_and, toyBlocks_iff] at hq
      obtain ⟨p, f⟩ := q
      exact ⟨(f.1, p.2, f.2), by simp, by exact Prod.ext (Prod.ext hq.symm rfl) rfl⟩
  rw [← h, Finset.card_univ]
  simp only [Fintype.card_prod, Fintype.card_fin]
  norm_num

/-- A finset of rows that all lie in one block has at most `32` elements. -/
theorem card_le_of_block (i : Fin (2 ^ 10)) (U : Finset (Fin (2 ^ 10) × Fin 32))
    (hU : ∀ u ∈ U, u.1 = i) : U.card ≤ 32 := by
  have hsub : U ⊆ Finset.univ.image (fun e : Fin 32 => (i, e)) := by
    intro u hu
    rw [Finset.mem_image]
    exact ⟨u.2, Finset.mem_univ _, by rw [← hU u hu]⟩
  refine le_trans (Finset.card_le_card hsub) (le_trans Finset.card_image_le ?_)
  simp

theorem card_completes_toyBlocks (u : Fin (2 ^ 10) × Fin 32) :
    (completes toyBlocks u).card ≤ 32 := by
  refine card_le_of_block u.1 _ fun v hv => ?_
  simp only [completes, Finset.mem_filter, Finset.mem_univ, true_and, toyBlocks_iff] at hv
  exact hv.symm

theorem card_completesLeft_toyBlocks (v : Fin (2 ^ 10) × Fin 32) :
    (completesLeft toyBlocks v).card ≤ 32 := by
  refine card_le_of_block v.1 _ fun u hu => ?_
  simp only [completesLeft, Finset.mem_filter, Finset.mem_univ, true_and, toyBlocks_iff] at hu
  exact hu

/-- A rectangle of `toyBlocks` with a nonempty side lies in the block of
any element of that side. -/
theorem toy_rect (U V : Finset (Fin (2 ^ 10) × Fin 32))
    (hrect : ∀ u ∈ U, ∀ v ∈ V, toyBlocks u v) (hV : V.Nonempty) :
    ∀ u ∈ U, u.1 = hV.choose.1 :=
  fun u hu => (toyBlocks_iff u _).mp (hrect u hu _ hV.choose_spec)

/-- Every rectangle with both sides nonempty is `Exc`, with all of its rows
and columns exceptional. -/
theorem toy_hexc (U V : Finset (Fin (2 ^ 10) × Fin 32)) (hne : U.Nonempty ∧ V.Nonempty)
    (hrect : ∀ u ∈ U, ∀ v ∈ V, toyBlocks u v) :
    ∃ D : Finset (Fin (2 ^ 10) × Fin 32), ∃ D' : Finset (Fin (2 ^ 10) × Fin 32),
      D.card ≤ 32 ∧ D'.card ≤ 32 ∧
      (∀ u ∈ U, u ∉ D → (completes toyBlocks u).card ≤ 2 ^ (5 - 0 + 0)) ∧
      (∀ v ∈ V, v ∉ D' → (completesLeft toyBlocks v).card ≤ 2 ^ (5 - 0 + 0)) ∧
      (∀ u ∈ U, (completes toyBlocks u).card ≤ 32) ∧
      (∀ v ∈ V, (completesLeft toyBlocks v).card ≤ 32) :=
  ⟨U, V, card_le_of_block _ U (toy_rect U V hrect hne.2),
    card_le_of_block _ V (toy_rect V U (fun v hv u hu => (toyBlocks_iff v u).mp
      ((toyBlocks_iff u v).mp (hrect u hu v hv)).symm) hne.1),
    fun _u hu hnu => absurd hu hnu, fun _v hv hnv => absurd hv hnv,
    fun u _ => card_completes_toyBlocks u, fun v _ => card_completesLeft_toyBlocks v⟩

/-- The rectangles that are neither `Good` nor `Exc` have an empty side. -/
theorem toy_hdisp (U V : Finset (Fin (2 ^ 10) × Fin 32)) (_hG : ¬ False)
    (hne : ¬ (U.Nonempty ∧ V.Nonempty))
    (_hrect : ∀ u ∈ U, ∀ v ∈ V, toyBlocks u v) : U.card * V.card ≤ 2 ^ (10 + 2 * 0) := by
  rcases Finset.eq_empty_or_nonempty U with hU | hU
  · rw [hU, Finset.card_empty]; simp
  · rcases Finset.eq_empty_or_nonempty V with hV | hV
    · rw [hV, Finset.card_empty]; simp
    · exact (hne ⟨hU, hV⟩).elim

/-- The cover of the toy: one rectangle per block, on each side the rows
(the columns) of that block. -/
def toyCoverSide (k : Fin (2 ^ 10)) : Finset (Fin (2 ^ 10) × Fin 32) :=
  Finset.univ.filter fun w => w.1 = k

theorem toy_mono : ∀ k : Fin (2 ^ 10), ∀ u ∈ toyCoverSide k, ∀ v ∈ toyCoverSide k,
    toyBlocks u v := by
  intro k u hu v hv
  simp only [toyCoverSide, Finset.mem_filter, Finset.mem_univ, true_and] at hu hv
  exact (toyBlocks_iff u v).mpr (by rw [hu, hv])

theorem toy_cover : ∀ u v, toyBlocks u v → ∃ k : Fin (2 ^ 10),
    u ∈ toyCoverSide k ∧ v ∈ toyCoverSide k := by
  intro u v h
  simp only [toyBlocks_iff] at h
  exact ⟨u.1, by simp [toyCoverSide], by simp [toyCoverSide, ← h]⟩

/-- The hypotheses of the abstract theorem hold together on `toyBlocks`:
`b = 10`, `d = 5`, `l = 0`, `eps = 0`, no `Good` rectangle, every rectangle
with both sides nonempty is `Exc` with all of its rows and columns
exceptional, a cover of `2 ^ 10` rectangles and `w = 9`. The smallest `b`
for which the loss fits at `eps = 0` is `10` (`2 * loss 22 = 10`). -/
theorem toy_abstract : ¬ (9 ≤ 10 / 3) :=
  door1_closed_of_fibres_with_exceptions toyBlocks (fun _ _ => False)
    (fun U V => U.Nonempty ∧ V.Nonempty) 10 5 0 0 9 (2 ^ 10) 32 32 32 32
    (by norm_num : 5 - 0 = 10 / 2) toy_heps (by norm_num : 8 ≤ 10) card_points_toyBlocks
    (by norm_num : 2 ^ (5 - 0 + 0) ≤ 32)
    (by norm_num : 32 * 32 ≤ (2 * 10 + 1) * 2 ^ 10)
    (by norm_num : 32 * 32 ≤ (2 * 10 + 1) * 2 ^ 10)
    (fun U V (h : False) (_ : ∀ u ∈ U, ∀ v ∈ V, toyBlocks u v) => h.elim)
    toy_hexc toy_hdisp toyCoverSide toyCoverSide toy_mono toy_cover
    (by norm_num : 2 ^ 10 ≤ 2 ^ (9 + 1))

end Abstract

/-! ## 3. A covering, separated split -/

variable {Var : Type} [Fintype Var]

/-- **The count per separator assignment, with a factor on the rectangle
bound.** `Door4Classes.door1_closed_of_classes` for rectangles of at most
`K * 2 ^ (b + 2ε)` points: the chain loses `loss K` bits. -/
theorem door1_closed_of_classes_with_factor (cs : Set (Constraint Var)) {A B S : Set Var}
    [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}] [Fintype {x // x ∈ S}]
    (b eps w K : ℕ) (hK : 1 ≤ K) (heps : 4 * eps + 2 * loss K ≤ b) (hb : 8 ≤ b)
    (hcover : ∀ x : Var, x ∈ A ∨ x ∈ B ∨ x ∈ S)
    (hsol : 2 ^ (2 * b) ≤ Fintype.card {z // Sat cs z})
    (hrect : ∀ σ : {x // x ∈ S} → Bool,
      (AsideF cs A S σ).card * (BsideF cs B S σ).card ≤ K * 2 ^ (b + 2 * eps))
    (hS : Fintype.card {x // x ∈ S} ≤ w + 1) :
    ¬ (w ≤ b / 3) := by
  have hinj : Function.Injective (fun (z : {z // Sat cs z}) =>
      (Sigma.mk (Restr S z) ⟨(Restr A z, Restr B z), mem_rects cs z⟩ :
        Rects cs A B S)) := by
    intro z z' h
    apply Subtype.ext
    funext x
    rcases hcover x with hA | hB | hSx
    · exact congrFun (congrArg (fun p : Rects cs A B S => p.2.1.1) h) ⟨x, hA⟩
    · exact congrFun (congrArg (fun p : Rects cs A B S => p.2.1.2) h) ⟨x, hB⟩
    · exact congrFun (congrArg (fun p : Rects cs A B S => p.1) h) ⟨x, hSx⟩
  have hle : Fintype.card {z // Sat cs z} ≤ Fintype.card (Rects cs A B S) :=
    Fintype.card_le_of_injective _ hinj
  have hcard : Fintype.card (Rects cs A B S)
      = ∑ σ : {x // x ∈ S} → Bool, (AsideF cs A S σ).card * (BsideF cs B S σ).card := by
    unfold Rects
    rw [Fintype.card_sigma]
    simp only [Fintype.card_coe, Finset.card_product]
  have hsum : Fintype.card (Rects cs A B S)
      ≤ 2 ^ (w + 1) * (K * 2 ^ (b + 2 * eps)) := by
    rw [hcard]
    calc ∑ σ : {x // x ∈ S} → Bool, (AsideF cs A S σ).card * (BsideF cs B S σ).card
        ≤ ∑ _σ : {x // x ∈ S} → Bool, K * 2 ^ (b + 2 * eps) :=
          Finset.sum_le_sum fun σ _ => hrect σ
      _ = Fintype.card ({x // x ∈ S} → Bool) * (K * 2 ^ (b + 2 * eps)) := by
          rw [Finset.sum_const, Finset.card_univ, Nat.nsmul_eq_mul]
      _ = 2 ^ Fintype.card {x // x ∈ S} * (K * 2 ^ (b + 2 * eps)) := by
          rw [Fintype.card_fun, Fintype.card_bool]
      _ ≤ 2 ^ (w + 1) * (K * 2 ^ (b + 2 * eps)) :=
          Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by norm_num) hS)
  have hbe : 2 * eps ≤ b := by omega
  exact door1_closed_with_loss b eps w (loss K) heps hb
    (tw_lower_of_factor b eps w K hK hbe (hsol.trans (hle.trans hsum)))

/-- **Door 1 is closed for a covering, separated split, from fibre bounds
with exceptions.** `Door4Classes.door1_closed_of_fibres` with the third
kind of rectangle: the per-assignment rectangles are of one of the three
kinds, so each has at most `(2b + 2) * 2 ^ (b + 2ε)` points. -/
theorem door1_closed_of_split_with_exceptions (cs : Set (Constraint Var)) {A B S : Set Var}
    [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}] [Fintype {x // x ∈ S}]
    (hsep : Separated cs A B S)
    (hAB : ∀ x, x ∈ A → x ∉ B) (hAS : ∀ x, x ∈ A → x ∉ S)
    (hBS : ∀ x, x ∈ B → x ∉ S)
    (Good Exc : Finset ({x // x ∈ A} → Bool) → Finset ({x // x ∈ B} → Bool) → Prop)
    (b d l eps w R R' F F' : ℕ) (hl : d - l = b / 2)
    (heps : 4 * eps + 2 * loss (2 * b + 2) ≤ b) (hb : 8 ≤ b)
    (hcover : ∀ x : Var, x ∈ A ∨ x ∈ B ∨ x ∈ S)
    (hsol : 2 ^ (2 * b) ≤ Fintype.card {z // Sat cs z})
    (hEF : 2 ^ (d - l + eps) ≤ F)
    (hRF : R * F ≤ (2 * b + 1) * 2 ^ b) (hR'F' : R' * F' ≤ (2 * b + 1) * 2 ^ b)
    (hfib : ∀ U V, Good U V → (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
      ((∀ u ∈ U, (completes (RelOf cs A B) u).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ v ∈ V, (completesLeft (RelOf cs A B) v).card ≤ 2 ^ (d - l + eps))))
    (hexc : ∀ U V, Exc U V → (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
      ∃ D : Finset ({x // x ∈ A} → Bool), ∃ D' : Finset ({x // x ∈ B} → Bool),
        D.card ≤ R ∧ D'.card ≤ R' ∧
        (∀ u ∈ U, u ∉ D → (completes (RelOf cs A B) u).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ v ∈ V, v ∉ D' → (completesLeft (RelOf cs A B) v).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ u ∈ U, (completes (RelOf cs A B) u).card ≤ F) ∧
        (∀ v ∈ V, (completesLeft (RelOf cs A B) v).card ≤ F'))
    (hdisp : ∀ U V, ¬ Good U V → ¬ Exc U V →
      (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) → U.card * V.card ≤ 2 ^ (b + 2 * eps))
    (hS : Fintype.card {x // x ∈ S} ≤ w + 1) :
    ¬ (w ≤ b / 3) := by
  have hmono : ∀ σ : {x // x ∈ S} → Bool, ∀ u ∈ AsideF cs A S σ,
      ∀ v ∈ BsideF cs B S σ, RelOf cs A B u v := by
    intro σ u hu v hv
    simp only [AsideF, BsideF, Finset.mem_filter, Finset.mem_univ, true_and] at hu hv
    exact bridge_monochromatic cs A B S hsep hAB hAS hBS _ _ _ hu hv
  have hK : 1 ≤ 2 * b + 2 := by omega
  refine door1_closed_of_classes_with_factor cs b eps w (2 * b + 2) hK heps hb hcover hsol ?_ hS
  intro σ
  exact rectangle_bound_of_three_kinds (RelOf cs A B) Good Exc b d l eps R R' F F' hl hEF hRF
    hR'F' hfib hexc hdisp _ _ (hmono σ)

/-! ## 4. A tree decomposition; the model -/

/-- **Door 1 is closed for a network with a tree decomposition, from fibre
bounds with exceptions** — the form of
`Door4Classes.door1_closed_of_tree_decomposition` with the third kind of
rectangle. -/
theorem door1_closed_of_tree_decomposition_with_exceptions [Fintype N] [Nonempty N]
    (cs : Set (Constraint Var)) {Edge : Var → Var → Prop} {T : SimpleGraph N}
    {bag : N → Set Var}
    (D : TreeDecomposition T bag Edge)
    (hclique : ∀ c ∈ cs, ∀ x ∈ c.scope, ∀ y ∈ c.scope, Edge x y)
    (Good Exc : (A B S : Set Var) → Finset ({x // x ∈ A} → Bool) →
      Finset ({x // x ∈ B} → Bool) → Prop)
    (b d l eps w R R' F F' : ℕ) (hl : d - l = b / 2)
    (heps : 4 * eps + 2 * loss (2 * b + 2) ≤ b) (hb : 8 ≤ b)
    (hsol : 2 ^ (2 * b) ≤ Fintype.card {z // Sat cs z})
    (hEF : 2 ^ (d - l + eps) ≤ F)
    (hRF : R * F ≤ (2 * b + 1) * 2 ^ b) (hR'F' : R' * F' ≤ (2 * b + 1) * 2 ^ b)
    (hfib : ∀ (A B S : Set Var) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), Good A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
        ((∀ u ∈ U, (completes (RelOf cs A B) u).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ v ∈ V, (completesLeft (RelOf cs A B) v).card ≤ 2 ^ (d - l + eps))))
    (hexc : ∀ (A B S : Set Var) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), Exc A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
        ∃ D : Finset ({x // x ∈ A} → Bool), ∃ D' : Finset ({x // x ∈ B} → Bool),
          D.card ≤ R ∧ D'.card ≤ R' ∧
          (∀ u ∈ U, u ∉ D → (completes (RelOf cs A B) u).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ v ∈ V, v ∉ D' →
            (completesLeft (RelOf cs A B) v).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ u ∈ U, (completes (RelOf cs A B) u).card ≤ F) ∧
          (∀ v ∈ V, (completesLeft (RelOf cs A B) v).card ≤ F'))
    (hdisp : ∀ (A B S : Set Var) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), ¬ Good A B S U V → ¬ Exc A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) → U.card * V.card ≤ 2 ^ (b + 2 * eps))
    (hwidth : ∀ c, Fintype.card {x // x ∈ bag c} ≤ w + 1) :
    ¬ (w ≤ b / 3) := by
  obtain ⟨A, B, S, hsep, hAB, hAS, hBS, hcov, hSw⟩ :=
    exists_separating_bag_cover D hclique hwidth
  exact door1_closed_of_split_with_exceptions cs hsep hAB hAS hBS (Good A B S) (Exc A B S)
    b d l eps w R R' F F' hl heps hb hcov hsol hEF hRF hR'F' (hfib A B S) (hexc A B S)
    (hdisp A B S) hSw

/-- **The door-4 chain for the model, with exceptions.** For every
constraint system with the solutions of `M_p` and every tree decomposition
of its scope cliques, the fibre bounds on the `Good` rectangles, the fibre
bounds with exceptions on the `Exc` rectangles and `hdisp` on the rest give
`¬ (w ≤ b / 3)`. The count is discharged (`card_sat_of_model`). The input
`hdisp` is required for the rectangles that are neither `Good` nor `Exc`;
what an `Exc` rectangle needs is listed in the file header. -/
theorem door1_closed_of_mp_with_exceptions (b p : ℕ) (cs : Set (Constraint (MpModel.Var b)))
    (hmodel : ∀ z, Sat cs z ↔ IsMp p z)
    {Edge : MpModel.Var b → MpModel.Var b → Prop} {N : Type*} [Fintype N] [Nonempty N]
    {T : SimpleGraph N} {bag : N → Set (MpModel.Var b)}
    (D : TreeDecomposition T bag Edge)
    (hclique : ∀ c ∈ cs, ∀ x ∈ c.scope, ∀ y ∈ c.scope, Edge x y)
    (Good Exc : (A B S : Set (MpModel.Var b)) → Finset ({x // x ∈ A} → Bool) →
      Finset ({x // x ∈ B} → Bool) → Prop)
    (d l eps w R R' F F' : ℕ) (hl : d - l = b / 2)
    (heps : 4 * eps + 2 * loss (2 * b + 2) ≤ b) (hb : 8 ≤ b)
    (hEF : 2 ^ (d - l + eps) ≤ F)
    (hRF : R * F ≤ (2 * b + 1) * 2 ^ b) (hR'F' : R' * F' ≤ (2 * b + 1) * 2 ^ b)
    (hfib : ∀ (A B S : Set (MpModel.Var b)) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), Good A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
        ((∀ u ∈ U, (completes (RelOf cs A B) u).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ v ∈ V, (completesLeft (RelOf cs A B) v).card ≤ 2 ^ (d - l + eps))))
    (hexc : ∀ (A B S : Set (MpModel.Var b)) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), Exc A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
        ∃ D : Finset ({x // x ∈ A} → Bool), ∃ D' : Finset ({x // x ∈ B} → Bool),
          D.card ≤ R ∧ D'.card ≤ R' ∧
          (∀ u ∈ U, u ∉ D → (completes (RelOf cs A B) u).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ v ∈ V, v ∉ D' →
            (completesLeft (RelOf cs A B) v).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ u ∈ U, (completes (RelOf cs A B) u).card ≤ F) ∧
          (∀ v ∈ V, (completesLeft (RelOf cs A B) v).card ≤ F'))
    (hdisp : ∀ (A B S : Set (MpModel.Var b)) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), ¬ Good A B S U V → ¬ Exc A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) → U.card * V.card ≤ 2 ^ (b + 2 * eps))
    (hwidth : ∀ c, Fintype.card {x // x ∈ bag c} ≤ w + 1) :
    ¬ (w ≤ b / 3) := by
  refine door1_closed_of_tree_decomposition_with_exceptions cs D hclique Good Exc b d l eps w
    R R' F F' hl heps hb ?_ hEF hRF hR'F' hfib hexc hdisp hwidth
  rw [MpModel.card_sat_of_model b p cs hmodel]

end Door4Except
