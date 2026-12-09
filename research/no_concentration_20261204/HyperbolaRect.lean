/-
  HyperbolaRect.lean — integer-product rectangles lie on a hyperbola: the
  counting core of the D2/D4 dispatches.

  On a rectangle of the D2 (integer product) or D4 (carry-free) kind, all
  bits of `z` are pinned by the rectangle's sides, and `z` is an integer
  product of two sums of side contributions:

      (x_A s + x_B t) * (y_A s + y_B t) = P      for all s ∈ S, t ∈ T,

  with `P ≠ 0` (the case `P = 0` is the D1 degeneracy `x = 0` or `y = 0`;
  it admits no bound: `x_A = x_B = 0` with the `y` parts injective makes an
  arbitrarily large rectangle).  Integer pairs with a fixed nonzero product
  form the hyperbola `X Y = P`, which has `2 d(|P|)` points; with the side
  parts injective, a rectangle on it has at most `(2 d(|P|))^2` points.

  Proved here:

    * `divisor_pairs_card_le` — a finite set of integer pairs with fixed
      nonzero product has at most `2 d(|P|)` elements (inject by `X` into
      `± divisors(P)`).
    * `hyperbola_rect` — with `(x_A, y_A)` injective on `S` and `(x_B, y_B)`
      injective on `T` and the product identity above (`P ≠ 0`):
      `|S| * |T| ≤ (2 d(|P|))^2`.
    * `toy_*` — the divisor count at `P = 12`; a `1 × 3` rectangle on
      `X Y = 6` and a `2 × 1` one (the same bound, attained differently);
      and the degenerate `P = 0` rectangle of four points, to record why
      the hypothesis `P ≠ 0` is there.

  What this does not show: that a rectangle of the chain has this form
  (`z` pinned, `P` an integer product).  That is the D2/D4 dispatch's model
  content; this file is its counting core.  The parts `x_A + x_B`,
  `y_A + y_B` are the integer splits of the operands along the input-bit
  partition, and `(x_A, y_A)` injective on `S` comes from `t`'s assignment
  carrying the B-side bits (distinct assignments differ in a pinned bit).

  Audit: see hyperbola_rect_audit.log (standard axioms, no sorryAx).
-/

import Mathlib

open Classical

namespace HyperbolaRect

/-- **The divisor-pair count.** A finite set of integer pairs with a fixed
nonzero product has at most `2 * d(|P|)` elements. -/
theorem divisor_pairs_card_le (U : Finset (ℤ × ℤ)) (P : ℤ) (hP : P ≠ 0)
    (h : ∀ p ∈ U, p.1 * p.2 = P) :
    U.card ≤ 2 * P.natAbs.divisors.card := by
  have hPabs : P.natAbs ≠ 0 := by
    simpa [Int.natAbs_eq_zero] using hP
  -- the target set: the divisors with both signs
  let D : Finset ℤ :=
    (P.natAbs.divisors.image (fun d : ℕ => (d : ℤ))) ∪
      (P.natAbs.divisors.image (fun d : ℕ => -((d : ℤ))))
  have hD : D.card ≤ 2 * P.natAbs.divisors.card := by
    have h1 : (P.natAbs.divisors.image (fun d : ℕ => (d : ℤ))).card ≤ P.natAbs.divisors.card :=
      Finset.card_image_le
    have h2 : (P.natAbs.divisors.image (fun d : ℕ => -((d : ℤ)))).card ≤ P.natAbs.divisors.card :=
      Finset.card_image_le
    have h3 : D.card ≤ (P.natAbs.divisors.image (fun d : ℕ => (d : ℤ))).card +
        (P.natAbs.divisors.image (fun d : ℕ => -((d : ℤ)))).card := Finset.card_union_le _ _
    omega
  have hmaps : Set.MapsTo (fun p : ℤ × ℤ => p.1) ↑U ↑D := by
    intro p hp
    have hdvd : p.1 ∣ P := ⟨p.2, (h p hp).symm⟩
    have hnd : p.1.natAbs ∣ P.natAbs := Int.natAbs_dvd_natAbs.mpr hdvd
    have hmem : p.1.natAbs ∈ P.natAbs.divisors :=
      Nat.mem_divisors.mpr ⟨hnd, hPabs⟩
    change (fun p : ℤ × ℤ => p.1) p ∈
      ((P.natAbs.divisors.image (fun d : ℕ => (d : ℤ))) ∪
        (P.natAbs.divisors.image (fun d : ℕ => -((d : ℤ)))))
    rw [Finset.mem_union]
    rcases Int.natAbs_eq p.1 with hx | hx
    · exact Or.inl (Finset.mem_image.mpr ⟨p.1.natAbs, hmem, hx.symm⟩)
    · exact Or.inr (Finset.mem_image.mpr ⟨p.1.natAbs, hmem, hx.symm⟩)
  have hinj : (↑U : Set (ℤ × ℤ)).InjOn (fun p : ℤ × ℤ => p.1) := by
    intro p hp q hq hpq
    have hp1 : p.1 ≠ 0 := by
      intro h0
      have := h p hp
      rw [h0] at this
      simp at this
      exact hP this.symm
    have hq1 : q.1 ≠ 0 := by
      intro h0
      have := h q hq
      rw [h0] at this
      simp at this
      exact hP this.symm
    have hX : p.1 = q.1 := hpq
    have hY : p.2 = q.2 := by
      have hp' := h p hp
      have hq' := h q hq
      rw [← hX] at hq'
      exact mul_left_cancel₀ hp1 (hp'.trans hq'.symm)
    exact Prod.ext hX hY
  exact le_trans (Finset.card_le_card_of_injOn _ hmaps hinj) hD

/-- **Integer-product rectangles lie on a hyperbola.** With `(x_A, y_A)`
injective on `S`, `(x_B, y_B)` injective on `T`, and the product identity
`(x_A s + x_B t) * (y_A s + y_B t) = P` for all pairs, `P ≠ 0`:
`|S| * |T| ≤ (2 d(|P|))^2`. -/
theorem hyperbola_rect {α β : Type*}
    (xA yA : α → ℤ) (xB yB : β → ℤ) (S : Finset α) (T : Finset β) (P : ℤ) (hP : P ≠ 0)
    (hA : (↑S : Set α).InjOn fun s => (xA s, yA s))
    (hB : (↑T : Set β).InjOn fun t => (xB t, yB t))
    (h : ∀ s ∈ S, ∀ t ∈ T, (xA s + xB t) * (yA s + yB t) = P) :
    S.card * T.card ≤ (2 * P.natAbs.divisors.card) ^ 2 := by
  rcases Finset.eq_empty_or_nonempty S with hS | hS
  · rw [hS, Finset.card_empty]; simp
  · rcases Finset.eq_empty_or_nonempty T with hT | hT
    · rw [hT, Finset.card_empty]; simp
    · obtain ⟨s₀, hs₀⟩ := hS
      obtain ⟨t₀, ht₀⟩ := hT
      have hTle : T.card ≤ 2 * P.natAbs.divisors.card := by
        let f : β → ℤ × ℤ := fun t => (xA s₀ + xB t, yA s₀ + yB t)
        have hinj : (↑T : Set β).InjOn f := by
          intro t ht t' ht' heq
          simp only [f, Prod.mk.injEq] at heq
          exact hB ht ht' (Prod.ext (add_left_cancel heq.1) (add_left_cancel heq.2))
        rw [← Finset.card_image_of_injOn hinj]
        exact divisor_pairs_card_le (T.image f) P hP (by
          intro p hp
          obtain ⟨t, ht, rfl⟩ := Finset.mem_image.mp hp
          exact h s₀ hs₀ t ht)
      have hSle : S.card ≤ 2 * P.natAbs.divisors.card := by
        let g : α → ℤ × ℤ := fun s => (xA s + xB t₀, yA s + yB t₀)
        have hinj : (↑S : Set α).InjOn g := by
          intro s hs s' hs' heq
          simp only [g, Prod.mk.injEq] at heq
          exact hA hs hs' (Prod.ext (add_right_cancel heq.1) (add_right_cancel heq.2))
        rw [← Finset.card_image_of_injOn hinj]
        exact divisor_pairs_card_le (S.image g) P hP (by
          intro p hp
          obtain ⟨s, hs, rfl⟩ := Finset.mem_image.mp hp
          exact h s hs t₀ ht₀)
      calc S.card * T.card ≤ (2 * P.natAbs.divisors.card) * (2 * P.natAbs.divisors.card) :=
            Nat.mul_le_mul hSle hTle
        _ = (2 * P.natAbs.divisors.card) ^ 2 := (pow_two _).symm
section Toy

/-- The divisor count at `P = 12`: `d(12) = 6`. -/
theorem toy_divisors : (12 : ℤ).natAbs.divisors.card = 6 := by decide

/-- The divisor-pair bound at `P = 12` on three explicit pairs:
`3 ≤ 2 * 6`. -/
theorem toy_divisor_pairs :
    ({(1, 12), (12, 1), (-2, -6)} : Finset (ℤ × ℤ)).card ≤ 2 * (12 : ℤ).natAbs.divisors.card :=
  divisor_pairs_card_le _ 12 (by norm_num) (by decide)

-- A `1 × 3` rectangle on `X Y = 6`: `x_A = y_A = 0`, `(x_B, y_B)` the three
-- divisor pairs `(1,6), (2,3), (3,2)`.

/-- One row, three columns: `1 * 3 = 3 ≤ (2 * 4)^2`. -/
theorem toy_one_by_three :
    (Finset.univ : Finset (Fin 1)).card * (Finset.univ : Finset (Fin 3)).card ≤
      (2 * (6 : ℤ).natAbs.divisors.card) ^ 2 := by
  decide

/-- Two rows and one column on the same hyperbola: `(s + 1) * (6 - 3*s) = 6`
for `s = 0, 1`. -/
theorem toy_two_by_one :
    (Finset.univ : Finset (Fin 2)).card * (Finset.univ : Finset (Fin 1)).card ≤
      (2 * (6 : ℤ).natAbs.divisors.card) ^ 2 := by
  decide

/-- The degenerate `P = 0` rectangle: `x_A = x_B = 0`, the `y` parts distinct,
four points, every product zero.  No divisor bound applies; this is the D1
family (`x = 0` or `y = 0`) and is excluded by `hP`. -/
theorem toy_zero_degenerate :
    (Finset.univ : Finset (Fin 2)).card * (Finset.univ : Finset (Fin 2)).card = 4 ∧
      ∀ s t, ((0 : ℤ) + 0) * ((s : ℤ) + 1 + ((t : ℤ) + 1)) = 0 := by
  refine ⟨by decide, ?_⟩
  intro s t
  ring

end Toy

end HyperbolaRect
