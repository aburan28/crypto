/-
  RowCounts.lean — the exceptional-row counts of the rectangle dispatch, in
  the input-bit model.

  In the split of `research/no_concentration_20261204/` README section 2 the
  rows of a rectangle are the assignments to the A-side input bits `I_A`; a
  row fixes an operand when all `b` bits of that operand lie in `I_A`.  The
  rows that are exceptional (an operand in `{0} ∪ {±2^j}`, the D1/D3 rows of
  section 16) are at most `(2b + 1) · 2^(b − d)` of them, `d = 2b − |I_A|`
  the number of free bits.  Section 16 recorded this and said "not
  formalised: the counts `R`, `R'`".  This file formalises the count.

  The model.  The input positions are `Pos b = Fin b ⊕ Fin b` (the x- and
  y-bits); `I_A` is the set of positions the rows assign; a row is a
  function `I_A → Bool`; `sel` reads off the value of a chosen family of `b`
  positions (the x-bits, or the y-bits, or any injective `Fin b → Pos b`
  with image in `I_A`).

  Proved here:

    * `sel_testBit` — the read-off value's bits are the row's values.
    * `fiber_card_le` — for every value `v`, the rows with `sel r = v`
      number at most `2^(|I_A| − b)`.
    * `exceptional_rows_le` — the rows with `sel r ∈ E` number at most
      `|E| · 2^(|I_A| − b)`.
    * `exceptional_times_le` — with `F = 2^(2b − |I_A|)`: `R · F ≤
      (2b + 1) · 2^b` for `|E| ≤ 2b + 1`, `b ≤ |I_A| ≤ 2b` — the `R · F` of
      section 16 and the `hRF` of
      `RectangleExcept.rectangle_bound_of_fibres_with_row_exceptions`.
    * `not_both_fixed` — with fewer than `2b` positions the rows cannot fix
      both operands: "for `d ≥ 1` at most one operand is fixed".
    * Toys: `b = 2`, all four positions in `I_A`: the rows with `x = 0` are
      four; the exceptional set `{0,1,2}` counts twelve rows.

  What this does not do.  It counts rows, not completions; the fibre bound on
  the completing set is the separate (open) model link from
  `D2Fibre`/`D4Fibre` to the split model.

  Audit: see row_counts_audit.log (standard axioms, no sorryAx).
-/

import Mathlib

open Classical

namespace RowCounts

variable {b : ℕ}

/-- The input positions: the `b` bits of `x` and the `b` bits of `y`. -/
abbrev Pos (b : ℕ) := Fin b ⊕ Fin b

/-- The `i`-th x-bit position. -/
def xpos (i : Fin b) : Pos b := Sum.inl i

/-- The `j`-th y-bit position. -/
def ypos (j : Fin b) : Pos b := Sum.inr j

/-- A row: an assignment to the A-side input positions. -/
abbrev Row (IA : Finset (Pos b)) := {p // p ∈ IA} → Bool

/-- The value of a chosen family of `b` positions on a row. -/
def sel {IA : Finset (Pos b)} {f : Fin b → Pos b} (hin : ∀ i, f i ∈ IA) (r : Row IA) : ℕ :=
  Nat.ofBits (fun i : Fin b => r ⟨f i, hin i⟩)

/-- The positions of `I_A` outside the image of `f`: the free part of a row. -/
def freeSet (IA : Finset (Pos b)) (f : Fin b → Pos b) : Finset (Pos b) :=
  IA \ Finset.image f (Finset.univ : Finset (Fin b))

/-- The assignments to the free part. -/
abbrev FreeRow (IA : Finset (Pos b)) (f : Fin b → Pos b) :=
  {p : Pos b // p ∈ freeSet IA f} → Bool

/-- The read-off bits are the row's values. -/
theorem sel_testBit {IA : Finset (Pos b)} {f : Fin b → Pos b} (hin : ∀ i, f i ∈ IA)
    (r : Row IA) (i : Fin b) : (sel hin r).testBit i = r ⟨f i, hin i⟩ := by
  unfold sel
  rw [Nat.testBit_ofBits]
  simp

/-- **Fiber bound.**  A row with a fixed value of `sel` is determined by its
values on the free part; hence at most `2^(|I_A|−b)` rows share a value. -/
theorem fiber_card_le {IA : Finset (Pos b)} {f : Fin b → Pos b}
    (hf : Function.Injective f) (hin : ∀ i, f i ∈ IA) (v : ℕ) :
    (Finset.univ.filter (fun r : Row IA => sel hin r = v)).card ≤ 2 ^ (IA.card - b) := by
  classical
  rw [← Fintype.card_subtype (fun r : Row IA => sel hin r = v)]
  have hinj : Function.Injective
      (fun (r : {r : Row IA // sel hin r = v}) (q : {p : Pos b // p ∈ freeSet IA f}) =>
        r.val ⟨q.val, (Finset.mem_sdiff.mp q.property).1⟩) := by
    intro r₁ r₂ h
    have hval : ∀ (r : {r : Row IA // sel hin r = v}), sel hin r.val = v := fun r => r.property
    apply Subtype.ext
    funext p
    by_cases hmem : p.val ∈ Finset.image f (Finset.univ : Finset (Fin b))
    · obtain ⟨i, -, hi⟩ := Finset.mem_image.mp hmem
      have hp : p = ⟨f i, hin i⟩ := Subtype.ext hi.symm
      have e1 : r₁.val p = (sel hin r₁.val).testBit i := by
        rw [sel_testBit hin r₁.val i]
        rw [hp]
      have e2 : r₂.val p = (sel hin r₂.val).testBit i := by
        rw [sel_testBit hin r₂.val i]
        rw [hp]
      rw [e1, e2, hval r₁, hval r₂]
    · have := congrFun h ⟨p.val, Finset.mem_sdiff.mpr ⟨p.property, hmem⟩⟩
      exact this
  have hcard : Fintype.card (FreeRow IA f) = 2 ^ (IA.card - b) := by
    rw [Fintype.card_fun, Fintype.card_bool]
    have hfree : Fintype.card {p : Pos b // p ∈ freeSet IA f} = (freeSet IA f).card :=
      Fintype.card_coe _
    rw [hfree]
    have himg : Finset.image f (Finset.univ : Finset (Fin b)) ⊆ IA := by
      intro p hp
      obtain ⟨i, -, rfl⟩ := Finset.mem_image.mp hp
      exact hin i
    have hcimg : (Finset.image f (Finset.univ : Finset (Fin b))).card = b := by
      rw [Finset.card_image_of_injective _ hf, Finset.card_univ, Fintype.card_fin]
    unfold freeSet
    rw [Finset.card_sdiff, Finset.inter_eq_left.mpr himg, hcimg]
  calc Fintype.card {r : Row IA // sel hin r = v}
      ≤ Fintype.card (FreeRow IA f) := Fintype.card_le_of_injective _ hinj
    _ = 2 ^ (IA.card - b) := hcard

/-- **Exceptional rows.**  The rows whose `sel` lies in a set `E` number at
most `|E| · 2^(|I_A|−b)`. -/
theorem exceptional_rows_le {IA : Finset (Pos b)} {f : Fin b → Pos b}
    (hf : Function.Injective f) (hin : ∀ i, f i ∈ IA) (E : Finset ℕ) :
    (Finset.univ.filter (fun r : Row IA => sel hin r ∈ E)).card
      ≤ E.card * 2 ^ (IA.card - b) := by
  classical
  have hsub : (Finset.univ.filter (fun r : Row IA => sel hin r ∈ E))
      ⊆ E.biUnion (fun v => Finset.univ.filter (fun r : Row IA => sel hin r = v)) := by
    intro r hr
    have hmem : sel hin r ∈ E := (Finset.mem_filter.mp hr).2
    exact Finset.mem_biUnion.mpr ⟨sel hin r, hmem, by
      rw [Finset.mem_filter]
      exact ⟨Finset.mem_univ _, rfl⟩⟩
  calc (Finset.univ.filter (fun r : Row IA => sel hin r ∈ E)).card
      ≤ (E.biUnion (fun v => Finset.univ.filter (fun r : Row IA => sel hin r = v))).card :=
        Finset.card_le_card hsub
    _ ≤ ∑ v ∈ E, (Finset.univ.filter (fun r : Row IA => sel hin r = v)).card :=
        Finset.card_biUnion_le
    _ ≤ ∑ _v ∈ E, 2 ^ (IA.card - b) :=
        Finset.sum_le_sum (fun v _ => fiber_card_le hf hin v)
    _ = E.card * 2 ^ (IA.card - b) := by simp

/-- **The section-16 product.**  With `F = 2^(2b − |I_A|)` the number of
assignments to the other input positions, `R · F ≤ (2b + 1) · 2^b`. -/
theorem exceptional_times_le {IA : Finset (Pos b)} {f : Fin b → Pos b}
    (hf : Function.Injective f) (hin : ∀ i, f i ∈ IA) (E : Finset ℕ)
    (hE : E.card ≤ 2 * b + 1) (hb : b ≤ IA.card) (h2 : IA.card ≤ 2 * b) :
    (Finset.univ.filter (fun r : Row IA => sel hin r ∈ E)).card * 2 ^ (2 * b - IA.card)
      ≤ (2 * b + 1) * 2 ^ b := by
  have h := exceptional_rows_le hf hin E
  have h1 : (Finset.univ.filter (fun r : Row IA => sel hin r ∈ E)).card
      * 2 ^ (2 * b - IA.card) ≤ (E.card * 2 ^ (IA.card - b)) * 2 ^ (2 * b - IA.card) :=
    Nat.mul_le_mul_right _ h
  have hsplit : 2 ^ (IA.card - b) * 2 ^ (2 * b - IA.card) = 2 ^ b := by
    rw [← pow_add]
    congr 1
    omega
  have h2' : (E.card * 2 ^ (IA.card - b)) * 2 ^ (2 * b - IA.card)
      = E.card * 2 ^ b := by
    rw [mul_assoc, hsplit]
  have h3 : E.card * 2 ^ b ≤ (2 * b + 1) * 2 ^ b := Nat.mul_le_mul_right _ hE
  calc (Finset.univ.filter (fun r : Row IA => sel hin r ∈ E)).card * 2 ^ (2 * b - IA.card)
      ≤ (E.card * 2 ^ (IA.card - b)) * 2 ^ (2 * b - IA.card) := h1
    _ = E.card * 2 ^ b := h2'
    _ ≤ (2 * b + 1) * 2 ^ b := h3

/-- The x-instance: the rows whose x-value lies in `E`. -/
theorem exceptional_rows_le_x {IA : Finset (Pos b)} (hin : ∀ i, xpos i ∈ IA) (E : Finset ℕ) :
    (Finset.univ.filter (fun r : Row IA => sel (f := xpos) hin r ∈ E)).card
      ≤ E.card * 2 ^ (IA.card - b) :=
  exceptional_rows_le (f := xpos) (fun _ _ h => Sum.inl.inj h) hin E

/-- The y-instance: the rows whose y-value lies in `E`. -/
theorem exceptional_rows_le_y {IA : Finset (Pos b)} (hin : ∀ j, ypos j ∈ IA) (E : Finset ℕ) :
    (Finset.univ.filter (fun r : Row IA => sel (f := ypos) hin r ∈ E)).card
      ≤ E.card * 2 ^ (IA.card - b) :=
  exceptional_rows_le (f := ypos) (fun _ _ h => Sum.inr.inj h) hin E

/-- **At most one operand is fixed when `d ≥ 1`** (section 16). -/
theorem not_both_fixed {IA : Finset (Pos b)} (hx : ∀ i, xpos i ∈ IA)
    (hy : ∀ j, ypos j ∈ IA) (hlt : IA.card < 2 * b) : False := by
  have hall : IA = Finset.univ := by
    apply Finset.eq_univ_of_forall
    intro p
    cases p with
    | inl i => exact hx i
    | inr j => exact hy j
  have hcard : IA.card = 2 * b := by
    rw [hall, Finset.card_univ, Fintype.card_sum, Fintype.card_fin]
    ring
  omega

/-! ## Toys -/

/-- `b = 2`, all four positions in `I_A`: the rows with `x = 0` are `2^2 = 4`. -/
theorem toy_x_zero :
    (Finset.univ.filter (fun r : Row (Finset.univ : Finset (Pos 2)) =>
      sel (f := xpos) (by intro i; exact Finset.mem_univ _) r = 0)).card = 4 := by
  decide

/-- The fiber bound at `b = 2` for the value `3`. -/
theorem toy_fiber :
    (Finset.univ.filter (fun r : Row (Finset.univ : Finset (Pos 2)) =>
      sel (f := xpos) (by intro i; exact Finset.mem_univ _) r = 3)).card ≤ 4 := by
  decide

/-- The exceptional set `{0, 1, 2}`: twelve rows at most, and exactly twelve. -/
theorem toy_product :
    (Finset.univ.filter (fun r : Row (Finset.univ : Finset (Pos 2)) =>
      sel (f := xpos) (by intro i; exact Finset.mem_univ _) r ∈ ({0, 1, 2} : Finset ℕ))).card
      * 2 ^ (2 * 2 - 4) ≤ (2 * 2 + 1) * 2 ^ 2 := by
  decide

end RowCounts
