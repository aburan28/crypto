/-
  Rectangle counting lemma for the support/size obstruction.

  A chunk of gates in a multiply-accumulate network is a finite set of cells
  `(block, i, j)`: block `< k`, row index `i` (operand-1 bit), column index `j`
  (operand-2 bit).  If every cell uses only rows from `X` and columns from `Y`,
  then

      |C| <= k * |X| * |Y|        and        4 |C| <= k (|X| + |Y|)^2.

  With support `s = |X| + |Y|` this is `|C| <= k s^2 / 4`, the bound used to
  show that a side with `>= n/3` gates needs support `>= 2 sqrt(n/(3k))`.
-/

import Mathlib

open Finset

namespace Obstruction

/-- Counting step: cells with block index `< k` and coordinates in `X × Y`
number at most `k * |X| * |Y|`. -/
theorem card_cells_le (k : Nat) (X Y : Finset Nat) (C : Finset (Nat × Nat × Nat))
    (hblk : ∀ p ∈ C, p.1 < k) (hX : ∀ p ∈ C, p.2.1 ∈ X)
    (hY : ∀ p ∈ C, p.2.2 ∈ Y) : C.card ≤ k * X.card * Y.card := by
  have hsub : C ⊆ (Finset.range k) ×ˢ (X ×ˢ Y) := by
    intro p hp
    simp only [mem_product, mem_range]
    exact ⟨hblk p hp, hX p hp, hY p hp⟩
  calc
    C.card ≤ ((Finset.range k) ×ˢ (X ×ˢ Y)).card := card_le_card hsub
    _ = k * X.card * Y.card := by
        rw [Finset.card_product, Finset.card_product, Finset.card_range]
        ring

/-- AM–GM: `4xy <= (x + y)^2`. -/
theorem amgm (x y : Nat) : 4 * (x * y) ≤ (x + y) ^ 2 := by
  have h : (4 : Int) * ((x : Int) * (y : Int)) ≤ ((x : Int) + (y : Int)) ^ 2 := by
    nlinarith [sq_nonneg ((x : Int) - (y : Int))]
  exact_mod_cast h

/-- Rectangle bound: `4 |C| <= k (|X| + |Y|)^2`. -/
theorem rectangle (k : Nat) (X Y : Finset Nat) (C : Finset (Nat × Nat × Nat))
    (hblk : ∀ p ∈ C, p.1 < k) (hX : ∀ p ∈ C, p.2.1 ∈ X)
    (hY : ∀ p ∈ C, p.2.2 ∈ Y) :
    4 * C.card ≤ k * (X.card + Y.card) ^ 2 := by
  have h1 : C.card ≤ k * X.card * Y.card := card_cells_le k X Y C hblk hX hY
  have h2 : 4 * (X.card * Y.card) ≤ (X.card + Y.card) ^ 2 := amgm _ _
  calc
    4 * C.card ≤ 4 * (k * X.card * Y.card) := Nat.mul_le_mul_left 4 h1
    _ = k * (4 * (X.card * Y.card)) := by ring
    _ ≤ k * (X.card + Y.card) ^ 2 := Nat.mul_le_mul_left k h2

end Obstruction
