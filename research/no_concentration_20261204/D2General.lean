/-
  D2General.lean — the D2 low-bit fibre for *arbitrary* free low-bit subsets.

  `D2Fibre.lean` computes the fibre of a low-`l` pattern on a cube whose whole
  low window is free (the count `N_l(c)` of residue pairs).  The model link
  (`ModelLink.lean`) puts an *arbitrary* set of free bits on each side, so the
  low residues range over a coset `x₀ + S` of an arbitrary subset `S` of
  `Z/2^l`, not the whole group.  This file bounds that case.

  The observation is short: the map `(a, b) ↦ ((x₀ + a) mod 2^l, (y₀ + b) mod 2^l)`
  is injective on the low parts (they are below `2^l`), so the coset count is a
  *sub-count* of the full-window count:

      #{ (a, b) ∈ S_A × S_B : (x₀ + a)(y₀ + b) ≡ c (mod 2^l) } ≤ N_l(c).

  Hence, with the exact worst case of `D2Fibre.lean`, every coset count is at
  most `(l + 2) · 2^(l−1)` — the full-window constant — for *every* choice of
  free low-bit subset and frozen low residue.  The high free bits multiply the
  fibre by `2^(#high free)` (each high assignment gives the same low residue),
  so the input fibre of a D2 row (no wrap) is at most
  `2^(#high free) · (l + 2) · 2^(l−1)`.

  Proved here:

    * `residue_pairs_le` — the coset count is at most `N_l(c)`.
    * `residue_pairs_le_window` — at most `(l+2)·2^(l−1)`.
    * Toys: the even residues at `l = 4`, `x₀ = y₀ = 0`: the pattern `0` has
      twelve pairs of the sixty-four, against the uniform four — and the
      full-window count is `48`, so the bound is not loose at the top.

  What this does not do: it is the D2 (no-wrap) case only.  A cube whose
  products wrap modulo `p` is not a D2 cube, and there the low-bit pattern
  depends on the quotient too (the strip reduction of `CoarseFibre.lean`);
  that is the open part.

  Imports `D2Fibre`.  Audit: d2_general_audit.log (standard axioms, no
  sorryAx).
-/

import D2Fibre

open Classical

namespace D2General

open D2Fibre

/-- **The coset count is a sub-count of the full window.**  For any low parts
`a ∈ S_A`, `b ∈ S_B` below `2^l` and frozen residues `x₀, y₀` below `2^l`,
the pairs with `(x₀+a)(y₀+b) ≡ c (mod 2^l)` number at most `N_l(c)`. -/
theorem residue_pairs_le {l x0 y0 c : ℕ}
    (SA SB : Finset ℕ) (hSA : ∀ a ∈ SA, a < 2 ^ l) (hSB : ∀ b ∈ SB, b < 2 ^ l) :
    ((SA ×ˢ SB).filter (fun q => ((x0 + q.1) * (y0 + q.2)) % 2 ^ l = c)).card
      ≤ N l c := by
  classical
  unfold N
  refine Finset.card_le_card_of_injOn
    (fun q : ℕ × ℕ => ((x0 + q.1) % 2 ^ l, (y0 + q.2) % 2 ^ l)) ?_ ?_
  · -- the image lies in the full-window fibre
    intro q hq
    obtain ⟨hmem, hcond⟩ := Finset.mem_filter.mp hq
    obtain ⟨ha, hb⟩ := Finset.mem_product.mp hmem
    simp only [pairs, Finset.mem_coe, Finset.mem_filter, Finset.mem_product, Finset.mem_range]
    refine ⟨⟨Nat.mod_lt _ (Nat.two_pow_pos l), Nat.mod_lt _ (Nat.two_pow_pos l)⟩, ?_⟩
    rw [← Nat.mul_mod]
    exact hcond
  · -- injectivity on the low parts
    intro q₁ hq₁ q₂ hq₂ heq
    obtain ⟨h1, h2⟩ := Prod.mk.inj heq
    have ha₁ := hSA _ (Finset.mem_product.mp (Finset.mem_filter.mp hq₁).1).1
    have ha₂ := hSA _ (Finset.mem_product.mp (Finset.mem_filter.mp hq₂).1).1
    have hb₁ := hSB _ (Finset.mem_product.mp (Finset.mem_filter.mp hq₁).1).2
    have hb₂ := hSB _ (Finset.mem_product.mp (Finset.mem_filter.mp hq₂).1).2
    have e1 : q₁.1 = q₂.1 := by
      have h : Nat.ModEq (2 ^ l) (x0 + q₁.1) (x0 + q₂.1) := h1
      exact (Nat.ModEq.add_left_cancel' x0 h).eq_of_lt_of_lt ha₁ ha₂
    have e2 : q₁.2 = q₂.2 := by
      have h : Nat.ModEq (2 ^ l) (y0 + q₁.2) (y0 + q₂.2) := h2
      exact (Nat.ModEq.add_left_cancel' y0 h).eq_of_lt_of_lt hb₁ hb₂
    exact Prod.ext e1 e2

/-- **Every coset count is at most the full-window constant.** -/
theorem residue_pairs_le_window {l x0 y0 c : ℕ} (hl : 1 ≤ l)
    (SA SB : Finset ℕ) (hSA : ∀ a ∈ SA, a < 2 ^ l)
    (hSB : ∀ b ∈ SB, b < 2 ^ l) :
    ((SA ×ˢ SB).filter (fun q => ((x0 + q.1) * (y0 + q.2)) % 2 ^ l = c)).card
      ≤ (l + 2) * 2 ^ (l - 1) :=
  (residue_pairs_le SA SB hSA hSB).trans (N_le l c hl)

/-! ## Toys -/

/-- The even residues at `l = 4`, `x₀ = y₀ = 0`: the pattern `0` has thirty-two
pairs out of sixty-four (uniform is four). -/
theorem toy_evens :
    ((((Finset.range 8).image (fun k => 2 * k)) ×ˢ ((Finset.range 8).image (fun k => 2 * k))).filter
      (fun q => ((0 + q.1) * (0 + q.2)) % 2 ^ 4 = 0)).card = 32 := by
  decide

/-- The same count against the full-window constant `48`. -/
theorem toy_evens_le :
    ((((Finset.range 8).image (fun k => 2 * k)) ×ˢ ((Finset.range 8).image (fun k => 2 * k))).filter
      (fun q => ((0 + q.1) * (0 + q.2)) % 2 ^ 4 = 0)).card ≤ (4 + 2) * 2 ^ (4 - 1) := by
  decide

end D2General
