/-
  D2PrimeModel.lean — the D2' input fibre at the model level.

  `D2Prime.lean` bounds the residue count of a constant-quotient cube,
  `#{(a,b) : (x₀+a)(y₀+b) ≡ c + qp (mod 2^l)} ≤ (l+2)·2^(l−1)`, and
  `D2Model.lean` puts the high free bits back for D2.  This file does the same
  for D2': the high parts are multiples of `2^l`, so they do not touch
  `(x y − q p) mod 2^l` either, and each low pair carries `Hx·Hy` points.

  Proved here:

    * `d2prime_model_le` — on the cube `x = x₀ + a + 2^l ξ`,
      `y = y₀ + b + 2^l η`, with `q p ≤ (x₀+a)(y₀+b)` on the low pairs (true
      on a constant-quotient cube), the fibre of `(x y − q p) mod 2^l = c` is
      at most `Hx · Hy · (l+2) · 2^(l−1)`.
    * Toys: `l = 2`, `Hx = Hy = 2`, `S_A = S_B = {0}`, `q = 1`, `p = 7`,
      `x₀ = 2`, `y₀ = 4`: the four points give `x y = 8, 16, 24, 48`, all
      `(x y − 7) ≡ 1 (mod 4)`; the fibre is `4`, the bound `32`.

  What this gives.  For the D2' (constant-quotient) family the model link's
  input fibre is at most `2^(#high free) · (l+2) · 2^(l−1)` at every
  separator restriction — the chain's `hfib` hypothesis for D2' rows, matching
  the D2 statement of section 38.  The theorem itself is arithmetic (a `q`
  with `q p` below the low products); on a constant-quotient cube `q` is the
  quotient and `x y − q p` is `z`.

  Imports `D2Prime` and `D2Model`.  Audit: see d2prime_model_audit.log
  (standard axioms, no sorryAx).
-/

import D2Prime
import D2Model

open Classical

namespace D2PrimeModel

open D2Model D2Prime

/-- The D2' pattern of a cube point: `(x y − q p) mod 2^l`. -/
def patP (p l q x0 y0 : ℕ) (pt : (ℕ × ℕ) × (ℕ × ℕ)) : ℕ :=
  (((x0 + pt.2.1 + 2 ^ l * pt.1.1) * (y0 + pt.2.2 + 2 ^ l * pt.1.2) - q * p) % 2 ^ l)

/-- **The D2' model-level fibre.**  With `q p` at most the low products: the
fibre of `(x y − q p) mod 2^l` is at most `Hx · Hy · (l+2) · 2^(l−1)`. -/
theorem d2prime_model_le {p l q c x0 y0 Hx Hy : ℕ} (hl : 1 ≤ l)
    (SA SB : Finset ℕ) (hSA : ∀ a ∈ SA, a < 2 ^ l) (hSB : ∀ b ∈ SB, b < 2 ^ l)
    (hc : c < 2 ^ l)
    (hgeLow : ∀ a ∈ SA, ∀ b ∈ SB, q * p ≤ (x0 + a) * (y0 + b)) :
    (cube Hx Hy SA SB |>.filter (fun pt => patP p l q x0 y0 pt = c)).card
      ≤ Hx * Hy * ((l + 2) * 2 ^ (l - 1)) := by
  classical
  -- the pattern depends only on the low parts
  have hpred : ∀ pt ∈ cube Hx Hy SA SB,
      (patP p l q x0 y0 pt = c)
        ↔ ((x0 + pt.2.1) * (y0 + pt.2.2) - q * p) % 2 ^ l = c := by
    intro pt hpt
    have hmem' : pt ∈ (Finset.range Hx ×ˢ Finset.range Hy) ×ˢ (SA ×ˢ SB) := by
      simpa [cube] using hpt
    obtain ⟨-, h2⟩ := Finset.mem_product.mp hmem'
    obtain ⟨ha, hb⟩ := Finset.mem_product.mp h2
    set A := x0 + pt.2.1 with hA
    set B := y0 + pt.2.2 with hB
    set K := pt.1.1 * B + (A + pt.1.1 * 2 ^ l) * pt.1.2 with hK
    have hX : (x0 + pt.2.1 + 2 ^ l * pt.1.1) * (y0 + pt.2.2 + 2 ^ l * pt.1.2)
        = A * B + K * 2 ^ l := by
      rw [hA, hB, hK]
      ring
    have hAB : q * p ≤ A * B := hgeLow pt.2.1 ha pt.2.2 hb
    unfold patP
    rw [hX]
    have hsub : A * B + K * 2 ^ l - q * p = (A * B - q * p) + K * 2 ^ l := by omega
    rw [hsub, Nat.add_mul_mod_self_right]
  -- the fibre sits inside the high product times the low fibre
  have hsub : (cube Hx Hy SA SB |>.filter (fun pt => patP p l q x0 y0 pt = c))
      ⊆ (Finset.range Hx ×ˢ Finset.range Hy) ×ˢ
          ((SA ×ˢ SB) |>.filter (fun r => ((x0 + r.1) * (y0 + r.2) - q * p) % 2 ^ l = c)) := by
    intro pt hpt
    obtain ⟨hmem, hP⟩ := Finset.mem_filter.mp hpt
    have hcube : pt ∈ cube Hx Hy SA SB := hmem
    unfold cube at hmem
    obtain ⟨h1, h2⟩ := Finset.mem_product.mp hmem
    exact Finset.mem_product.mpr ⟨h1, Finset.mem_filter.mpr ⟨h2, (hpred pt hcube).mp hP⟩⟩
  have hcard : (cube Hx Hy SA SB |>.filter (fun pt => patP p l q x0 y0 pt = c)).card
      ≤ Hx * Hy * (((SA ×ˢ SB) |>.filter
          (fun r => ((x0 + r.1) * (y0 + r.2) - q * p) % 2 ^ l = c)).card) := by
    have := Finset.card_le_card hsub
    rwa [Finset.card_product, Finset.card_product, Finset.card_range, Finset.card_range] at this
  refine hcard.trans (Nat.mul_le_mul_left _ ?_)
  exact d2prime_residue_le (p := p) (l := l) (q := q) (c := c) (x0 := x0) (y0 := y0) hl
    SA SB hSA hSB hgeLow hc

/-! ## Toys -/

/-- `l = 2`, `Hx = Hy = 2`, `S_A = S_B = {0}`, `q = 1`, `p = 7`,
`x₀ = 2`, `y₀ = 4`: `x y = 8, 16, 24, 48`, all `≡ 1 (mod 4)` after `−7`;
four points. -/
theorem toy_fibre :
    (cube 2 2 {0} {0} |>.filter (fun pt => patP 7 2 1 2 4 pt = 1)).card = 4 := by
  decide

/-- The same against the bound `2·2·(2+2)·2^1 = 32`. -/
theorem toy_bound :
    (cube 2 2 {0} {0} |>.filter (fun pt => patP 7 2 1 2 4 pt = 1)).card
      ≤ 2 * 2 * ((2 + 2) * 2 ^ (2 - 1)) := by
  refine d2prime_model_le (p := 7) (l := 2) (q := 1) (c := 1) (x0 := 2) (y0 := 4)
    (Hx := 2) (Hy := 2) (by norm_num) {0} {0} ?_ ?_ (by norm_num) ?_
  · intro a ha
    rw [Finset.mem_singleton] at ha
    subst ha
    norm_num
  · intro b hb
    rw [Finset.mem_singleton] at hb
    subst hb
    norm_num
  · intro a ha b hb
    rw [Finset.mem_singleton] at ha hb
    subst ha hb
    norm_num

end D2PrimeModel
