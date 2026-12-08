/-
  D2Model.lean — the D2 input fibre at the model level: high parts multiply.

  `D2General.lean` bounds the D2 residue count over arbitrary low-bit subsets:
  `#{(a,b) : (x₀+a)(y₀+b) ≡ c (mod 2^l)} ≤ N_l(c) ≤ (l+2)·2^(l−1)`.  The
  model link's cube also has *high* free bits, `x = x₀ + a + 2^l·ξ`,
  `y = y₀ + b + 2^l·η`.  Those do not affect the low residue, so each low
  pair carries `Hx·Hy` high assignments and the fibre is `Hx·Hy` copies of
  the residue count.

  Proved here:

    * `d2_model_le` — on the cube `{x₀ + a + 2^l ξ} × {y₀ + b + 2^l η}`
      (`a ∈ S_A`, `b ∈ S_B`, `ξ < Hx`, `η < Hy`, all products below `p`), the
      fibre of the low-`l` pattern `c` is at most
      `Hx · Hy · (l+2) · 2^(l−1)`.
    * Toys: `l = 2`, `Hx = Hy = 2`, `S_A = S_B = {0}`: four points, all in
      the low class `0`; the bound is `2·2·(2+2)·2^1 = 32`.

  What this gives.  For the D2 (no-wrap) family, the model link's input fibre
  is at most `2^(#high free) · (l+2) · 2^(l−1)` at *every* separator
  restriction — the chain's `hfib` hypothesis for the D2 rows.  What it does
  not do: the wrap case, where the quotient varies and the pattern is a union
  of strips.

  Imports `D2General`.  Audit: see d2_model_audit.log (standard axioms, no
  sorryAx).
-/

import D2General

open Classical

namespace D2Model

open D2General

/-- The D2 cube with high parts, as a set of `((ξ,η),(a,b))`. -/
def cube (Hx Hy : ℕ) (SA SB : Finset ℕ) : Finset ((ℕ × ℕ) × (ℕ × ℕ)) :=
  (Finset.range Hx ×ˢ Finset.range Hy) ×ˢ (SA ×ˢ SB)

/-- The low-`l` pattern of the point `((ξ,η),(a,b))`. -/
def pat (p l x0 y0 : ℕ) (q : (ℕ × ℕ) × (ℕ × ℕ)) : ℕ :=
  (((x0 + q.2.1 + 2 ^ l * q.1.1) * (y0 + q.2.2 + 2 ^ l * q.1.2)) % p) % 2 ^ l

/-- **The D2 model-level fibre.**  `x = x₀ + a + 2^l ξ`, `y = y₀ + b + 2^l η`,
`a ∈ S_A`, `b ∈ S_B` (residues below `2^l`), `ξ < Hx`, `η < Hy`, products
below `p`: the low-`l` fibre is at most `Hx · Hy · (l+2) · 2^(l−1)`. -/
theorem d2_model_le {p l x0 y0 c Hx Hy : ℕ} (hl : 1 ≤ l)
    (SA SB : Finset ℕ) (hSA : ∀ a ∈ SA, a < 2 ^ l) (hSB : ∀ b ∈ SB, b < 2 ^ l)
    (hsmall : ∀ q ∈ cube Hx Hy SA SB,
      (x0 + q.2.1 + 2 ^ l * q.1.1) * (y0 + q.2.2 + 2 ^ l * q.1.2) < p) :
    (cube Hx Hy SA SB |>.filter (fun q => pat p l x0 y0 q = c)).card
      ≤ Hx * Hy * ((l + 2) * 2 ^ (l - 1)) := by
  classical
  -- the pattern depends only on the low parts
  have hpred : ∀ q ∈ cube Hx Hy SA SB,
      (pat p l x0 y0 q = c) ↔ ((x0 + q.2.1) * (y0 + q.2.2)) % 2 ^ l = c := by
    intro q hq
    have hlt := hsmall q hq
    unfold pat
    rw [Nat.mod_eq_of_lt hlt]
    have e1 : x0 + q.2.1 + 2 ^ l * q.1.1 = (x0 + q.2.1) + q.1.1 * 2 ^ l := by ring
    have e2 : y0 + q.2.2 + 2 ^ l * q.1.2 = (y0 + q.2.2) + q.1.2 * 2 ^ l := by ring
    rw [e1, e2]
    have hprod : ((x0 + q.2.1) + q.1.1 * 2 ^ l) * ((y0 + q.2.2) + q.1.2 * 2 ^ l)
        = (x0 + q.2.1) * (y0 + q.2.2)
          + ((q.1.1 * (y0 + q.2.2) + q.1.2 * (x0 + q.2.1)
              + q.1.1 * q.1.2 * 2 ^ l) * 2 ^ l) := by ring
    rw [hprod, Nat.add_mul_mod_self_right]
  -- the fibre sits inside the high product times the low fibre
  have hsub : (cube Hx Hy SA SB |>.filter (fun q => pat p l x0 y0 q = c))
      ⊆ (Finset.range Hx ×ˢ Finset.range Hy) ×ˢ
          ((SA ×ˢ SB) |>.filter (fun q => ((x0 + q.1) * (y0 + q.2)) % 2 ^ l = c)) := by
    intro q hq
    obtain ⟨hmem, hP⟩ := Finset.mem_filter.mp hq
    unfold cube at hmem
    obtain ⟨h1, h2⟩ := Finset.mem_product.mp hmem
    exact Finset.mem_product.mpr ⟨h1, Finset.mem_filter.mpr ⟨h2, (hpred q hmem).mp hP⟩⟩
  have hcard : (cube Hx Hy SA SB |>.filter (fun q => pat p l x0 y0 q = c)).card
      ≤ Hx * Hy * (((SA ×ˢ SB) |>.filter
          (fun q => ((x0 + q.1) * (y0 + q.2)) % 2 ^ l = c)).card) := by
    have := Finset.card_le_card hsub
    rwa [Finset.card_product, Finset.card_product, Finset.card_range, Finset.card_range] at this
  exact hcard.trans (Nat.mul_le_mul_left _ (residue_pairs_le_window hl SA SB hSA hSB))

/-! ## Toys -/

/-- `l = 2`, `Hx = Hy = 2`, `S_A = S_B = {0}`, `x₀ = y₀ = 0`: the four points
`(ξ,η) ∈ {0,1}²` with `a = b = 0`, all in the low class `0`. -/
theorem toy_fibre :
    (cube 2 2 {0} {0} |>.filter (fun q => pat 17 2 0 0 q = 0)).card = 4 := by
  decide

/-- The same against the bound `2·2·(2+2)·2^1 = 32`. -/
theorem toy_bound :
    (cube 2 2 {0} {0} |>.filter (fun q => pat 17 2 0 0 q = 0)).card
      ≤ 2 * 2 * ((2 + 2) * 2 ^ (2 - 1)) := by
  refine d2_model_le (p := 17) (l := 2) (x0 := 0) (y0 := 0) (c := 0)
    (Hx := 2) (Hy := 2) (by norm_num) {0} {0} ?_ ?_ ?_
  · intro a ha
    rw [Finset.mem_singleton] at ha
    subst ha
    norm_num
  · intro b hb
    rw [Finset.mem_singleton] at hb
    subst hb
    norm_num
  · intro q hq
    unfold cube at hq
    obtain ⟨h1, h2⟩ := Finset.mem_product.mp hq
    obtain ⟨hξ, hη⟩ := Finset.mem_product.mp h1
    obtain ⟨ha, hb⟩ := Finset.mem_product.mp h2
    rw [Finset.mem_singleton] at ha hb
    rw [Finset.mem_range] at hξ hη
    rw [ha, hb]
    interval_cases q.1.1 <;> interval_cases q.1.2 <;> norm_num

end D2Model
