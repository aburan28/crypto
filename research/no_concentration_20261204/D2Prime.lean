/-
  D2Prime.lean — the D2' family (constant quotient) has the D2 low-bit count.

  README section 5 lists, besides D2, the family

      D2' : the quotient q = ⌊x y / p⌋ is constant on the cube.

  On such a cube `z = x y mod p = x y − q p` is an integer identity, so the
  low-`l` pattern of `z` is the low-`l` pattern of `x y` **shifted by `q p`**:

      (x y − q p) ≡ c (mod 2^l)   ⟺   x y ≡ c + q p (mod 2^l).

  So the D2' low-bit fibre is exactly a D2 low-bit count at the shifted
  class `c' = (c + q p) mod 2^l`, and `D2General.lean` bounds it by the
  full-window constant for *any* free low-bit subsets:

      fibre ≤ (l + 2) · 2^(l−1).

  Proved here:

    * `d2prime_residue_le` — the residue-level statement, with the constant
      quotient entering only through `q p ≤ x y` (which holds on a D2' cube).
    * `d2prime_shift` — the congruence: `x y − q p ≡ c (mod 2^l)` iff
      `x y ≡ c + q p (mod 2^l)`.
    * Toys: `p = 7`, `q = 1`, `x ∈ {2}`, `y ∈ {4, 6}`: products `8, 12` in
      `[7, 14)`, `z = 1, 5`, both odd — the class `1` has fibre `2`, and the
      bound `(1+2)·2^0 = 3`.

  What this shows.  D2' costs the same as D2 at the low bits — no new
  mechanism.  What it does not do: a cube on which the quotient takes
  *several* values (`q ≡ r mod 2^l` over a range of strips) is not a D2'
  cube, and that — the general wrap case — is the open one.

  Imports `D2General`.  Audit: see d2prime_audit.log (standard axioms, no
  sorryAx).
-/

import D2General

open Classical

namespace D2Prime

open D2General

/-- **The shift identity.**  `x y − q p ≡ c (mod 2^l)` iff
`x y ≡ c + q p (mod 2^l)`, for `q p ≤ x y`. -/
theorem d2prime_shift {m qp A c : ℕ} (h : qp ≤ A) (hc : c < m) :
    ((A - qp) % m = c) ↔ (A % m = (c + qp) % m) := by
  constructor
  · intro hA
    have hm : Nat.ModEq m (A - qp) c := by
      rw [Nat.ModEq, Nat.mod_eq_of_lt hc]
      exact hA
    have h1 : Nat.ModEq m ((A - qp) + qp) (c + qp) := hm.add (Nat.ModEq.refl qp)
    rw [Nat.sub_add_cancel h] at h1
    exact h1
  · intro hA
    have hm : Nat.ModEq m A (c + qp) := hA
    have h1 : Nat.ModEq m ((A - qp) + qp) (c + qp) := by
      rwa [Nat.sub_add_cancel h]
    have h2 : Nat.ModEq m (A - qp) c := Nat.ModEq.add_right_cancel' qp h1
    rwa [Nat.ModEq, Nat.mod_eq_of_lt hc] at h2

/-- **The D2' residue-level fibre.**  On a cube of low parts `S_A × S_B` with
`q p ≤ x y` throughout, the low-`l` fibre of `z = x y − q p` is at most
`(l+2) · 2^(l−1)`. -/
theorem d2prime_residue_le {p l q c x0 y0 : ℕ} (hl : 1 ≤ l)
    (SA SB : Finset ℕ) (hSA : ∀ a ∈ SA, a < 2 ^ l) (hSB : ∀ b ∈ SB, b < 2 ^ l)
    (hge : ∀ a ∈ SA, ∀ b ∈ SB, q * p ≤ (x0 + a) * (y0 + b)) (hc : c < 2 ^ l) :
    ((SA ×ˢ SB).filter (fun t => ((x0 + t.1) * (y0 + t.2) - q * p) % 2 ^ l = c)).card
      ≤ (l + 2) * 2 ^ (l - 1) := by
  classical
  have hfilter : ((SA ×ˢ SB).filter
        (fun t => ((x0 + t.1) * (y0 + t.2) - q * p) % 2 ^ l = c))
      = ((SA ×ˢ SB).filter
        (fun t => ((x0 + t.1) * (y0 + t.2)) % 2 ^ l = (c + q * p) % 2 ^ l)) := by
    apply Finset.filter_congr
    intro t ht
    obtain ⟨ha, hb⟩ := Finset.mem_product.mp ht
    exact d2prime_shift (hge t.1 ha t.2 hb) hc
  rw [hfilter]
  exact residue_pairs_le_window hl SA SB hSA hSB

/-! ## Toys -/

/-- `p = 7`, `q = 1`, `x ∈ {2}`, `y ∈ {4, 6}`: products `8, 12` in `[7, 14)`,
`z = 1, 5`, both `≡ 1 (mod 4)` — the class `1` has fibre `2`. -/
theorem toy_fibre :
    ((({0} : Finset ℕ) ×ˢ ({0, 2} : Finset ℕ)).filter
      (fun t => ((2 + t.1) * (4 + t.2) - 1 * 7) % 2 ^ 2 = 1)).card = 2 := by
  decide

/-- The same against the bound `(2+2)·2^1 = 8`. -/
theorem toy_bound :
    ((({0} : Finset ℕ) ×ˢ ({0, 2} : Finset ℕ)).filter
      (fun t => ((2 + t.1) * (4 + t.2) - 1 * 7) % 2 ^ 2 = 1)).card ≤ (2 + 2) * 2 ^ 1 :=
  d2prime_residue_le (p := 7) (l := 2) (q := 1) (c := 1) (x0 := 2) (y0 := 4)
    (by norm_num) {0} {0, 2}
    (by intro a ha; rw [Finset.mem_singleton] at ha; subst ha; norm_num)
    (by intro b hb; simp only [Finset.mem_insert, Finset.mem_singleton] at hb
        rcases hb with rfl | rfl <;> norm_num)
    (by intro a ha b hb
        rw [Finset.mem_singleton] at ha
        subst ha
        simp only [Finset.mem_insert, Finset.mem_singleton] at hb
        rcases hb with rfl | rfl <;> norm_num)
    (by norm_num)

end D2Prime
