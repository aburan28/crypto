/-
  D4General.lean — the D4 low-bit fibre at any cube size.

  `D4Fibre.lean` counted the low-`l` fibre of `t² + t` on the cube `t < 2^l`:
  `2` on the even patterns, `0` on the odd ones.  A D4 cube's free range is
  generally `t < 2^m` with `m > l` (the free bits of `t`), so the honest
  statement is the general one:

      #{ t < 2^m : t² + t ≡ c (mod 2^l) } = 2^(m−l+1)  (c even),  0  (c odd),

  i.e. **exactly twice the uniform `2^(m−l)`, one bit of excess at every cube
  size** — the count of section 28 lifted from the self-similar cube.

  Proved here:

    * `class_card` — a residue class mod `2^l` below `2^m` has `2^(m−l)`
      members (`l ≤ m`).
    * `d4_general_count` — the fibre above; the proof splits the cube by
      `t mod 2^l`, on which `t² + t` depends, and uses `D4Fibre.Q_count`.
    * Toys: `l = 2`, `m = 4`, `c = 0`: eight of sixteen points; `c = 1`:
      zero.
    * `d4_general_le` — the bound form: the fibre is at most
      `2^(m−l+1)`.

  What this gives.  The D4 low-bit concentration is one bit *at every cube
  size*, so the D4 hazard identified in section 35 (a frozen low block) is
  the only low-bit degeneracy: on the full cube the family costs a single
  bit, independent of `m`.

  Imports `D4Fibre`.  Audit: see d4_general_audit.log (standard axioms, no
  sorryAx).
-/

import D4Fibre

open Classical

namespace D4General

open D4Fibre

/-- **A residue class below `2^m` has `2^(m−l)` members.** -/
theorem class_card {m l r : ℕ} (hlm : l ≤ m) (hr : r < 2 ^ l) :
    ((Finset.range (2 ^ m)).filter (fun t => t % 2 ^ l = r)).card = 2 ^ (m - l) := by
  classical
  have hp : 2 ^ (m - l) * 2 ^ l = 2 ^ m := by
    rw [← pow_add]
    congr 1
    omega
  have himg : (Finset.range (2 ^ (m - l))).image (fun k => r + 2 ^ l * k)
      = (Finset.range (2 ^ m)).filter (fun t => t % 2 ^ l = r) := by
    ext t
    simp only [Finset.mem_image, Finset.mem_range, Finset.mem_filter]
    constructor
    · rintro ⟨k, hk, rfl⟩
      refine ⟨?_, ?_⟩
      · have hk1 : k + 1 ≤ 2 ^ (m - l) := by omega
        have hmul : (k + 1) * 2 ^ l ≤ 2 ^ (m - l) * 2 ^ l := Nat.mul_le_mul_right _ hk1
        rw [hp] at hmul
        have hlt : r + 2 ^ l * k < 2 ^ l + 2 ^ l * k := by omega
        have heq : (k + 1) * 2 ^ l = 2 ^ l + 2 ^ l * k := by ring
        omega
      · rw [Nat.add_mul_mod_self_left]
        exact Nat.mod_eq_of_lt hr
    · rintro ⟨ht, hmod⟩
      have hdm := Nat.div_add_mod t (2 ^ l)
      refine ⟨t / 2 ^ l, ?_, ?_⟩
      · rw [Nat.div_lt_iff_lt_mul (Nat.two_pow_pos l), hp]
        exact ht
      · omega
  rw [← himg, Finset.card_image_of_injective _ ?_, Finset.card_range]
  intro k₁ k₂ h
  have h' : r + 2 ^ l * k₁ = r + 2 ^ l * k₂ := h
  exact Nat.mul_left_cancel (Nat.two_pow_pos l) (Nat.add_left_cancel h')

/-- **The D4 low-bit fibre at cube size `2^m`.**  For `l ≤ m`, `c < 2^l`:
`2^(m−l+1)` on the even patterns and `0` on the odd ones. -/
theorem d4_general_count {m l c : ℕ} (hl : 1 ≤ l) (hlm : l ≤ m) (hc : c < 2 ^ l) :
    ((Finset.range (2 ^ m)).filter (fun t => (t * t + t) % 2 ^ l = c)).card
      = if c % 2 = 0 then 2 ^ (m - l + 1) else 0 := by
  classical
  -- the pattern is a function of `t % 2^l`
  have hdep : ∀ t : ℕ,
      (t * t + t) % 2 ^ l = ((t % 2 ^ l) * (t % 2 ^ l) + (t % 2 ^ l)) % 2 ^ l := by
    intro t
    have h1 : Nat.ModEq (2 ^ l) (t * t) ((t % 2 ^ l) * (t % 2 ^ l)) :=
      (Nat.mod_modEq t (2 ^ l)).symm.mul (Nat.mod_modEq t (2 ^ l)).symm
    have h2 : Nat.ModEq (2 ^ l) t (t % 2 ^ l) := (Nat.mod_modEq t (2 ^ l)).symm
    exact h1.add h2
  rw [Finset.card_eq_sum_card_fiberwise (f := fun t => t % 2 ^ l) (t := Finset.range (2 ^ l))
    (fun t _ => Finset.mem_range.mpr (Nat.mod_lt _ (Nat.two_pow_pos l)))]
  have hfib : ∀ r ∈ Finset.range (2 ^ l),
      (((Finset.range (2 ^ m)).filter (fun t => (t * t + t) % 2 ^ l = c)).filter
        (fun t => t % 2 ^ l = r)).card
      = if (r * r + r) % 2 ^ l = c then 2 ^ (m - l) else 0 := by
    intro r hr
    rw [Finset.mem_range] at hr
    by_cases hrc : (r * r + r) % 2 ^ l = c
    · rw [if_pos hrc]
      have hset : ((Finset.range (2 ^ m)).filter (fun t => (t * t + t) % 2 ^ l = c)).filter
            (fun t => t % 2 ^ l = r)
          = (Finset.range (2 ^ m)).filter (fun t => t % 2 ^ l = r) := by
        ext t
        simp only [Finset.mem_filter]
        constructor
        · rintro ⟨⟨ht, -⟩, hmod⟩
          exact ⟨ht, hmod⟩
        · rintro ⟨ht, hmod⟩
          exact ⟨⟨ht, by rw [hdep t, hmod]; exact hrc⟩, hmod⟩
      rw [hset, class_card hlm hr]
    · rw [if_neg hrc, Finset.card_eq_zero, ← Finset.not_nonempty_iff_eq_empty]
      rintro ⟨t, ht⟩
      simp only [Finset.mem_filter] at ht
      obtain ⟨⟨-, hcond⟩, hmod⟩ := ht
      rw [hdep t, hmod] at hcond
      exact hrc hcond
  rw [Finset.sum_congr rfl hfib, Finset.sum_ite]
  have hQ : ((Finset.range (2 ^ l)).filter (fun r => (r * r + r) % 2 ^ l = c)).card
      = if c % 2 = 0 then 2 else 0 := Q_count l c hl hc
  have hsum : (∑ x ∈ (Finset.range (2 ^ l)).filter (fun r => (r * r + r) % 2 ^ l = c),
        2 ^ (m - l)) = (if c % 2 = 0 then 2 else 0) * 2 ^ (m - l) := by
    rw [Finset.sum_const, hQ]
    simp
  rw [hsum]
  simp only [Finset.sum_const_zero, Nat.add_zero]
  by_cases hc2 : c % 2 = 0
  · rw [if_pos hc2, if_pos hc2]
    rw [show m - l + 1 = (m - l) + 1 by omega, pow_succ]
    ring
  · rw [if_neg hc2, if_neg hc2]
    simp

/-- **The D4 low-bit bound at cube size `2^m`:** at most `2^(m−l+1)`. -/
theorem d4_general_le {m l c : ℕ} (hl : 1 ≤ l) (hlm : l ≤ m) (hc : c < 2 ^ l) :
    ((Finset.range (2 ^ m)).filter (fun t => (t * t + t) % 2 ^ l = c)).card
      ≤ 2 ^ (m - l + 1) := by
  rw [d4_general_count hl hlm hc]
  split_ifs with h
  · exact le_rfl
  · exact Nat.zero_le _

/-! ## Toys -/

/-- `l = 2`, `m = 4`, `c = 0`: eight of the sixteen points. -/
theorem toy_zero :
    ((Finset.range 16).filter (fun t => (t * t + t) % 2 ^ 2 = 0)).card = 8 := by
  decide

/-- `l = 2`, `m = 4`, `c = 1`: none. -/
theorem toy_one :
    ((Finset.range 16).filter (fun t => (t * t + t) % 2 ^ 2 = 1)).card = 0 := by
  decide

end D4General
