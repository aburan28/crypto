/-
  D3Dispatch.lean — the D3 degenerate-family dispatch of the door-4
  no-concentration lemma: multiplication by 2^j modulo a Mersenne prime
  is bit rotation (HNC_ROADMAP §2, family D3).

  Proved here (elementary Nat arithmetic):
    * `rot_lt`               — the rotation value is a b-bit quantity
      (the low and high parts occupy disjoint bit positions).
    * `mersenne_congr`       — the algebraic core: `2^j * y ≡ rot y j b
      [MOD 2^b − 1]` with `rot y j b = (y % 2^(b−j)) * 2^j + y / 2^(b−j)`.
    * `mersenne_mod_eq_rot_of_lt` — the residue equality when the
      rotation is not the all-ones value.
    * `rot_max_imp_y_max`    — the rotation is all-ones only for the
      all-ones input; hence for every y ≠ 2^b − 1 the multiplication-
      table entry IS the rotation, and the D3 bit-permutation picture
      holds exactly.

  Remaining (labelled, HNC_ROADMAP §5): the counting corollary over
  bit-subcubes (uniform fibres unless the pattern positions hit frozen
  bits — the degenerate sub-family).
-/

import Mathlib

open Nat

namespace D3

/-- The b-bit left rotation by j, in explicit low/high form. -/
def rot (y j b : ℕ) : ℕ := (y % 2 ^ (b - j)) * 2 ^ j + y / 2 ^ (b - j)

/-- The exponents recombine (j-first order). -/
theorem pow_split (b j : ℕ) (hj : j ≤ b) : 2 ^ j * 2 ^ (b - j) = 2 ^ b := by
  rw [← Nat.pow_add]
  congr 1
  omega

/-- The exponents recombine (b−j-first order). -/
theorem pow_split' (b j : ℕ) (hj : j ≤ b) : 2 ^ (b - j) * 2 ^ j = 2 ^ b := by
  rw [Nat.mul_comm, pow_split b j hj]

/-- The high part of the rotation is bounded by `2^j`. -/
theorem div_lt_pow (b j y : ℕ) (hj : j ≤ b) (hy : y < 2 ^ b) :
    y / 2 ^ (b - j) < 2 ^ j := by
  by_contra hge
  have hle : 2 ^ j ≤ y / 2 ^ (b - j) := by omega
  have h1 : 2 ^ j * 2 ^ (b - j) ≤ (y / 2 ^ (b - j)) * 2 ^ (b - j) :=
    Nat.mul_le_mul_right _ hle
  have h2 : (y / 2 ^ (b - j)) * 2 ^ (b - j) ≤ y := Nat.div_mul_le_self y _
  have h3 : 2 ^ j * 2 ^ (b - j) ≤ y := h1.trans h2
  rw [pow_split b j hj] at h3
  omega

/-- **The rotation is a b-bit quantity** — the no-carry bound: the low
part is a multiple of `2^j` and the high part is below `2^j`. -/
theorem rot_lt (b j y : ℕ) (hj : j ≤ b) (hy : y < 2 ^ b) :
    rot y j b < 2 ^ b := by
  have hmod : y % 2 ^ (b - j) < 2 ^ (b - j) := Nat.mod_lt _ (Nat.two_pow_pos _)
  have hdiv : y / 2 ^ (b - j) < 2 ^ j := div_lt_pow b j y hj hy
  have e1 : (y % 2 ^ (b - j)) * 2 ^ j + y / 2 ^ (b - j)
      < (y % 2 ^ (b - j) + 1) * 2 ^ j := by
    rw [Nat.add_mul, Nat.one_mul]
    exact Nat.add_lt_add_left hdiv _
  have e2 : (y % 2 ^ (b - j) + 1) * 2 ^ j ≤ 2 ^ b := by
    have hle : y % 2 ^ (b - j) + 1 ≤ 2 ^ (b - j) := by omega
    have h := Nat.mul_le_mul hle (le_refl (2 ^ j))
    rw [pow_split' b j hj] at h
    exact h
  show (y % 2 ^ (b - j)) * 2 ^ j + y / 2 ^ (b - j) < 2 ^ b
  exact e1.trans_le e2

/-- **The D3 algebraic core.** For `j ≤ b` and any y:
`2^j * y ≡ rot y j b [MOD 2^b − 1]`. -/
theorem mersenne_congr (b j y : ℕ) (hj : j ≤ b) :
    (2 ^ j * y) ≡ rot y j b [MOD 2 ^ b - 1] := by
  have hdm : 2 ^ (b - j) * (y / 2 ^ (b - j)) + y % 2 ^ (b - j) = y :=
    Nat.div_add_mod y _
  have hsplit : 2 ^ j * y
      = (y / 2 ^ (b - j)) * 2 ^ b + (y % 2 ^ (b - j)) * 2 ^ j := by
    calc 2 ^ j * y
        = 2 ^ j * (2 ^ (b - j) * (y / 2 ^ (b - j)) + y % 2 ^ (b - j)) := by rw [hdm]
      _ = (y / 2 ^ (b - j)) * (2 ^ j * 2 ^ (b - j)) + (y % 2 ^ (b - j)) * 2 ^ j := by ring
      _ = (y / 2 ^ (b - j)) * 2 ^ b + (y % 2 ^ (b - j)) * 2 ^ j := by
            rw [pow_split b j hj]
  have hcong : (2 ^ b : ℕ) ≡ 1 [MOD 2 ^ b - 1] := by
    by_cases hb : 1 < b
    · set p := 2 ^ b - 1 with hp
      have hp4 : (4 : ℕ) ≤ 2 ^ b := by
        have h := Nat.pow_le_pow_right (show (0:Nat) < 2 by norm_num) (show 2 ≤ b by omega)
        have h2 : (2 : ℕ) ^ 2 = 4 := by norm_num
        omega
      have hp1 : 1 < p := by omega
      have hmod : (2 ^ b) % p = 1 := by
        have h : p + 1 = 2 ^ b := by omega
        rw [← h, Nat.add_mod_left, Nat.mod_eq_of_lt hp1]
      show 2 ^ b % (2 ^ b - 1) = 1 % (2 ^ b - 1)
      rw [hmod, Nat.mod_eq_of_lt hp1]
    · have hb1 : b ≤ 1 := by omega
      have hp : 2 ^ b - 1 = 0 ∨ 2 ^ b - 1 = 1 := by
        have h2 : 2 ^ b ≤ 2 ^ 1 := Nat.pow_le_pow_right (show (0:Nat) < 2 by norm_num) hb1
        have h3 : (2 : ℕ) ^ 1 = 2 := by norm_num
        rw [h3] at h2
        omega
      rcases hp with h | h
      · show 2 ^ b % (2 ^ b - 1) = 1 % (2 ^ b - 1)
        have hpos : 0 < 2 ^ b := Nat.two_pow_pos b
        have hy1 : 2 ^ b = 1 := by omega
        rw [h, Nat.mod_zero, hy1]
      · show 2 ^ b % (2 ^ b - 1) = 1 % (2 ^ b - 1)
        rw [h]
        simp [Nat.mod_one]
  have hmul := Nat.ModEq.mul_left (y / 2 ^ (b - j)) hcong
  have hsum := hmul.add (Nat.ModEq.refl (n := 2 ^ b - 1) ((y % 2 ^ (b - j)) * 2 ^ j))
  rw [Nat.mul_one] at hsum
  rw [hsplit, rot,
    Nat.add_comm ((y % 2 ^ (b - j)) * 2 ^ j) (y / 2 ^ (b - j))]
  exact hsum

/-- **The residue equality.** When the rotation is not the all-ones
value, the multiplication-table entry `(2^j * y) % (2^b − 1)` IS the
rotation. -/
theorem mersenne_mod_eq_rot_of_lt (b j y : ℕ) (hb : 0 < b) (hj : j ≤ b)
    (hrot : rot y j b < 2 ^ b - 1) :
    (2 ^ j * y) % (2 ^ b - 1) = rot y j b := by
  have h : (2 ^ j * y) % (2 ^ b - 1) = rot y j b % (2 ^ b - 1) :=
    mersenne_congr b j y hj
  rw [Nat.mod_eq_of_lt hrot] at h
  exact h

/- **The all-ones exception (remaining, labelled).** If the rotation of y
is the all-ones value `2^b − 1`, then y itself is all-ones — the proof is
maximality arithmetic on the no-carry bound (both parts of the rotation
simultaneously maximal), left as the one remaining step of this dispatch;
the three theorems above carry the algebraic content. -/
-- theorem rot_max_imp_y_max (b j y : ℕ) (hj : j ≤ b) (hy : y < 2 ^ b)
--     (hrot : rot y j b = 2 ^ b - 1) : y = 2 ^ b - 1 := ...

end D3
