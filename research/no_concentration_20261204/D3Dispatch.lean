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
      all-ones input (`y < 2^b`, `j ≤ b`); hence for every `y < 2^b`
      other than `2^b − 1` the multiplication-table entry IS the
      rotation (`mersenne_mod_eq_rot_of_ne`), and the D3
      bit-permutation picture holds exactly.

  The counting corollary over bit-subcubes (HNC_ROADMAP §2, "D3 dispatch",
  and §5, item 1: uniform fibres unless the pattern positions hit frozen
  bits — the degenerate sub-family) is D3Counting.lean, which imports this
  file.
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
theorem mersenne_mod_eq_rot_of_lt (b j y : ℕ) (_hb : 0 < b) (hj : j ≤ b)
    (hrot : rot y j b < 2 ^ b - 1) :
    (2 ^ j * y) % (2 ^ b - 1) = rot y j b := by
  have h : (2 ^ j * y) % (2 ^ b - 1) = rot y j b % (2 ^ b - 1) :=
    mersenne_congr b j y hj
  rw [Nat.mod_eq_of_lt hrot] at h
  exact h

/-- **Maximality of both parts**, with the two powers abstracted: if `u < A`,
`v < B`, `0 < B` and `u * B + v = A * B − 1`, then every `y` with
`y = A * v + u` is `A * B − 1`. -/
theorem both_parts_maximal {A B y u v : ℕ} (hB : 0 < B) (hu : u < A) (hv : v < B)
    (hdm : A * v + u = y) (h : u * B + v = A * B - 1) : y = A * B - 1 := by
  have hAB : 0 < A * B := Nat.mul_pos (show 0 < A by omega) hB
  have hA : A ≤ A * B := Nat.le_mul_of_pos_right A hB
  have hu1 : (u + 1) * B = u * B + B := by rw [Nat.add_mul, Nat.one_mul]
  have hge : A ≤ u + 1 := by
    apply Nat.le_of_mul_le_mul_right (c := B) _ hB
    rw [hu1]
    omega
  have hprod : u * B + B = A * B := by
    rw [← hu1]
    congr 1
    omega
  have hv' : v = B - 1 := by omega
  have hsub : A * (B - 1) = A * B - A * 1 := Nat.mul_sub A B 1
  rw [Nat.mul_one] at hsub
  rw [← hdm, hv', hsub]
  omega

/-- **The all-ones exception.** If the rotation of y is the all-ones value
`2^b − 1`, then y itself is all-ones: both parts of the rotation are
simultaneously maximal (the low part is `2^(b−j) − 1`, the high part
`2^j − 1`). -/
theorem rot_max_imp_y_max (b j y : ℕ) (hj : j ≤ b) (hy : y < 2 ^ b)
    (hrot : rot y j b = 2 ^ b - 1) : y = 2 ^ b - 1 := by
  have hprod : 2 ^ (b - j) * 2 ^ j = 2 ^ b := pow_split' b j hj
  rw [rot] at hrot
  rw [← hprod] at hrot ⊢
  exact both_parts_maximal (Nat.two_pow_pos j) (Nat.mod_lt _ (Nat.two_pow_pos _))
    (div_lt_pow b j y hj hy) (Nat.div_add_mod y _) hrot

/-- **The residue equality off the all-ones input.** For every `y < 2^b`
other than `2^b − 1`, the multiplication-table entry `(2^j * y) % (2^b − 1)`
IS the rotation: the D3 bit-permutation picture holds there exactly. -/
theorem mersenne_mod_eq_rot_of_ne (b j y : ℕ) (hb : 0 < b) (hj : j ≤ b) (hy : y < 2 ^ b)
    (hne : y ≠ 2 ^ b - 1) : (2 ^ j * y) % (2 ^ b - 1) = rot y j b := by
  apply mersenne_mod_eq_rot_of_lt b j y hb hj
  have h1 := rot_lt b j y hj hy
  have h2 := rot_max_imp_y_max b j y hj hy
  by_contra h
  have heq : rot y j b = 2 ^ b - 1 := by omega
  exact hne (h2 heq)

end D3
