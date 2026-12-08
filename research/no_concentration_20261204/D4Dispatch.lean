/-
  D4Dispatch.lean - the D4 degenerate-family dispatch of the door-4
  no-concentration lemma: the carry-free reduction family
  (HNC_ROADMAP section 2, family D4).

  The D4 family: p = 2^b - 1, x = y = 2^(b-1) + t with t the free
  variable. Then

    x*y = 2^(2b-2) + t*2^b + t^2  =  2^(b-2) + t + t^2  (mod p),

  because 2^b = 1 (mod p): the reduction acts carry-free on the
  polynomial in the free variable, and the z-bits are
  integer-arithmetic functions of t. The degeneracy is the parity
  identity: t^2 + t = t(t+1) is always EVEN, so the low bit of z is
  CONSTANT on the whole cube - a full l = 1 concentration, exactly the
  family D4 phenomenon.

  Proved here:
    * `pow_b_congr_one` - 2^b = 1 [MOD 2^b - 1] (the base congruence).
    * `d4_quadratic_congr` - the collapse:
      (2^(b-1) + t)^2 = t^2 + t + 2^(b-2) [MOD 2^b - 1].
    * `t_sq_plus_t_even` - t^2 + t is always even.

  Corollary (labelled informal, immediate): on the D4 cube the low
  z-bit is the constant bit of 2^(b-2) - the family is degenerate
  exactly as characterised, and its dispatch is the parity structure
  above.

  Audit: see d4_audit.log (standard axioms only, no sorryAx).
-/

import Mathlib

open Nat

namespace D4

/-- The base congruence: `2^b = 1 [MOD 2^b - 1]`. -/
theorem pow_b_congr_one (b : ℕ) (hb : 1 < b) : (2 ^ b : ℕ) ≡ 1 [MOD 2 ^ b - 1] := by
  set p := 2 ^ b - 1 with hp
  have hp1 : 1 < p := by
    have h4 : (4 : ℕ) ≤ 2 ^ b := by
      have h := Nat.pow_le_pow_right (show (0 : ℕ) < 2 by norm_num) (show 2 ≤ b by omega)
      have h2 : (2 : ℕ) ^ 2 = 4 := by norm_num
      omega
    omega
  have hmod : (2 ^ b) % p = 1 := by
    have h : p + 1 = 2 ^ b := by omega
    rw [← h, Nat.add_mod_left, Nat.mod_eq_of_lt hp1]
  show 2 ^ b % (2 ^ b - 1) = 1 % (2 ^ b - 1)
  rw [hmod, Nat.mod_eq_of_lt hp1]

/-- **The D4 collapse.** For `p = 2^b - 1` and `x = y = 2^(b-1) + t`:
`(2^(b-1) + t)^2 = t^2 + t + 2^(b-2) [MOD 2^b - 1]`. -/
theorem d4_quadratic_congr (b t : ℕ) (hb : 2 ≤ b) :
    (2 ^ (b - 1) + t) * (2 ^ (b - 1) + t)
      ≡ t * t + t + 2 ^ (b - 2) [MOD 2 ^ b - 1] := by
  have hb1 : 1 < b := by omega
  have hsplit : (2 ^ (b - 1) + t) * (2 ^ (b - 1) + t)
      = 2 ^ (b - 1) * 2 ^ (b - 1) + t * 2 ^ b + t * t := by
    have h2 : 2 * (t * 2 ^ (b - 1)) = t * 2 ^ b := by
      have hsplit2 : 2 ^ (b - 1) * 2 ^ 1 = 2 ^ b := by
        rw [← Nat.pow_add]
        congr 1
        omega
      calc 2 * (t * 2 ^ (b - 1))
          = t * (2 ^ (b - 1) * 2 ^ 1) := by rw [Nat.pow_one 2]; ring
        _ = t * 2 ^ b := by rw [hsplit2]
    have hexpand : (2 ^ (b - 1) + t) * (2 ^ (b - 1) + t)
        = 2 ^ (b - 1) * 2 ^ (b - 1) + 2 * (t * 2 ^ (b - 1)) + t * t := by ring
    rw [hexpand, h2]
  have hterm1 : 2 ^ (b - 1) * 2 ^ (b - 1) ≡ 2 ^ (b - 2) [MOD 2 ^ b - 1] := by
    have hsplit3 : 2 ^ (b - 1) * 2 ^ (b - 1)
        = 2 ^ (b - 2) * 2 ^ b := by
      rw [← Nat.pow_add, ← Nat.pow_add]
      congr 1
      omega
    rw [hsplit3]
    have h := Nat.ModEq.mul_left (2 ^ (b - 2)) (pow_b_congr_one b hb1)
    rw [Nat.mul_one (2 ^ (b - 2))] at h
    exact h
  have hterm2 : t * 2 ^ b ≡ t [MOD 2 ^ b - 1] := by
    have h := Nat.ModEq.mul_left t (pow_b_congr_one b hb1)
    rw [Nat.mul_one t] at h
    exact h
  rw [hsplit, Nat.add_assoc]
  have hsum := hterm1.add (hterm2.add (Nat.ModEq.refl (n := 2 ^ b - 1) (t * t)))
  rw [show t * t + t + 2 ^ (b - 2) = 2 ^ (b - 2) + (t + t * t) by omega]
  exact hsum

/-- **The parity identity.** `t^2 + t = t(t+1)` is always even. -/
theorem t_sq_plus_t_even (t : ℕ) : (2 : ℕ) ∣ t * t + t := by
  have h : t * t + t = t * (t + 1) := by ring
  rw [h]
  rcases Nat.even_or_odd t with ⟨k, hk⟩ | ⟨k, hk⟩
  · exact ⟨k * (t + 1), by rw [hk]; ring⟩
  · exact ⟨t * (k + 1), by rw [hk]; ring⟩

end D4
