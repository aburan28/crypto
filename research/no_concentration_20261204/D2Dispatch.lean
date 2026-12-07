/-
  D2Dispatch.lean - the D2 degenerate-family dispatch of the door-4
  no-concentration lemma: the integer-product locality
  (HNC_ROADMAP section 2, family D2; item (c) of the session plan).

  The D2 family: subcubes C of the (x, y) space on which the integer
  product stays below the modulus (x*y < p for all (x,y) in C), so
  z = x*y as an integer - no modular reduction. The z-bits are then
  integer-multiplication bits, and the family's degeneracy is the
  LOCALITY of those bits: the low k bits of a product depend only on
  the low k bits of the operands (the ring homomorphism Z -> Z/2^k).
  A z-bit pattern on positions below m is a function of
  (x mod 2^m, y mod 2^m) alone; the fibre over a subcube is uniform on
  the free low bits and constant exactly when the cube freezes the
  determining bits - the frozen-low-bit structure IS the D2 degeneracy.

  Proved here (elementary; the locality core is one Mathlib lemma):
    * `pattern_locality`  - pairs agreeing mod 2^m on both operands
      give products agreeing mod 2^m: the z-pattern on positions < m
      factors through (x mod 2^m, y mod 2^m).
    * `mul_mod_pow_two`   - the residue form: (x*y) % 2^k =
      ((x % 2^k) * (y % 2^k)) % 2^k.
    * `parity_mul`        - the l = 1 mechanism: (x*y) % 2 =
      ((x % 2) * (y % 2)) % 2.
    * `parity_mul_zero`   - if either operand is even, the product's
      low bit is 0: freezing one operand's low bit freezes the low
      z-bit on the whole cube (the full l = 1 concentration).

  Corollary (labelled informal): on a D2 cube the z-pattern fibre is
  2^{d - l} on the free low bits (uniform) and constant when the cube
  freezes the determining low bits - the family is degenerate exactly
  on the frozen-low-bit subcubes, which is the dispatch: exclude them
  by the frozen-bit census, and the rest is uniform.

  Audit: see d2_audit.log (standard axioms only, no sorryAx).
-/

import Mathlib

open Nat

namespace D2

/-- **Pattern locality.** If x agrees with x' and y with y' modulo
2^m, then the products agree modulo 2^m: a z-bit pattern on positions
below m is a function of (x mod 2^m, y mod 2^m) alone. -/
theorem pattern_locality (x x' y y' m : ℕ)
    (hx : x ≡ x' [MOD 2 ^ m]) (hy : y ≡ y' [MOD 2 ^ m]) :
    (x * y) ≡ (x' * y') [MOD 2 ^ m] :=
  hx.mul hy

/-- **The residue form of the locality.** The low k bits of a product
are the low k bits of the product of the truncated operands. -/
theorem mul_mod_pow_two (x y k : ℕ) :
    (x * y) % 2 ^ k = ((x % 2 ^ k) * (y % 2 ^ k)) % 2 ^ k := by
  have hx : x ≡ x % 2 ^ k [MOD 2 ^ k] := (Nat.mod_mod x (2 ^ k)).symm
  have hy : y ≡ y % 2 ^ k [MOD 2 ^ k] := (Nat.mod_mod y (2 ^ k)).symm
  exact hx.mul hy

/-- **The parity mechanism (l = 1).** -/
theorem parity_mul (x y : ℕ) :
    (x * y) % 2 = ((x % 2) * (y % 2)) % 2 := by
  have h := mul_mod_pow_two x y 1
  rw [Nat.pow_one] at h
  exact h

/-- **The frozen-low-bit concentration.** If either operand is even,
the product's low bit is 0: on any D2 subcube that freezes one
operand's low bit to 0, the low z-bit is constant - the full l = 1
concentration that makes the family degenerate. -/
theorem parity_mul_zero (x y : ℕ) (hx : x % 2 = 0) :
    (x * y) % 2 = 0 := by
  rw [parity_mul, hx, Nat.zero_mul, Nat.zero_mod]

end D2
