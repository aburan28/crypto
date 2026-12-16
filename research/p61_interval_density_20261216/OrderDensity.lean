import P61Population

namespace IntervalDensity
open LiftMean IntervalTarget

section
variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B)

include c in
/-- Use the cubic character bound and the spacing of successive seventh powers.
This bounds the full point count including the point at infinity. -/
theorem orderLimit : 4 * Nat.card (primary A B).Point ≤ 5 * h^7 := by
  have bound (f) (deg) := CubicBias.bias f deg c.large
  have err : 240 * (|trace (cubic A B)| + 1) ≤ (p : ℤ) - 1 := by
    simpa only [trace, cubic, pow_one] using CubicBias.traceBound A B 1 (by decide) _ _ bound
  rw [abs_eq_max_neg, primaryTrace A B c.family.odd, ZMod.card] at err
  have wide := c.wide
  have ratio := Nat.pow_le_pow_left (show 32*(h+1) ≤ 33*h by omega) 7
  rw [mul_pow, mul_pow] at ratio
  have upper := c.hi
  omega

end

open SignedExtension.P61 in
/-- Specializing the square-root error gives a tighter upper bound on P-61. -/
theorem ordersP61 : p - 12148001992 ≤ Nat.card (primary A B).Point ∧
    Nat.card (primary A B).Point ≤ p + 12148001992 := by
  have root : p.sqrt = 1518500249 := by
    exact le_antisymm (Nat.le_of_lt_succ (Nat.sqrt_lt'.mpr (by decide)))
      (Nat.le_sqrt'.mpr (by decide))
  have bound (f) (deg) := CubicBias.squareRoot (p := p) f deg (by decide)
  have err : |trace (cubic A B)| + 1 ≤ 8 * (p.sqrt : ℤ) := by
    simpa only [trace, cubic, pow_one, one_mul] using CubicBias.traceBound A B 1 (by decide) 1 _
      (fun f deg => (one_mul _).trans_le (bound f deg))
  rw [abs_eq_max_neg, primaryTrace A B inputs.family.odd, ZMod.card, root] at err
  omega

open SignedExtension.P61 in
theorem orderP61 : Nat.card (primary A B).Point ≤ p + 12148001992 := ordersP61.2

end IntervalDensity
#print axioms IntervalDensity.orderLimit
#print axioms IntervalDensity.ordersP61
#print axioms IntervalDensity.orderP61
