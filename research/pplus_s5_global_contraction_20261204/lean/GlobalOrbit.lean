import Init

/-!
# Nonzero four-channel character minor

This module formalizes the no-zero-divisor step used after the readable proof
has factored the selected four-by-four character minor.  The native candidate
and independent verifier establish that the four coefficient factors and both
adjacent character differences are nonzero throughout the frozen Prime31
dyadic tower.

The determinant expansion itself and the finite-field gcd certificates remain
in `PROOF.md` and the native replay; this file does not claim to verify those
computations.
-/

namespace PPlusS5GlobalOrbit

/-- The only algebraic property needed after factoring the minor. -/
class NoZeroDivisorMul (F : Type) extends Mul F, Zero F where
  mul_ne_zero : ∀ a b : F, a ≠ 0 → b ≠ 0 → a * b ≠ 0

/-- Factored determinant of the adjacent-exponent four-channel character
minor, up to a harmless sign and invertible monomial factor. -/
def orbitMinor {F : Type} [Mul F]
    (c00 c10 c01 c11 deltaAlpha deltaBeta : F) : F :=
  (((c00 * c10) * (c01 * c11)) * (deltaAlpha * deltaAlpha)) *
    (deltaBeta * deltaBeta)

/-- Four nonzero Laurent coefficients and two nonzero adjacent character
differences give a nonzero four-by-four minor. -/
theorem orbitMinor_ne_zero {F : Type} [NoZeroDivisorMul F]
    (c00 c10 c01 c11 deltaAlpha deltaBeta : F)
    (hc00 : c00 ≠ 0) (hc10 : c10 ≠ 0)
    (hc01 : c01 ≠ 0) (hc11 : c11 ≠ 0)
    (ha : deltaAlpha ≠ 0) (hb : deltaBeta ≠ 0) :
    orbitMinor c00 c10 c01 c11 deltaAlpha deltaBeta ≠ 0 := by
  apply NoZeroDivisorMul.mul_ne_zero
  · apply NoZeroDivisorMul.mul_ne_zero
    · apply NoZeroDivisorMul.mul_ne_zero
      · exact NoZeroDivisorMul.mul_ne_zero c00 c10 hc00 hc10
      · exact NoZeroDivisorMul.mul_ne_zero c01 c11 hc01 hc11
    · exact NoZeroDivisorMul.mul_ne_zero deltaAlpha deltaAlpha ha ha
  · exact NoZeroDivisorMul.mul_ne_zero deltaBeta deltaBeta hb hb

/-- Once the minor proves four independent channels, an encoding with fewer
than four channels contradicts the rank lower bound. -/
theorem no_encoding_below_four (channels : Nat) (rankLower : 4 ≤ channels) :
    ¬ channels < 4 := by
  exact Nat.not_lt_of_ge rankLower

#print axioms orbitMinor_ne_zero
#print axioms no_encoding_below_four

end PPlusS5GlobalOrbit
