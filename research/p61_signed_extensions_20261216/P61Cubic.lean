import P61Field
import Mathlib.Tactic.LinearCombination

namespace SignedExtension.P61

abbrev Triple := ZMod p × ZMod p × ZMod p

def readAt (v : Triple) (x : ZMod p) := v.1 + v.2.1*x + v.2.2*x^2

def advance : Triple → Triple
  | (a,b,c) =>
    let m := 2*a*c+b^2+3*c^2
    (-B*m, a^2+3*m-2*B*b*c, 2*a*b+6*b*c-B*c^2)

/-- Reduce x times the square of a quadratic modulo x³ − 3x + B. -/
theorem advanceAt (v : Triple) (x : ZMod p) (h : x^3 - 3*x + B = 0) :
    readAt v x ^ 2 * x = readAt (advance v) x := by
  rcases v with ⟨a,b,c⟩
  dsimp only [readAt, advance]
  linear_combination (c^2*x^2+2*b*c*x+(2*a*c+b^2+3*c^2))*h

def residue : ℕ → Triple
  | 0 => (1,0,0)
  | n+1 => advance (residue n)

theorem residueAt (n : ℕ) (x : ZMod p) (h : x^3 - 3*x + B = 0) :
    x^(2^n-1 : ℕ) = readAt (residue n) x := by
  induction n with
  | zero => simp [readAt, residue]
  | succ n ih =>
    have eq : (2^(n+1)-1 : ℕ) = (2^n-1)*2+1 := by
      rw [Nat.pow_succ]
      have := Nat.two_pow_pos n
      omega
    rw [eq, pow_succ, pow_mul, ih, residue, advanceAt _ _ h]

/-- A simultaneous cubic and quadratic root forces this constant to vanish. -/
def obstruction (a b c : ZMod p) :=
  let k := b^2 - a*c - 3*c^2
  let l := -(a*b + B*c^2)
  l^3 - 3*l*k^2 + B*k^3

theorem obstruct (a b c x : ZMod p) (h : x^3 - 3*x + B = 0)
    (q : a + b*x + c*x^2 = 0) : obstruction a b c = 0 := by
  have eq : (b^2-a*c-3*c^2)*x = -(a*b+B*c^2) := by
    linear_combination c^2*h - (c*x-b)*q
  unfold obstruction
  dsimp only
  rw [← eq]
  linear_combination (b^2-a*c-3*c^2)^3*h

set_option maxRecDepth 8192 in
theorem checkResidue : residue 61 =
    (2112438565903913434, 1450404443466827302, 1249623726261737234) := by
  decide +kernel

theorem noRoot (x : ZMod p) : LiftMean.cubic A B x ≠ 0 := by
  intro eq
  have h : x^3 - 3*x + B = 0 := by simpa only [LiftMean.cubic, A, neg_mul, sub_eq_add_neg] using eq
  have r := residueAt 61 x h
  change x^p = _ at r
  rw [ZMod.pow_card, checkResidue] at r
  dsimp only [readAt] at r
  have bad := obstruct 2112438565903913434 (1450404443466827302 - 1)
    1249623726261737234 x h (by linear_combination -r)
  exact (by decide : obstruction 2112438565903913434 (1450404443466827302 - 1)
    1249623726261737234 ≠ 0) bad

end SignedExtension.P61
#print axioms SignedExtension.P61.advanceAt
#print axioms SignedExtension.P61.residueAt
#print axioms SignedExtension.P61.obstruct
#print axioms SignedExtension.P61.checkResidue
#print axioms SignedExtension.P61.noRoot
