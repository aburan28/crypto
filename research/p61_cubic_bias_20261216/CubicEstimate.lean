import Auxiliary

namespace CubicBias
open Polynomial

variable {p : ℕ} [Fact p.Prime]

/-- This explicit choice suffices over the whole range of interval inputs. -/
theorem bias (f : (ZMod p)[X]) (deg : f.natDegree = 3) (hp : 32^7 ≤ p) :
    240 * (|∑ x, quadraticChar (ZMod p) (f.eval x)| + 1) ≤ (p : ℤ) - 1 := by
  have odd : ringChar (ZMod p) ≠ 2 := by rw [ZMod.ringChar_zmod_n]; omega
  have bound (e : ℤ) (ne : e ≠ 0) := signBound f deg odd e ne
    1048576 256 511 (by omega) (by decide) (by omega) (by decide)
  have plus := bound 1 one_ne_zero
  have minus := bound (-1) (by decide)
  have counts := traceCounts f deg
  omega

end CubicBias
#print axioms CubicBias.bias
