import Sharp
import Fixture

noncomputable section
namespace LiftMean.Fixture

def A : ZMod p := -3
def B : ZMod p := 0x54aa66b458b77ec

theorem valid : (primary A B).IsElliptic := by
  constructor
  apply isUnit_iff_ne_zero.mpr
  simp only [primary, WeierstrassCurve.Δ, WeierstrassCurve.b₂, WeierstrassCurve.b₄,
    WeierstrassCurve.b₆, WeierstrassCurve.b₈]
  decide +kernel

theorem size : 420^7 ≤ p ∧ p < 421^7 := by decide +kernel

/-- Distance of the exact arithmetic mean from 420, cleared of denominators.
The only estimates supplied here are the two ordinary point-count bounds. -/
theorem p61 (h₁ : hasse (primary A B)) (h₂ : hasse (secondary A B)) :
    10^8 * |(∑ u ∈ nz (ZMod p), volume A B labels u) - 420 * (p - 1 : ℤ)| <
      111 * (p - 1 : ℤ) := by
  let := valid
  have odd : ringChar (ZMod p) ≠ 2 := by rw [ZMod.ringChar_zmod_n]; decide
  have hB : B ≠ 0 := by decide +kernel
  have k := near odd A B hB labels noZero width (ZMod.card p) h₁ h₂
  have card : ((nz (ZMod p)).card : ℤ) = (p - 1 : ℤ) := by
    unfold nz
    rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card]
    decide +kernel
  rw [card] at k
  exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left k (by decide : (0 : ℤ) ≤ 10^8))
    (by decide +kernel)

end LiftMean.Fixture

#print axioms LiftMean.Fixture.p61
