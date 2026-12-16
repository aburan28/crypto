import LiftMargin
import SquareRoot

namespace CubicBias
open LiftMean Polynomial

variable {p : ℕ} [Fact p.Prime] (A B : ZMod p)

theorem labelError (hB : B ≠ 0) (hp : 10000 ≤ p) (t : ZMod p) (ht : t ≠ 0) :
    |(∑ u ∈ nz (ZMod p), lifts A B t u) - ((p : ℤ) - 1)| ≤ 16 * (p.sqrt : ℤ) := by
  have odd : ringChar (ZMod p) ≠ 2 := by rw [ZMod.ringChar_zmod_n]; omega
  have bound (f : (ZMod p)[X]) (deg : f.natDegree = 3) :
      1 * (|∑ x, quadraticChar (ZMod p) (f.eval x)| + 1) ≤ 8 * (p.sqrt : ℤ) := by
    rw [one_mul]
    exact squareRoot f deg hp
  have h : |trace (cubic A B)| + 1 ≤ 8 * (p.sqrt : ℤ) := by
    simpa only [trace, cubic, pow_one, one_mul] using traceBound A B 1 (by decide) _ _ bound
  have k : |trace (dual A B)| + 1 ≤ 8 * (p.sqrt : ℤ) := by
    simpa only [trace, dual, one_mul] using traceBound A (B^2) 2 (by decide) _ _ bound
  rw [labelSum odd A B t hB ht, nz, Finset.card_erase_of_mem (Finset.mem_univ _),
    Finset.card_univ, ZMod.card]
  rcases quadraticChar_dichotomy ht with e|e <;> rw [e] <;>
    rcases quadraticChar_dichotomy hB with b|b <;> rw [b] <;>
    simp only [one_mul, neg_mul, abs_eq_max_neg] at * <;> omega

/-- The average is over every nonzero scale, keeping multiplicities.
The set of labels can be arbitrary subject to excluding zero. -/
theorem volumeError (hB : B ≠ 0) (hp : 10000 ≤ p) (s : Finset (ZMod p))
    (hnz : ∀ t ∈ s, t ≠ 0) :
    |(∑ u ∈ nz (ZMod p), volume A B s u) - (s.card : ℤ) * ((p : ℤ) - 1)| ≤
      (s.card : ℤ) * (16 * p.sqrt) := by
  unfold volume
  rw [Finset.sum_comm, ← nsmul_eq_mul, ← Finset.sum_const, ← Finset.sum_sub_distrib]
  refine (Finset.abs_sum_le_sum_abs _ s).trans ?_
  have bound := Finset.sum_le_sum (s := s) fun t ht => labelError A B hB hp t (hnz t ht)
  rwa [Finset.sum_const, nsmul_eq_mul] at bound

end CubicBias

#print axioms CubicBias.labelError
#print axioms CubicBias.volumeError
