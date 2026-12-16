import MeanPopulation

noncomputable section
namespace LiftMean

private theorem small {a : ℤ} (h : a^2 ≤ 4 * (2^61 - 1)) : |a| ≤ 3037000499 := by
  have hp : |a|^2 ≤ 4 * (2^61 - 1) := by rwa [sq_abs]
  by_contra! hh
  have h' : 3037000500 ≤ |a| := by omega
  nlinarith

variable {F : Type*} [Field F] [Fintype F] [DecidableEq F]

/-- A bound on the integer total. Both signs of the deviation are allowed. -/
theorem near (odd : ringChar F ≠ 2) (A B : F) [(primary A B).IsElliptic]
    (hB : B ≠ 0) (s : Finset F) (hnz : ∀ t ∈ s, t ≠ 0) (hs : s.card = 420)
    (hq : Fintype.card F = 2^61 - 1)
    (h₁ : hasse (primary A B)) (h₂ : hasse (secondary A B)) :
    |(∑ u ∈ nz F, volume A B s u) - 420 * ((nz F).card : ℤ)| ≤ 420 * 6074001000 := by
  have n : (Fintype.card F : ℤ) = 2^61 - 1 := by rw [hq]; norm_num
  have a : |trace (cubic A B)| ≤ 3037000499 := by
    apply small
    rw [primaryTrace A B odd, ← n]
    exact h₁
  have b : |trace (dual A B)| ≤ 3037000499 := by
    apply small
    rw [secondaryTrace A B odd hB, ← n]
    exact h₂
  rw [abs_le] at a b
  have bound (t : F) (ht : t ∈ s) :
      |(∑ u ∈ nz F, lifts A B t u) - ((nz F).card : ℤ)| ≤ 6074001000 := by
    rw [labelSum odd A B t hB (hnz t ht), abs_le]
    rcases quadraticChar_dichotomy (hnz t ht) with e|e <;> rw [e] <;>
      rcases quadraticChar_dichotomy hB with g|g <;> rw [g] <;> omega
  have z := (Finset.abs_sum_le_sum_abs _ s).trans (Finset.sum_le_sum bound)
  rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.sum_const, hs,
    nsmul_eq_mul, nsmul_eq_mul] at z
  unfold volume
  rw [Finset.sum_comm]
  exact z

end LiftMean
