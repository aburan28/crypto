import P61Population

noncomputable section
namespace IntervalDensity
open WordEnergy LiftMean IntervalTarget

section
variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p}

/-- Count the actual signed letters available at one scale. -/
def letters (h : ℕ) (A B u : ZMod p) : ℕ :=
  Fintype.card (Letter A B (interval p h) u)

theorem totalLetters (h : ℕ) (A B : ZMod p) :
    ((∑ u ∈ nz (ZMod p), letters h A B u : ℕ) : ℤ) =
      ∑ u ∈ nz (ZMod p), volume A B (interval p h) u := by
  rw [Nat.cast_sum]
  exact Finset.sum_congr rfl (fun u _ => letterCount A B (interval p h) u)

variable [(primary A B).IsElliptic] (c : Inputs h A B)

include c in
theorem liftFloor :
    119 * h * (p-1) ≤ 120 * ∑ u ∈ nz (ZMod p), letters h A B u := by
  have bound := CubicBias.total c.family.odd A B c.nzB (interval p h)
    c.family.labels c.large
  rw [← totalLetters, intervalCard c.lo, nz, Finset.card_erase_of_mem (Finset.mem_univ _),
    Finset.card_univ, ZMod.card] at bound
  exact_mod_cast bound

end

open SignedExtension.P61

private theorem lowerOfPrecision (q n : ℕ) (pos : 1 ≤ q)
    (bound : 1000000 * |(n : ℤ) - 420 * ((q : ℤ) - 1)| < 5 * ((q : ℤ) - 1)) :
    1000000 * (420 * (q-1)) ≤ 1000000 * n + 5 * (q-1) := by
  have := neg_le_abs ((n : ℤ) - 420 * ((q : ℤ) - 1))
  omega

/-- Clear the denominator in the lower half of the P-61 precision bound. -/
theorem sharp :
    1000000 * (420 * (p-1)) ≤
      1000000 * (∑ u ∈ nz (ZMod p), letters 420 A B u) + 5 * (p-1) := by
  apply lowerOfPrecision _ _ (by decide)
  rw [totalLetters]
  exact CubicBias.P61.precision

end IntervalDensity

#print axioms IntervalDensity.totalLetters
#print axioms IntervalDensity.liftFloor
#print axioms IntervalDensity.sharp
