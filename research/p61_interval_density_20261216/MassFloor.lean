import ScaleTotals
import ProductTangent

namespace IntervalDensity

/-- The tangent lower bound clipped at zero. -/
def mass (h q f : ℕ) :=
  h^7 * value q shifts + q * h^6 * slope q shifts * f - q * h^6 * slope q shifts * h

theorem massJ (h q f : ℕ) (lo : 8 ≤ q) (hi : q ≤ h) :
    mass h q f ≤ q^7 * WordEnergy.J f := by
  rw [mass, Nat.sub_le_iff_le_add]
  exact tangent f h q lo hi

theorem massCap (h q f : ℕ) (upper : f ≤ 2*h) :
    mass h q f ≤ (value q shifts + q * slope q shifts) * h^7 := by
  rw [mass, Nat.sub_le_iff_le_add]
  refine (Nat.add_le_add_left (Nat.mul_le_mul_left _ upper) _).trans ?_
  exact le_of_eq (by ring)

/-- Average lift control suffices for a lower bound on the total clipped
tangent, even if individual scales fall below the average. -/
theorem massFloor {α : Type*} (s : Finset α) (f : α → ℕ) (h q a b : ℕ)
    (low : b * (h*s.card) ≤ b * (∑ u ∈ s, f u) + a*(h*s.card)) :
    (b * value q shifts - a*q*slope q shifts) * (h^7*s.card) ≤
      b * ∑ u ∈ s, mass h q (f u) := by
  have point (u : α) : h^7 * value q shifts + q * h^6 * slope q shifts * f u ≤
      mass h q (f u) + q * h^6 * slope q shifts * h :=
    Nat.sub_le_iff_le_add.mp le_rfl
  have total := Finset.sum_le_sum (s := s) fun u _ => point u
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, Finset.sum_const,
    Finset.sum_const, nsmul_eq_mul, nsmul_eq_mul, ← Finset.mul_sum] at total
  simp only [Nat.cast_id] at total
  have scaled := Nat.mul_le_mul_left b total
  have lifts := Nat.mul_le_mul_left (q * h^6 * slope q shifts) low
  rw [Nat.sub_mul, Nat.sub_le_iff_le_add]
  linarith only [scaled, lifts]

end IntervalDensity

#print axioms IntervalDensity.massJ
#print axioms IntervalDensity.massCap
#print axioms IntervalDensity.massFloor
