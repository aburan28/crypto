import Fluctuation
import WeightedPopulation

noncomputable section
namespace CubicBias.P61
open SignedExtension.P61 LiftMean IntervalTarget

/-- Deviation of the total over all scales, before dividing by p−1. -/
theorem error :
    |(∑ u ∈ nz (ZMod p), volume A B (interval p 420) u) - 420 * ((p : ℤ) - 1)| ≤
      10204321673280 := by
  have bound := volumeError A B inputs.nzB (by decide) (interval p 420)
    (fun t ht => (inputs.labels t ht).1)
  have root : p.sqrt = 1518500249 := by
    exact le_antisymm (Nat.le_of_lt_succ (Nat.sqrt_lt'.mpr (by decide)))
      (Nat.le_sqrt'.mpr (by decide))
  rw [intervalCard inputs.lo, root] at bound
  exact bound

/-- The mean number of signed lifts differs from 420 by less than
five millionths. The denominator is positive and cleared here. -/
theorem precision :
    1000000 * |(∑ u ∈ nz (ZMod p), volume A B (interval p 420) u) -
      420 * ((p : ℤ) - 1)| < 5 * ((p : ℤ) - 1) :=
  lt_of_le_of_lt (mul_le_mul_of_nonneg_left error (by decide)) (by decide)

/-- This acceptance bound does not depend on downstream rates. -/
theorem setupRatio :
    0 < Population.weight inputs.family.es ∧
    (inputs.family.es.length : ℚ) *
      IntervalClip.W (interval p 420).card (zeroLabel B) /
      Population.weight inputs.family.es ≤ 12 :=
  ⟨positive inputs, ratio inputs⟩

theorem prepared (rates : SetupCost.Rates ((interval p 420).card : ℚ)) :
    ∃ a, SetupCost.Prepared rates (SetupCost.groupSize A B) (zeroLabel B)
        inputs.family.es a ∧
      Population.Population a (interval p 420).card (SetupCost.groupSize A B) (zeroLabel B)
        (229376 * ((interval p 420).card : ℚ)^7) inputs.family.es ∧
      1 / a.accept.val ≤ 12 := by
  obtain ⟨a,prep,pop⟩ := population inputs rates
  exact ⟨a,prep,pop,(Population.normalization pop).2.2⟩

end CubicBias.P61
#print axioms CubicBias.P61.error
#print axioms CubicBias.P61.precision
#print axioms CubicBias.P61.setupRatio
#print axioms CubicBias.P61.prepared
