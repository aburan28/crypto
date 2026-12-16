import P61Cubic

noncomputable section
namespace SignedExtension.P61
open LiftMean IntervalTarget WordEnergy.Family

/-- Explicit data for the public test curve. The seed is an affine point
used to extend the table definition off its support. -/
def inputs : Inputs 420 A B where
  seed := ⟨(0,1304386117764703670), by decide⟩
  lo := by decide
  hi := by decide
  wide := by decide
  nzB := by decide
  noRoot := noRoot

theorem projectedBound (i : Labels (interval p 420)) :
    inputs.family.projected i ≤ 114688 :=
  projected inputs i

theorem occurrenceBound (i : Labels (interval p 420)) :
    inputs.family.occurrences i ≤ 229376 :=
  SignedExtension.occurrenceBound inputs i

theorem totalBound : inputs.family.counts.sum ≤ 229376 * 420^14 :=
  residualTotal inputs

/-- Compare the total directly with the number of nonzero scales.
This rounds the coefficient of 420^7 up to the next integer. -/
theorem meanBound : inputs.family.counts.sum < 229332 * 420^7 * (p - 1) :=
  lt_of_le_of_lt totalBound (by decide)

end SignedExtension.P61
#print axioms SignedExtension.P61.inputs
#print axioms SignedExtension.P61.projectedBound
#print axioms SignedExtension.P61.occurrenceBound
#print axioms SignedExtension.P61.totalBound
#print axioms SignedExtension.P61.meanBound
