import ChargesSplit

namespace SetupCost.Checks

/-- Two occurrences of this model carry half the mass between them. -/
def three : Flow.Model where
  weight := 1/4
  nn := by decide +kernel
  rows := 3
  hit := ⟨1/4, by decide +kernel, by decide +kernel⟩
  matrix := ⟨1/2, by decide +kernel, by decide +kernel⟩
  exit := ⟨3/4, by decide +kernel, by decide +kernel⟩

def five : Flow.Model where
  weight := 1/2
  nn := by decide +kernel
  rows := 5
  hit := ⟨1/2, by decide +kernel, by decide +kernel⟩
  matrix := ⟨2/3, by decide +kernel, by decide +kernel⟩
  exit := ⟨4/5, by decide +kernel, by decide +kernel⟩

def fixture : Flow.Setup where
  accept := ⟨1/2, by decide +kernel, by decide +kernel⟩
  models := [three, three, five]
  norm := by decide +kernel

def fees : Population.Fees where
  once := 7
  test := 2
  price := ⟨3, 5, 11, 13, by decide +kernel, by decide +kernel, by decide +kernel, by decide +kernel⟩
  initNN := by decide +kernel
  testNN := by decide +kernel

theorem counts :
    failedDraws fixture = 73/8 ∧ retainedHits fixture = 41/8 ∧
    matrixTrials fixture = 109/48 ∧ verifications fixture = 31/24 := by
  decide +kernel

/-- Check both the separate charges and the original reserve directly. -/
theorem amounts :
    coldSetup fixture fees = 11 ∧ online fixture fees = 5287/48 ∧
    coldSetup fixture fees + online fixture fees = 5815/48 ∧
    fees.once + fees.event.reserve fixture .setup = 5815/48 := by
  decide +kernel

theorem missingRetries :
    fees.once + fees.test = 9 ∧ coldSetup fixture fees - (fees.once + fees.test) = 2 := by
  decide +kernel

theorem droppedCopy :
    Cold.total [three, five] Flow.Model.weight = 3/4 ∧
    Cold.total [three, five] Flow.Model.weight ≠ 1 := by
  decide +kernel

end SetupCost.Checks
#print axioms SetupCost.Checks.counts
#print axioms SetupCost.Checks.amounts
#print axioms SetupCost.Checks.missingRetries
#print axioms SetupCost.Checks.droppedCopy
