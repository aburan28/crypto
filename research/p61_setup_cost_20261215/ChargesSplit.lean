import Population
import Mathlib.Algebra.Field.Rat
import Mathlib.Tactic.Ring

namespace SetupCost

/-- Construction is charged once. A rejected model repeats only the test. -/
def coldSetup (a : Flow.Setup) (u : Population.Fees) : ℚ :=
  u.once + u.test / a.accept.val

/-- Counts include the extra blocks after failed verification, with each
accepted model carrying its own success rates before taking the mixture. -/
def failedDraws (a : Flow.Setup) : ℚ :=
  Flow.mix a.models fun m => (m.rows : ℚ) * (1 / m.hit.val - 1) / m.exit.val

def retainedHits (a : Flow.Setup) : ℚ :=
  Flow.mix a.models fun m => (m.rows : ℚ) / m.exit.val

def matrixTrials (a : Flow.Setup) : ℚ :=
  Flow.mix a.models fun m => 1 / m.matrix.val / m.exit.val

def verifications (a : Flow.Setup) : ℚ :=
  Flow.mix a.models fun m => 1 / m.exit.val

def online (a : Flow.Setup) (u : Population.Fees) : ℚ :=
  failedDraws a * u.price.draw +
  retainedHits a * (u.price.draw + u.price.witness) +
  matrixTrials a * u.price.matrix +
  verifications a * u.price.verify

private theorem mixAdd (ms : List Flow.Model) (f g : Flow.Model → ℚ) :
    Flow.mix ms f + Flow.mix ms g = Flow.mix ms (fun m => f m + g m) := by
  unfold Flow.mix Cold.total
  induction ms with
  | nil => simp
  | cons m ms ih =>
    simp only [List.map_cons, List.sum_cons]
    rw [← ih, mul_add]
    ring

private theorem mixMul (ms : List Flow.Model) (f : Flow.Model → ℚ) (c : ℚ) :
    Flow.mix ms f * c = Flow.mix ms (fun m => f m * c) := by
  unfold Flow.mix Cold.total
  induction ms with
  | nil => simp
  | cons m ms ih =>
    simp only [List.map_cons, List.sum_cons]
    rw [add_mul, ih, mul_assoc]

/-- Split the exact initial reserve. A failed draw pays the base draw
price, while a retained draw pays that price plus the witness charge. -/
theorem split (a : Flow.Setup) (u : Population.Fees) :
    u.once + u.event.reserve a .setup = coldSetup a u + online a u := by
  change u.once + (u.test / a.accept.val + Flow.mix a.models u.event.online) = _
  rw [← add_assoc]
  refine congrArg (coldSetup a u + ·) ?_
  simp only [online, failedDraws, retainedHits, matrixTrials, verifications, mixMul, mixAdd]
  refine congrArg (Flow.mix a.models) ?_
  funext m
  simp only [Flow.Price.online, Flow.Price.block, Population.Fees.event, Population.drawIdentity]
  simp only [Rat.div_def]
  ring

end SetupCost

#print axioms SetupCost.split
