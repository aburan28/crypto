import Wire

namespace ClockLink
open Turing IntervalLength

/-- Sum the steps in the machine's correct output runs, including empty answers. -/
noncomputable def runSteps
    (M : TM2ComputableInTime ECDLP109.enc ECDLP109.encCount (ECDLP109.count 7))
    {p h : ℕ} (qs : List (Query p h)) : ℕ :=
  (qs.map fun q => (M.outputsFun q.input).steps).sum

variable (M : TM2ComputableInTime ECDLP109.enc ECDLP109.encCount (ECDLP109.count 7))
    {p h C k A : ℕ}

theorem metered (qs : List (Query p h)) :
    runSteps M qs ≤ Population.ticks M.time (qs.map Query.frame) := by
  induction qs with
  | nil => exact le_rfl
  | cons q rest ih =>
    have t := (M.outputsFun q.input).steps_le_m.trans_eq (congrArg M.time (wire q))
    simp only [runSteps, Population.ticks, List.map_cons, List.sum_cons] at *
    exact Nat.add_le_add t ih

theorem listBound (hh : 1 ≤ h) (lo : h^7 ≤ p) (hi : p < (h+1)^7)
    (rate : ∀ n, M.time n ≤ C * 2^(n/42)) (qs : List (Query p h)) :
    runSteps M qs ≤ qs.length * (C * 2 * (h+1)) := by
  have t := Population.totalTicks hh lo hi rate (qs.map Query.frame)
  rw [List.length_map] at t
  exact (metered M qs).trans t

/-- Supply actual call lists for the two variable charges. The price of
simulation and work around each call is still a hypothesis. -/
def priced (qs : List (Query p h)) (k A : ℕ) (v : ℚ) : Prop :=
  qs.length ≤ 1 + 7 * (width (h+1) + 1) ∧
    v ≤ (((A*(h+1) + A*runSteps M qs) * (width p + 1)^k : ℕ) : ℚ)

theorem asBundle {qs : List (Query p h)} {v : ℚ} (price : priced M qs k A v) :
    Population.Bundle M.time p h k A v := by
  refine ⟨qs.map Query.frame, by simpa using price.1, price.2.trans ?_⟩
  exact Rat.natCast_le_natCast.mpr (Nat.mul_le_mul_right _ (Nat.add_le_add_left
    (Nat.mul_le_mul_left A (metered M qs)) _))

/-- A sufficient interface stated without the machine's budget function. -/
theorem asCosts (u : Population.Fees) (draw extra : List (Query p h))
    (test : u.test ≤ ((A*(h+1)*(width p+1)^k:ℕ):ℚ))
    (once : u.once ≤ ((A*(h+1)^2*(width p+1)^k:ℕ):ℚ))
    (root : priced M draw k A u.price.draw)
    (witness : priced M extra k A u.price.witness)
    (matrix : u.price.matrix ≤ ((A*(h+1)^2*(width p+1)^k:ℕ):ℚ))
    (verify : u.price.verify ≤ ((A*(h+1)^2*(width p+1)^k:ℕ):ℚ)) :
    Population.Costs u M.time p h k A :=
  ⟨test, once, asBundle M root, asBundle M witness, matrix, verify⟩

end ClockLink
#print axioms ClockLink.metered
#print axioms ClockLink.listBound
#print axioms ClockLink.asBundle
#print axioms ClockLink.asCosts
