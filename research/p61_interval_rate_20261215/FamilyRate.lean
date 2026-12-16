import MachineTime
import ECDLPv2.L132_Final

namespace ClockLink
open Turing IntervalLength

/-- The upper endpoint is attained for reduced data. No curve equation is
required for this bound on the length of the encoding. -/
theorem frameLimit (f : Population.Frame (2^61-1) 420) :
    Population.length f ≤ 380 := by
  have bits : f.bits ≤ 70 := f.pre
  have small (x : ℕ) (hx : x < 2^61-1) : width x ≤ 61 :=
    (width_le_iff x 61).mpr (lt_trans hx (by decide))
  obtain ⟨a,b,x,y⟩ := f.small
  have := small _ a
  have := small _ b
  have := small _ x
  have := small _ y
  unfold Population.length full
  rw [p61.2.2.1]
  omega

/-- Use the discrete length multiplier, without assuming monotonicity of time. -/
theorem localCap
    (M : TM2ComputableInTime ECDLP109.enc ECDLP109.encCount (ECDLP109.count 7))
    {C : ℕ} (rate : ∀ n, M.time n ≤ C * 2^(n/42)) (q : Query (2^61-1) 420) :
    (M.outputsFun q.input).steps ≤ C * 512 := by
  have w := (wire q).trans_le (frameLimit q.frame)
  have e : (ECDLP109.enc q.input).length / 42 ≤ 9 := by omega
  have r := (M.outputsFun q.input).steps_le_m.trans (rate _)
  exact r.trans (Nat.mul_le_mul_left C (Nat.pow_le_pow_right (by decide) e))

/-- One timed counting machine and one rate constant work across all sizes.
For fixed price parameters, the family and its P-61 specialization share K.
Population and Costs remain explicit hypotheses of the expected work bound. -/
theorem joint :
    ∃ M : TM2ComputableInTime ECDLP109.enc ECDLP109.encCount (ECDLP109.count 7),
    (∀ k, Finite (M.tm.Γ k)) ∧ ∃ C : ℕ,
    (∀ n, M.time n ≤ C * 2^(n/42)) ∧
    (∀ p h : ℕ, 1 ≤ h → h^7 ≤ p → p < (h+1)^7 → ∀ qs : List (Query p h),
      runSteps M qs ≤ qs.length * (C * 2 * (h+1))) ∧
    (∀ q : Query (2^61-1) 420, (M.outputsFun q.input).steps ≤ C * 512) ∧
    ∀ k A : ℕ, ∃ K : ℕ,
      (∀ h p : ℕ, 1 ≤ h → h^7 ≤ p → p < (h+1)^7 →
        ∀ u a r z R es, Population.Population a h r z R es →
          Population.Costs u M.time p h k A → Population.Ceiling a u p K) ∧
      (∀ u a R es, Population.Population a 420 2305843010027268529 1 R es →
        Population.Costs u M.time (2^61-1) 420 k A →
          Population.Ceiling a u (2^61-1) K) := by
  obtain ⟨M, finite, rates⟩ := ECDLP.L132.countingRate_ge2 6 (by decide)
  obtain ⟨C, rate⟩ := rates 42 (by decide)
  refine ⟨M, finite, C, rate, fun _ _ hh lo hi => listBound M hh lo hi rate,
    localCap M rate, ?_⟩
  intro k A
  obtain ⟨K, bound⟩ := Population.family k A M.time ⟨C, rate⟩
  exact ⟨K, bound, fun u a R es =>
    bound 420 (2^61-1) (by decide) p61.1 p61.2.1 u a _ _ R es⟩

end ClockLink
#print axioms ECDLP.L132.countingRate_ge2
#print axioms ClockLink.frameLimit
#print axioms ClockLink.localCap
#print axioms ClockLink.joint
