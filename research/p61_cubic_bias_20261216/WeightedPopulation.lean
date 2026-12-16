import LiftMargin

noncomputable section
namespace CubicBias
open LiftMean IntervalTarget SetupCost WordEnergy
open Population (weight)

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B)

/-- The sum is over occurrences. Equal records at two scales contribute twice. -/
theorem residual :
    (c.family.es.map IntervalEnergy.Model.R).sum ≤
      (c.family.es.length : ℚ) * (229376 * ((interval p h).card : ℚ)^7) := by
  rw [c.family.bind, ← Nat.cast_list_sum, c.family.len, ZMod.card, intervalCard c.lo,
    mul_comm]
  exact_mod_cast SignedExtension.residualMean c

theorem capacityPos :
    0 < (c.family.es.length : ℚ) * IntervalClip.W (interval p h).card (zeroLabel B) := by
  have len : 0 < c.family.es.length := by
    rw [c.family.len, ZMod.card]
    have := c.large
    omega
  exact mul_pos (by exact_mod_cast len)
    (FirstMoment.weightFloor c.family.wide c.family.zero.1 c.family.zero.2).1

theorem positive : 0 < weight c.family.es := by
  have pos := (capacityPos c).trans_le (mass c.family)
  unfold weight
  linarith

/-- A bound on the ratio of full capacity to accepted weight, before
introducing any model of the later phases. -/
theorem ratio :
    (c.family.es.length : ℚ) * IntervalClip.W (interval p h).card (zeroLabel B) /
      weight c.family.es ≤ 12 :=
  (div_le_iff₀ (positive c)).mpr (mass c.family)

/-- Any supplied pair of downstream rates satisfying the record's
inequalities can be attached to this same population. -/
theorem population (rates : Rates ((interval p h).card : ℚ)) :
    ∃ a, Prepared rates (groupSize A B) (zeroLabel B) c.family.es a ∧
      Population.Population a (interval p h).card (groupSize A B) (zeroLabel B)
        (229376 * ((interval p h).card : ℚ)^7) c.family.es := by
  have limit (e) (he : e ∈ c.family.es) := targetLimit c.family e he
  obtain ⟨a,prep⟩ := prepare rates _ (zeroLabel B) (positiveOrder A B) c.family.es
    (positive c) c.family.cap (integral c.family (binary B))
    (fun e he => by linarith [limit e he])
  have cap : groupSize A B ≤ 256 * ((interval p h).card : ℚ)^7 := by
    rw [groupSize, intervalCard c.lo]
    exact_mod_cast orderCap A B h c.wide (by rw [ZMod.card]; exact c.hi)
  refine ⟨a, prep, c.family.wide, positiveOrder A B, c.family.zero, by positivity, cap,
    ?_, ?_, c.family.fit, c.family.cap, mean c.family, residual c,
    prep.accept, prep.matched.support⟩
  · exact mul_le_mul_of_nonneg_right (by norm_num) (by positivity)
  · intro nil
    have len := c.family.len
    rw [ZMod.card, nil, List.length_nil] at len
    have := c.large
    omega

end CubicBias
#print axioms CubicBias.residual
#print axioms CubicBias.capacityPos
#print axioms CubicBias.positive
#print axioms CubicBias.ratio
#print axioms CubicBias.population
