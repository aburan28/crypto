import UniformScheduleBalance

/-!
# Certificate interface for an eventual uniform engine bound

The uniform estimate quoted in the pinned paper's Proposition 7.2 applies
only after a length threshold and only for `2 ≤ m ≤ L`.  This file gives that
quantifier shape an exact Lean interface and proves that its finite exceptional
prefix is harmless once the schedule is eventually admissible.

This is a consumer theorem.  It does not construct the certificate supplied
on paper from assumptions (E) and (N).
-/

namespace TensorBoundaryBounds

/-- One length threshold works for every admitted arity. -/
def EventualUniformBinaryExponentBound
    (cost exponent : ℕ → ℕ → ℕ) : Prop :=
  ∃ L₀, ∀ m L, L₀ ≤ L → 2 ≤ m → m ≤ L →
    cost m L ≤ 2 ^ exponent m L

/-- The chosen growing arity eventually lies in the range accepted by the
uniform engine theorem. -/
def EventuallyAdmissibleSchedule (schedule : ℕ → ℕ) : Prop :=
  ∃ L₀, ∀ L, L₀ ≤ L → 2 ≤ schedule L ∧ schedule L ≤ L

/-- An eventual uniform engine certificate plus scheduled sublinearity gives
the global all-length rate.  All exceptional input lengths are charged to the
explicit finite-prefix constant. -/
theorem eventual_uniform_engine_certificate_implies_along_schedule
    {cost exponent : ℕ → ℕ → ℕ} {schedule : ℕ → ℕ}
    (hcost : EventualUniformBinaryExponentBound cost exponent)
    (hadmissible : EventuallyAdmissibleSchedule schedule)
    (hexponent : ScheduleExponentSublinear exponent schedule) :
    AlongScheduleSubexponential cost schedule := by
  intro k hk
  obtain ⟨b, hb⟩ := hexponent k hk
  obtain ⟨Lcost, hcost⟩ := hcost
  obtain ⟨Lschedule, hschedule⟩ := hadmissible
  let L₀ := max Lcost Lschedule
  let prefixCost := ∑ L ∈ Finset.range L₀, cost (schedule L) L
  refine ⟨2 ^ b + prefixCost, fun L ↦ ?_⟩
  by_cases hsmall : L < L₀
  · have hmem : L ∈ Finset.range L₀ := Finset.mem_range.mpr hsmall
    have hprefix : cost (schedule L) L ≤ prefixCost := by
      dsimp [prefixCost]
      exact Finset.single_le_sum (fun i _ ↦ Nat.zero_le (cost (schedule i) i)) hmem
    have oneLe : 1 ≤ 2 ^ (L / k) := Nat.one_le_two_pow
    calc
      cost (schedule L) L ≤ prefixCost := hprefix
      _ ≤ 2 ^ b + prefixCost := Nat.le_add_left prefixCost (2 ^ b)
      _ = (2 ^ b + prefixCost) * 1 := by simp
      _ ≤ (2 ^ b + prefixCost) * 2 ^ (L / k) :=
        Nat.mul_le_mul_left _ oneLe
  · have hlarge : L₀ ≤ L := by omega
    have hcostLarge : Lcost ≤ L := (Nat.le_max_left _ _).trans hlarge
    have hscheduleLarge : Lschedule ≤ L := (Nat.le_max_right _ _).trans hlarge
    have hadm := hschedule L hscheduleLarge
    calc
      cost (schedule L) L ≤ 2 ^ exponent (schedule L) L :=
        hcost (schedule L) L hcostLarge hadm.1 hadm.2
      _ ≤ 2 ^ (b + L / k) := Nat.pow_le_pow_right (by omega) (hb L)
      _ = 2 ^ b * 2 ^ (L / k) := pow_add 2 b (L / k)
      _ ≤ (2 ^ b + prefixCost) * 2 ^ (L / k) := by
        exact Nat.mul_le_mul_right _ (Nat.le_add_right (2 ^ b) prefixCost)

/-- Specialization to the exact balanced exponent.  It separates the only
engine-specific premise (`hcost`) from the already checked balance and rate
growth obligations. -/
theorem eventual_paper_engine_certificate_implies_along_schedule
    {cost : ℕ → ℕ → ℕ}
    (engineCoeff linearCoeff overheadCoeff : ℕ) (rate : ℕ → ℕ)
    (hcost : EventualUniformBinaryExponentBound cost
      (PaperBalancedExponent engineCoeff linearCoeff overheadCoeff rate))
    (hadmissible : EventuallyAdmissibleSchedule rate)
    (hcoeff : 0 < engineCoeff + linearCoeff + overheadCoeff)
    (hrate : RateEventuallyDominates rate
      (engineCoeff + linearCoeff + overheadCoeff)) :
    AlongScheduleSubexponential cost rate :=
  eventual_uniform_engine_certificate_implies_along_schedule
    hcost hadmissible
    (paperBalancedExponent_schedule_sublinear
      engineCoeff linearCoeff overheadCoeff rate hcoeff hrate)

end TensorBoundaryBounds
