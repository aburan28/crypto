import GrowingArityQuantifierGap

/-!
# Exact balance for a uniform growing-arity exponent

This file isolates the arithmetic used after a uniform decomposition-engine
bound has been proved.  `rate L` represents the square root of the engine's
denominator gain.  The schedule chooses `m = rate L`; the three exponent terms
model the engine, dense relation/linear algebra, and charged overhead.

The result is conditional on an actual uniform exponent bound.  In the pinned
paper, Section 7 Proposition 7.2 is the paper-level source for that premise
under (E) and (N).  No theorem here supplies or removes those assumptions.
-/

namespace TensorBoundaryBounds

/-- The scheduled exponent eventually meets every `L / k` target. -/
def EventuallyScheduleExponentSublinear
    (exponent : ℕ → ℕ → ℕ) (schedule : ℕ → ℕ) : Prop :=
  ∀ k, 1 ≤ k → ∃ L₀, ∀ L, L₀ ≤ L → exponent (schedule L) L ≤ L / k

/-- A finite prefix can always be absorbed into the multiplicative constant
of the global `2^(L/k)` statement. -/
theorem eventually_schedule_exponent_sublinear_implies_global
    {exponent : ℕ → ℕ → ℕ} {schedule : ℕ → ℕ}
    (h : EventuallyScheduleExponentSublinear exponent schedule) :
    ScheduleExponentSublinear exponent schedule := by
  intro k hk
  obtain ⟨L₀, hL₀⟩ := h k hk
  let b := ∑ L ∈ Finset.range L₀, exponent (schedule L) L
  refine ⟨b, fun L ↦ ?_⟩
  by_cases hsmall : L < L₀
  · have hmem : L ∈ Finset.range L₀ := Finset.mem_range.mpr hsmall
    have hprefix : exponent (schedule L) L ≤ b := by
      dsimp [b]
      exact Finset.single_le_sum (fun i _ ↦ Nat.zero_le (exponent (schedule i) i)) hmem
    exact hprefix.trans (Nat.le_add_right b (L / k))
  · have hlarge : L₀ ≤ L := by omega
    have htail := hL₀ L hlarge
    omega

/-- `rate` eventually dominates every fixed multiple of a coefficient. -/
def RateEventuallyDominates (rate : ℕ → ℕ) (coefficient : ℕ) : Prop :=
  ∀ k, 1 ≤ k → ∃ L₀, ∀ L, L₀ ≤ L → coefficient * k ≤ rate L

/-- The exact exponent template used by the balance proof.  At
`m = rate L`, the engine term and the two downstream terms all have scale
`L / rate L`, up to the displayed absolute coefficients. -/
def PaperBalancedExponent
    (engineCoeff linearCoeff overheadCoeff : ℕ) (rate : ℕ → ℕ)
    (m L : ℕ) : ℕ :=
  engineCoeff * (m * L / (rate L * rate L)) +
    linearCoeff * (L / m) + overheadCoeff * (L / rate L)

theorem paperBalancedExponent_on_schedule
    (engineCoeff linearCoeff overheadCoeff : ℕ) (rate : ℕ → ℕ)
    (L : ℕ) (hrate : 0 < rate L) :
    PaperBalancedExponent engineCoeff linearCoeff overheadCoeff rate (rate L) L =
      (engineCoeff + linearCoeff + overheadCoeff) * (L / rate L) := by
  rw [PaperBalancedExponent, Nat.mul_div_mul_left L (rate L) hrate]
  ring

/-- If the scheduled denominator eventually dominates every fixed multiple
of the total coefficient, the complete balanced exponent is eventually below
`L/k` for every requested `k`. -/
theorem paperBalancedExponent_eventually_sublinear
    (engineCoeff linearCoeff overheadCoeff : ℕ) (rate : ℕ → ℕ)
    (hcoeff : 0 < engineCoeff + linearCoeff + overheadCoeff)
    (hrate : RateEventuallyDominates rate
      (engineCoeff + linearCoeff + overheadCoeff)) :
    EventuallyScheduleExponentSublinear
      (PaperBalancedExponent engineCoeff linearCoeff overheadCoeff rate) rate := by
  intro k hk
  obtain ⟨L₀, hL₀⟩ := hrate k hk
  refine ⟨L₀, fun L hL ↦ ?_⟩
  let C := engineCoeff + linearCoeff + overheadCoeff
  have hdom : C * k ≤ rate L := hL₀ L hL
  have hden : 0 < C * k := Nat.mul_pos hcoeff hk
  have hratePos : 0 < rate L := hden.trans_le hdom
  rw [paperBalancedExponent_on_schedule _ _ _ _ L hratePos]
  calc
    C * (L / rate L) ≤ C * L / rate L :=
      Nat.mul_div_le_mul_div_assoc C L (rate L)
    _ ≤ C * L / (C * k) := Nat.div_le_div_left hdom hden
    _ = L / k := by
      rw [Nat.mul_div_mul_left L k hcoeff]

/-- Global all-length form of the exact balance, including the finite-prefix
constant required by `ScheduleExponentSublinear`. -/
theorem paperBalancedExponent_schedule_sublinear
    (engineCoeff linearCoeff overheadCoeff : ℕ) (rate : ℕ → ℕ)
    (hcoeff : 0 < engineCoeff + linearCoeff + overheadCoeff)
    (hrate : RateEventuallyDominates rate
      (engineCoeff + linearCoeff + overheadCoeff)) :
    ScheduleExponentSublinear
      (PaperBalancedExponent engineCoeff linearCoeff overheadCoeff rate) rate :=
  eventually_schedule_exponent_sublinear_implies_global
    (paperBalancedExponent_eventually_sublinear
      engineCoeff linearCoeff overheadCoeff rate hcoeff hrate)

/-- End-to-end cost-form bridge: once an actual cost is uniformly bounded by
the balanced exponent, the growing schedule has the exact pointwise
subexponential form used by the machine theorem. -/
theorem paper_balanced_cost_along_schedule
    {cost : ℕ → ℕ → ℕ}
    (engineCoeff linearCoeff overheadCoeff : ℕ) (rate : ℕ → ℕ)
    (hcost : UniformBinaryExponentBound cost
      (PaperBalancedExponent engineCoeff linearCoeff overheadCoeff rate))
    (hcoeff : 0 < engineCoeff + linearCoeff + overheadCoeff)
    (hrate : RateEventuallyDominates rate
      (engineCoeff + linearCoeff + overheadCoeff)) :
    AlongScheduleSubexponential cost rate :=
  uniform_exponent_bound_implies_along_schedule hcost
    (paperBalancedExponent_schedule_sublinear
      engineCoeff linearCoeff overheadCoeff rate hcoeff hrate)

end TensorBoundaryBounds
