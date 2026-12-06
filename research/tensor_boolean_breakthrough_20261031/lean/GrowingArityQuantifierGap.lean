import MachinePrimeCoverageGrowth

/-!
# Fixed arity does not imply a growing-arity rate

The pinned upstream theorem `ECDLP.L104R.subexponentialRate_all` has the
quantifier order

`∀ m, ∃ M_m, ∀ k ≥ 1, ∃ C_{m,k}, ∀ L, time(M_m,L) ≤ C_{m,k} 2^(L/k)`.

This file isolates the corresponding cost-function quantifiers.  It proves
that pointwise subexponentiality at every fixed arity does not by itself imply
a subexponential bound along a growing arity schedule.  The counterexample is
only a logical model of the quantifier order; it is not a lower bound for the
upstream ECDLP machine.

The paper's `v2/paper.pdf`, Section 7, recognizes this distinction and instead
uses its conditional Proposition 7.2, whose engine-cost constants are uniform
in `m`.  `uniform_implies_along_schedule` records the elementary positive
bridge that such a uniform theorem must ultimately support.
-/

namespace TensorBoundaryBounds

/-- A subexponential bound at every fixed arity.  The constant may depend on
both the arity `m` and the requested denominator `k`. -/
def PointwiseSubexponential (cost : ℕ → ℕ → ℕ) : Prop :=
  ∀ m k, 1 ≤ k → ∃ C, ∀ L, cost m L ≤ C * 2 ^ (L / k)

/-- A subexponential bound after substituting a possibly growing arity
schedule. -/
def AlongScheduleSubexponential
    (cost : ℕ → ℕ → ℕ) (schedule : ℕ → ℕ) : Prop :=
  ∀ k, 1 ≤ k → ∃ C, ∀ L, cost (schedule L) L ≤ C * 2 ^ (L / k)

/-- A deliberately strong uniform version: the same constant works for every
arity.  This is sufficient for every growing schedule. -/
def UniformSubexponential (cost : ℕ → ℕ → ℕ) : Prop :=
  ∀ k, 1 ≤ k → ∃ C, ∀ m L, cost m L ≤ C * 2 ^ (L / k)

theorem uniform_implies_along_schedule
    {cost : ℕ → ℕ → ℕ} (h : UniformSubexponential cost)
    (schedule : ℕ → ℕ) : AlongScheduleSubexponential cost schedule := by
  intro k hk
  obtain ⟨C, hC⟩ := h k hk
  exact ⟨C, fun L ↦ hC (schedule L) L⟩

/-- A reusable form of a uniform engine theorem: every arity and input length
is bounded by the same explicit binary-exponent function. -/
def UniformBinaryExponentBound
    (cost exponent : ℕ → ℕ → ℕ) : Prop :=
  ∀ m L, cost m L ≤ 2 ^ exponent m L

/-- The exponent supplied by a uniform engine theorem is sublinear after the
chosen growing-arity schedule is substituted.  The additive constant may
depend on the requested denominator, but not on the input length. -/
def ScheduleExponentSublinear
    (exponent : ℕ → ℕ → ℕ) (schedule : ℕ → ℕ) : Prop :=
  ∀ k, 1 ≤ k → ∃ b, ∀ L, exponent (schedule L) L ≤ b + L / k

/-- Exact positive bridge needed after formalizing a uniform engine bound:
an explicit uniformly bounded exponent that is sublinear on the selected
schedule gives the required `2^(L/k)` bound, including its multiplicative
constant. -/
theorem uniform_exponent_bound_implies_along_schedule
    {cost exponent : ℕ → ℕ → ℕ} {schedule : ℕ → ℕ}
    (hcost : UniformBinaryExponentBound cost exponent)
    (hexponent : ScheduleExponentSublinear exponent schedule) :
    AlongScheduleSubexponential cost schedule := by
  intro k hk
  obtain ⟨b, hb⟩ := hexponent k hk
  refine ⟨2 ^ b, fun L ↦ ?_⟩
  calc
    cost (schedule L) L ≤ 2 ^ exponent (schedule L) L :=
      hcost (schedule L) L
    _ ≤ 2 ^ (b + L / k) := Nat.pow_le_pow_right (by omega) (hb L)
    _ = 2 ^ b * 2 ^ (L / k) := pow_add 2 b (L / k)

/-- The quantifier order in a pointwise fixed-arity bound does not imply the
growing diagonal `m = L`.  Here every fixed row has constant cost `2^m`, but
the diagonal is exponential in `L`. -/
theorem pointwise_does_not_imply_growing_diagonal :
    PointwiseSubexponential (fun m _L ↦ 2 ^ m) ∧
      ¬ AlongScheduleSubexponential (fun m _L ↦ 2 ^ m) id := by
  constructor
  · intro m k hk
    refine ⟨2 ^ m, fun L ↦ ?_⟩
    have oneLe : 1 ≤ 2 ^ (L / k) := Nat.one_le_two_pow
    calc
      2 ^ m = 2 ^ m * 1 := by simp
      _ ≤ 2 ^ m * 2 ^ (L / k) := Nat.mul_le_mul_left _ oneLe
  · intro diagonal
    obtain ⟨C, hC⟩ := diagonal 2 (by omega)
    let r := C + 1
    have bound := hC (2 * r)
    have half : 2 * r / 2 = r := by omega
    change 2 ^ (2 * r) ≤ C * 2 ^ (2 * r / 2) at bound
    rw [half, show 2 * r = r + r by omega, pow_add] at bound
    have C_lt : C < 2 ^ r := C.lt_two_pow_self.trans_le
      (Nat.pow_le_pow_right (by omega) (by dsimp [r]; omega))
    have strict : C * 2 ^ r < 2 ^ r * 2 ^ r := by
      exact Nat.mul_lt_mul_of_pos_right C_lt (pow_pos (by omega) r)
    omega

end TensorBoundaryBounds
