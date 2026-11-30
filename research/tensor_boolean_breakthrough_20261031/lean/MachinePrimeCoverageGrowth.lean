import MachinePrimeCoverage

/-!
# Explicit growth envelopes for canonical prime-field coverage

These natural-number estimates expose the arity dependence of the checked
coverage denominator and the sufficient minimal-root threshold.
-/

namespace TensorBoundaryBounds

theorem dfac_le_uniform_power (m : ℕ) :
    ECDLP.L40.dfac m ≤ (2 * m + 1) ^ m := by
  unfold ECDLP.L40.dfac
  calc
    ∏ i ∈ Finset.range m, (2 * i + 1) ≤
        ∏ _i ∈ Finset.range m, (2 * m + 1) := by
      apply Finset.prod_le_prod
      intro i hi
      simp only [Finset.mem_range] at hi
      omega
    _ = (2 * m + 1) ^ m := by simp

theorem mul_le_same_base_pow_add
    (x y B a b : ℕ) (hx : x ≤ B ^ a) (hy : y ≤ B ^ b) :
    x * y ≤ B ^ (a + b) := by
  calc
    x * y ≤ B ^ a * B ^ b := Nat.mul_le_mul hx hy
    _ = B ^ (a + b) := (pow_add B a b).symm

/-- The checked linear-energy constant grows no faster than an explicit
`base^(linear arity)` envelope. -/
theorem canonical_energy_le_envelope (n : ℕ) :
    zmodCanonicalEnergyLinearConstant n ≤
      (1024 * (n + 2)) ^ (3 * (n + 1) + 3) := by
  let m := n + 1
  let B := 1024 * (n + 2)
  have mPositive : 0 < m := by omega
  have BPositive : 0 < B := by positivity
  have BAtLeastTwo : 2 ≤ B := by dsimp [B]; omega
  have oddBound : 2 * m + 1 ≤ B := by dsimp [m, B]; omega
  have eightBound : 8 ≤ B := by dsimp [B]; omega
  have sixteenBound : 16 ≤ B := by dsimp [B]; omega
  have fourBound : 4 ≤ B := by omega
  have twiceM : 2 * m ≤ B := by dsimp [m, B]; omega
  have dfacBound : ECDLP.L40.dfac m ≤ B ^ m :=
    (dfac_le_uniform_power m).trans (Nat.pow_le_pow_left oddBound m)
  have eightPower : 8 ^ m ≤ B ^ m := Nat.pow_le_pow_left eightBound m
  have termOne : ECDLP.L40.dfac m * 8 ^ m ≤ B ^ (2 * m) := by
    simpa [two_mul] using
      mul_le_same_base_pow_add _ _ B m m dfacBound eightPower
  have degreePower : 2 ^ (2 * m - 2) ≤ B ^ (2 * m - 2) :=
    Nat.pow_le_pow_left BAtLeastTwo (2 * m - 2)
  have degreeBound : zmodCanonicalDilationDegree n ≤ B ^ (2 * m + 1) := by
    unfold zmodCanonicalDilationDegree
    change (2 * m) * 2 ^ (2 * m - 2) ≤ B ^ (2 * m + 1)
    have product := mul_le_same_base_pow_add
      (2 * m) (2 ^ (2 * m - 2)) B 1 (2 * m - 2)
      (by simpa using twiceM) degreePower
    exact product.trans (Nat.pow_le_pow_right BPositive (by omega))
  have sixteenPower : 16 ^ m ≤ B ^ m := Nat.pow_le_pow_left sixteenBound m
  have fourDegree : 4 * zmodCanonicalDilationDegree n ≤ B ^ (2 * m + 2) := by
    have raw := mul_le_same_base_pow_add 4 (zmodCanonicalDilationDegree n) B 1
      (2 * m + 1) (by simpa using fourBound) degreeBound
    convert raw using 1
    ring
  have termTwo : 4 * zmodCanonicalDilationDegree n * 16 ^ m ≤
      B ^ (3 * m + 2) := by
    have raw := mul_le_same_base_pow_add _ _ B (2 * m + 2) m
      fourDegree sixteenPower
    convert raw using 1
    ring
  have termOneLarge : ECDLP.L40.dfac m * 8 ^ m ≤ B ^ (3 * m + 2) :=
    termOne.trans (Nat.pow_le_pow_right BPositive (by omega))
  unfold zmodCanonicalEnergyLinearConstant
  change ECDLP.L40.dfac m * 8 ^ m +
      4 * zmodCanonicalDilationDegree n * 16 ^ m ≤ B ^ (3 * m + 3)
  calc
    _ ≤ B ^ (3 * m + 2) + B ^ (3 * m + 2) :=
      Nat.add_le_add termOneLarge termTwo
    _ = 2 * B ^ (3 * m + 2) := by ring
    _ ≤ B * B ^ (3 * m + 2) := Nat.mul_le_mul_right _ BAtLeastTwo
    _ = B ^ (3 * m + 3) := by rw [pow_succ]; ring

/-- Explicit envelope for `D = 48 * 4^(n+1) * C_n`. -/
theorem canonical_coverage_denominator_le_envelope (n : ℕ) :
    48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n ≤
      (1024 * (n + 2)) ^ (4 * (n + 1) + 4) := by
  let m := n + 1
  let B := 1024 * (n + 2)
  have BPositive : 0 < B := by positivity
  have fortyEightBound : 48 ≤ B := by dsimp [B]; omega
  have fourBound : 4 ≤ B := by omega
  have fourPower : 4 ^ m ≤ B ^ m := Nat.pow_le_pow_left fourBound m
  have coefficientBound : 48 * 4 ^ m ≤ B ^ (m + 1) := by
    have raw := mul_le_same_base_pow_add 48 (4 ^ m) B 1 m
      (by simpa using fortyEightBound) fourPower
    simpa [add_comm] using raw
  have energyBound : zmodCanonicalEnergyLinearConstant n ≤ B ^ (3 * m + 3) := by
    simpa [m, B] using canonical_energy_le_envelope n
  change 48 * 4 ^ m * zmodCanonicalEnergyLinearConstant n ≤ B ^ (4 * m + 4)
  have raw := mul_le_same_base_pow_add
    (48 * 4 ^ m) (zmodCanonicalEnergyLinearConstant n) B
    (m + 1) (3 * m + 3) coefficientBound energyBound
  convert raw using 1
  ring

/-- The sufficient minimal-root threshold is bounded by
`(1024(n+2))^(6(n+1)+6)`, an explicit `exp(O(n log n))` envelope. -/
theorem canonical_root_threshold_le_envelope (n : ℕ) :
    2 ^ (n + 1) *
        (2 * (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n) *
          (2 * (n + 1) * 2 ^ n + 1)) ≤
      (1024 * (n + 2)) ^ (6 * (n + 1) + 6) := by
  let m := n + 1
  let B := 1024 * (n + 2)
  let D := 48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n
  have BPositive : 0 < B := by positivity
  have BAtLeastTwo : 2 ≤ B := by dsimp [B]; omega
  have twiceM : 2 * m ≤ B := by dsimp [m, B]; omega
  have twoPower : 2 ^ m ≤ B ^ m := Nat.pow_le_pow_left BAtLeastTwo m
  have twoPowerN : 2 ^ n ≤ B ^ n := Nat.pow_le_pow_left BAtLeastTwo n
  have productBound : 2 * m * 2 ^ n ≤ B ^ m := by
    have raw := mul_le_same_base_pow_add (2 * m) (2 ^ n) B 1 n
      (by simpa using twiceM) twoPowerN
    convert raw using 1
    ring
  have bracketBound : 2 * m * 2 ^ n + 1 ≤ B ^ (m + 1) := by
    calc
      2 * m * 2 ^ n + 1 ≤ B ^ m + B ^ m := by
        exact Nat.add_le_add productBound (Nat.one_le_pow m B BPositive)
      _ = 2 * B ^ m := by ring
      _ ≤ B * B ^ m := Nat.mul_le_mul_right _ BAtLeastTwo
      _ = B ^ (m + 1) := by rw [pow_succ]; ring
  have DBound : D ≤ B ^ (4 * m + 4) := by
    simpa [D, m, B] using canonical_coverage_denominator_le_envelope n
  have twoDBound : 2 * D ≤ B ^ (4 * m + 5) := by
    have raw := mul_le_same_base_pow_add 2 D B 1 (4 * m + 4)
      (by simpa using BAtLeastTwo) DBound
    convert raw using 1
    ring
  have middleBound : 2 * D * (2 * m * 2 ^ n + 1) ≤ B ^ (5 * m + 6) := by
    have raw := mul_le_same_base_pow_add (2 * D) (2 * m * 2 ^ n + 1) B
      (4 * m + 5) (m + 1) twoDBound bracketBound
    convert raw using 1
    ring
  change 2 ^ m * (2 * D * (2 * m * 2 ^ n + 1)) ≤ B ^ (6 * m + 6)
  have raw := mul_le_same_base_pow_add (2 ^ m)
    (2 * D * (2 * m * 2 ^ n + 1)) B m (5 * m + 6)
    twoPower middleBound
  convert raw using 1
  ring

/-- An explicit field-size condition forces every `(n+1)`-st root covering
`p` to exceed the sufficient canonical coverage threshold. -/
theorem canonical_root_threshold_le_of_field_large
    (p T n : ℕ)
    (rootCovers : p ≤ T ^ (n + 1))
    (fieldLarge :
      ((1024 * (n + 2)) ^ (6 * (n + 1) + 6)) ^ (n + 1) < p) :
    2 ^ (n + 1) *
        (2 * (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n) *
          (2 * (n + 1) * 2 ^ n + 1)) ≤ T := by
  let envelope := (1024 * (n + 2)) ^ (6 * (n + 1) + 6)
  have fieldLarge' : envelope ^ (n + 1) < p := by
    simpa [envelope] using fieldLarge
  have envelopeBelow : envelope < T := by
    by_contra notBelow
    have TAtMost : T ≤ envelope := by omega
    have powers := Nat.pow_le_pow_left TAtMost (n + 1)
    exact (not_lt_of_ge powers) (fieldLarge'.trans_le rootCovers)
  exact (canonical_root_threshold_le_envelope n).trans envelopeBelow.le

end TensorBoundaryBounds
