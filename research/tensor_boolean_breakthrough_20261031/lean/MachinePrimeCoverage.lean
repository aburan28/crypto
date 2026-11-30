import MachinePrimeRetry

/-!
# Explicit prime-field coverage and draw schedules

This file turns a full decomposition-count lower bound into the exact
endpoint-removed, nonzero coverage fraction consumed by the machine theorem.
The finite loss and the draw schedule remain visible in the statements.
-/

namespace TensorBoundaryBounds

noncomputable section

/-- The signed affine-coordinate encoding gives the elementary bound
`#E(K) ≤ 2 #K + 1`, hence `#E(K) ≤ 3 #K` over every nonempty finite field. -/
theorem curvePoint_card_le_three_mul_field_card
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) :
    Fintype.card W.Point ≤ 3 * Fintype.card K := by
  have encoded : Fintype.card W.Point ≤ 2 * Fintype.card K + 1 := by
    rw [← affineFullSignedTrial_accepted_card W]
    calc
      (rejectionSamplerAcceptedSeeds (affineFullSignedTrial W)).card ≤
          Fintype.card (Option (K × Bool)) := Finset.card_le_univ _
      _ = 2 * Fintype.card K + 1 := by simp [Nat.mul_comm]
  have fieldNonempty : 1 ≤ Fintype.card K := Fintype.card_pos
  omega

/-- The machine curve whose natural coefficient is the canonical residue of
`C` is definitionally the corresponding short affine curve. -/
theorem Wc_zero_val_toAffine_eq
    {p : ℕ} [Fact p.Prime] (C : ZMod p) :
    (ECDLP.L51.Wc p 0 C.val).toAffine = ECDLP.L43.shortW 0 C := by
  simp [ECDLP.L51.Wc, ECDLP.L43.shortW]

/-- A short-curve factor base above `T` has at most two points over each
x-coordinate in `T`. -/
theorem shortW_factorBase_card_le_twice
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (A B : K) (T : Finset K) :
    (ECDLP.L46.fbase (ECDLP.L43.shortW A B) (fun x ↦ x ∈ T)).card ≤
      2 * T.card := by
  classical
  let W := ECDLP.L43.shortW A B
  let F := ECDLP.L46.fbase W (fun x ↦ x ∈ T)
  have mapsTo : ∀ P ∈ F, ECDLP.L43.xco W P ∈ T := by
    intro P hP
    simp only [F, ECDLP.L46.fbase, Finset.mem_filter, Finset.mem_univ,
      true_and] at hP
    exact hP.2
  rw [show (ECDLP.L46.fbase W (fun x ↦ x ∈ T)).card = F.card by rfl]
  rw [Finset.card_eq_sum_card_fiberwise mapsTo]
  calc
    ∑ x ∈ T, (F.filter fun P ↦ ECDLP.L43.xco W P = x).card ≤
        ∑ _x ∈ T, 2 := by
      apply Finset.sum_le_sum
      intro x hx
      have subset :
          F.filter (fun P ↦ ECDLP.L43.xco W P = x) ⊆
            F.filter (fun P ↦ ECDLP.L43.xc W P = some x) := by
        intro P hP
        obtain ⟨hPF, hxco⟩ := Finset.mem_filter.mp hP
        apply Finset.mem_filter.mpr
        refine ⟨hPF, ?_⟩
        have pointNonzero : P ≠ 0 := by
          simp only [F, ECDLP.L46.fbase, Finset.mem_filter,
            Finset.mem_univ, true_and] at hPF
          exact hPF.1
        cases P with
        | zero => exact absurd rfl pointNonzero
        | some px py hxy => simpa [ECDLP.L43.xco, ECDLP.L43.xc] using hxco
      exact (Finset.card_le_card subset).trans
        (ECDLP.L43.card_fibre_le_two W F (some x))
    _ = 2 * T.card := by simp [mul_comm]

/-- The endpoint/identity loss is uniformly bounded over every dilation by
replacing the actual factor-base size with `2|T|`.  This removes the last
dilation-dependent premise from the coverage theorem. -/
theorem canonicalDilation_endpoint_loss_small
    {p : ℕ} [Fact p.Prime] (B : ZMod p) (u : (ZMod p)ˣ)
    (T : Finset (ZMod p)) (n : ℕ) (bound : ℝ)
    (uniformBudget :
      ((2 * (n + 1) * (2 * T.card) ^ n + 1 : ℕ) : ℝ) ≤ bound) :
    ((2 * (n + 1) *
        (ECDLP.L46.fbase
          (ECDLP.L43.shortW
            ((u : ZMod p) ^ 4 * 0) ((u : ZMod p) ^ 6 * B))
          (fun x ↦ x ∈ T)).card ^ n + 1 : ℕ) : ℝ) ≤ bound := by
  have factorBaseBound := shortW_factorBase_card_le_twice
    ((u : ZMod p) ^ 4 * 0) ((u : ZMod p) ^ 6 * B) T
  have powerBound :
      (ECDLP.L46.fbase
        (ECDLP.L43.shortW
          ((u : ZMod p) ^ 4 * 0) ((u : ZMod p) ^ 6 * B))
        (fun x ↦ x ∈ T)).card ^ n ≤ (2 * T.card) ^ n :=
    Nat.pow_le_pow_left factorBaseBound n
  have lossBound :
      2 * (n + 1) *
          (ECDLP.L46.fbase
            (ECDLP.L43.shortW
              ((u : ZMod p) ^ 4 * 0) ((u : ZMod p) ^ 6 * B))
            (fun x ↦ x ∈ T)).card ^ n + 1 ≤
        2 * (n + 1) * (2 * T.card) ^ n + 1 := by
    gcongr
  have lossBoundReal :
      ((2 * (n + 1) *
          (ECDLP.L46.fbase
            (ECDLP.L43.shortW
              ((u : ZMod p) ^ 4 * 0) ((u : ZMod p) ^ 6 * B))
            (fun x ↦ x ∈ T)).card ^ n + 1 : ℕ) : ℝ) ≤
        (2 * (n + 1) * (2 * T.card) ^ n + 1 : ℕ) := by
    exact_mod_cast lossBound
  exact lossBoundReal.trans uniformBudget

/-- A denominator-free natural-number budget implies the corresponding real
half-coverage ratio. -/
theorem natural_budget_gives_half_ratio
    (p D loss : ℕ) (DPositive : 0 < D)
    (budget : 2 * D * loss ≤ p) :
    (loss : ℝ) ≤ (p : ℝ) / (2 * D) := by
  rw [le_div_iff₀ (by positivity : (0 : ℝ) < 2 * D)]
  have budgetReal : ((2 * D * loss : ℕ) : ℝ) ≤ p := by
    exact_mod_cast budget
  simpa only [Nat.cast_mul, Nat.cast_ofNat, mul_assoc, mul_left_comm, mul_comm]
    using budgetReal

/-- A sufficiently large minimal root forces the complete endpoint/identity
loss budget.  The threshold is explicit in the arity and coverage denominator
and uses only the strict lower-root inequality `(T-1)^(n+1) < p`. -/
theorem endpoint_budget_of_large_minimal_root
    (p T n D : ℕ)
    (TAtLeastTwo : 2 ≤ T)
    (rootGap : (T - 1) ^ (n + 1) < p)
    (rootLarge :
      2 ^ (n + 1) *
          (2 * D * (2 * (n + 1) * 2 ^ n + 1)) ≤ T) :
    2 * D * (2 * (n + 1) * (2 * T) ^ n + 1) ≤ p := by
  let K := 2 * D * (2 * (n + 1) * 2 ^ n + 1)
  have TPositive : 0 < T := by omega
  have TPowerPositive : 0 < T ^ n := pow_pos TPositive n
  have innerBound :
      2 * (n + 1) * (2 * T) ^ n + 1 ≤
        (2 * (n + 1) * 2 ^ n + 1) * T ^ n := by
    rw [mul_pow]
    nlinarith
  have lossBound :
      2 * D * (2 * (n + 1) * (2 * T) ^ n + 1) ≤ K * T ^ n := by
    simpa [K, mul_assoc] using Nat.mul_le_mul_left (2 * D) innerBound
  have rootLarge' : 2 ^ (n + 1) * K ≤ T := by
    simpa [K] using rootLarge
  have scaledRootLarge :
      2 ^ (n + 1) * (K * T ^ n) ≤ T ^ (n + 1) := by
    calc
      2 ^ (n + 1) * (K * T ^ n) =
          (2 ^ (n + 1) * K) * T ^ n := by ring
      _ ≤ T * T ^ n := Nat.mul_le_mul_right (T ^ n) rootLarge'
      _ = T ^ (n + 1) := by rw [pow_succ]; ring
  have TDoublePred : T ≤ 2 * (T - 1) := by omega
  have powerComparison :
      T ^ (n + 1) ≤ 2 ^ (n + 1) * (T - 1) ^ (n + 1) := by
    have power := Nat.pow_le_pow_left TDoublePred (n + 1)
    simpa [mul_pow] using power
  have scaledLoss :
      2 ^ (n + 1) * (K * T ^ n) ≤
        2 ^ (n + 1) * (T - 1) ^ (n + 1) :=
    scaledRootLarge.trans powerComparison
  have KBound : K * T ^ n ≤ (T - 1) ^ (n + 1) := by
    exact Nat.le_of_mul_le_mul_left scaledLoss (pow_pos (by omega) (n + 1))
  exact (lossBound.trans KBound).trans rootGap.le

/-- A lower bound `p/(2D)` on machine-compatible points is an explicit
`1/(6D)` fraction of the curve, using only `#E(F_p) ≤ 3p`. -/
theorem half_field_coverage_gives_curve_fraction
    (p D pointCount covered : ℕ)
    (DPositive : 0 < D)
    (pointCountBound : pointCount ≤ 3 * p)
    (coverage : (p : ℝ) / (2 * D) ≤ covered) :
    (1 : ℝ) / (6 * D) * pointCount ≤ covered := by
  have denominatorPositive : (0 : ℝ) < 6 * D := by positivity
  have pointCountBoundReal : (pointCount : ℝ) ≤ 3 * p := by
    exact_mod_cast pointCountBound
  calc
    (1 : ℝ) / (6 * D) * pointCount ≤
        (1 : ℝ) / (6 * D) * (3 * p) :=
      mul_le_mul_of_nonneg_left pointCountBoundReal
        (div_nonneg (by norm_num) denominatorPositive.le)
    _ = (p : ℝ) / (2 * D) := by
      field_simp
      ring
    _ ≤ covered := coverage

/-- For density `1/(6D)`, `12D` draws per required row make the machine's
draw inequality an equality. -/
theorem reciprocal_six_density_draw_schedule
    (D required : ℕ) (DPositive : 0 < D) :
    2 * (required : ℝ) ≤
      ((1 : ℝ) / (6 * D)) * (12 * D * required : ℕ) := by
  have DNonzeroReal : (D : ℝ) ≠ 0 := by positivity
  have exactSchedule :
      ((1 : ℝ) / (6 * D)) * (12 * D * required : ℕ) =
        2 * (required : ℝ) := by
    push_cast
    field_simp
    ring
  rw [exactSchedule]

/-- Transport a real full-coverage lower bound to the selected dilated curve,
while charging exactly for endpoint removal and deletion of the identity. -/
theorem productionCoverage_preserves_half_real_lower_bound
    {p : ℕ} [Fact p.Prime] (A B : ZMod p) (u : (ZMod p)ˣ)
    (T : Finset (ZMod p)) (n : ℕ) (lower : ℝ)
    (fullCoverageLower : lower ≤
      (decompositionCoverage (ECDLP.L43.shortW A B)
        (fun x ↦ (u : ZMod p) ^ 2 * x ∈ T) n).card)
    (totalLossSmall :
      ((2 * (n + 1) *
          (ECDLP.L46.fbase
            (ECDLP.L43.shortW
              ((u : ZMod p) ^ 4 * A) ((u : ZMod p) ^ 6 * B))
            (fun x ↦ x ∈ T)).card ^ n + 1 : ℕ) : ℝ) ≤ lower / 2) :
    lower / 2 ≤
      (((decompositionCoverage
        (ECDLP.L43.shortW ((u : ZMod p) ^ 4 * A) ((u : ZMod p) ^ 6 * B))
        (fun x ↦ x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R ↦ R ≠ 0)).card : ℝ) := by
  let full := decompositionCoverage (ECDLP.L43.shortW A B)
    (fun x ↦ (u : ZMod p) ^ 2 * x ∈ T) n
  let machine := (decompositionCoverage
    (ECDLP.L43.shortW ((u : ZMod p) ^ 4 * A) ((u : ZMod p) ^ 6 * B))
    (fun x ↦ x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
    (fun R ↦ R ≠ 0)
  let loss := 2 * (n + 1) *
    (ECDLP.L46.fbase
      (ECDLP.L43.shortW
        ((u : ZMod p) ^ 4 * A) ((u : ZMod p) ^ 6 * B))
      (fun x ↦ x ∈ T)).card ^ n + 1
  have transported : full.card - loss ≤ machine.card := by
    simpa [full, machine, loss, Nat.sub_sub] using
      productionCoverage_to_machineCompatibleCoverage A B u T n
  have naturalBound : full.card ≤ machine.card + loss := by
    exact (Nat.sub_le_iff_le_add).mp transported
  have realBound : (full.card : ℝ) ≤ machine.card + loss := by
    exact_mod_cast naturalBound
  change lower / 2 ≤ (machine.card : ℝ)
  change lower ≤ (full.card : ℝ) at fullCoverageLower
  change (loss : ℝ) ≤ lower / 2 at totalLossSmall
  linarith

set_option maxHeartbeats 2000000 in
/-- On at least one twelfth of the canonical `A = 0` dilations, the checked
full-coverage theorem supplies the machine coverage fraction `1/(6D)` once
the displayed finite endpoint/identity loss is at most half the full lower
bound.  The associated draw count is the explicit integer
`12D * (2Broot + s)`.

Here `D = 48 * 4^(n+1) * C_n`; no average-energy or free density parameter
remains. -/
theorem zmodCanonical_oneTwelfth_machine_coverage_and_draws
    (modulus X n s : ℕ) [Fact modulus.Prime]
    (hn : 1 ≤ n)
    (hChar : ringChar (ZMod modulus) ≠ 2)
    (twoNonzeroBase : (2 : ZMod modulus) ≠ 0)
    (B : ZMod modulus)
    [(shortCharacterCurve 0 0 B).IsElliptic]
    (hDelta : (ECDLP.L43.shortW (0 : ZMod modulus) B).Δ ≠ 0)
    (cubicNonsingular : (27 : ZMod modulus) * B ^ 2 ≠ 0)
    (BNonzero : B ≠ 0)
    (T : Finset (ZMod modulus))
    (factorBasePositive : ∀ value ∈ T, 0 < ZMod.val value)
    (factorBaseBound : ∀ value ∈ T, ZMod.val value ≤ X)
    (TArity : 12 * n < T.card)
    (fieldLarge : 324 ≤ Fintype.card (ZMod modulus))
    (factorBaseAtLeastTwo : 2 ≤ T.card)
    (minimalRoot : (T.card - 1) ^ (n + 1) < modulus)
    (rootCovers : modulus ≤ T.card ^ (n + 1))
    (intervalShort : 3 * X < modulus)
    (arityBelow :
      3 * (2 ^ (2 * (n + 1)) * (2 * (n + 1))) ^ 2 < modulus)
    (rootLarge :
      2 ^ (n + 1) *
          (2 * (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n) *
            (2 * (n + 1) * 2 ^ n + 1)) ≤ T.card) :
    ∃ Good : Finset (ZMod modulus)ˣ,
      Fintype.card (ZMod modulus)ˣ ≤ 12 * Good.card ∧
      ∀ u ∈ Good,
        T.card ≤ 2 *
          (ECDLP.L43.fb
            ((u : ZMod modulus) ^ 4 * 0)
            ((u : ZMod modulus) ^ 6 * B) T).card ∧
        ((1 : ℝ) /
              (6 * (48 * 4 ^ (n + 1) *
                zmodCanonicalEnergyLinearConstant n))) *
              Fintype.card
                (ECDLP.L43.shortW
                  ((u : ZMod modulus) ^ 4 * 0)
                  ((u : ZMod modulus) ^ 6 * B)).Point ≤
            (((decompositionCoverage
              (ECDLP.L43.shortW
                ((u : ZMod modulus) ^ 4 * 0)
                ((u : ZMod modulus) ^ 6 * B))
              (fun x ↦ x ∈ T ∧ x ≠ (T.card : ZMod modulus)) n).filter
              (fun R ↦ R ≠ 0)).card : ℝ) ∧
          2 * (((2 * sInf {root | modulus ≤ root ^ (n + 1)} + s : ℕ) : ℝ)) ≤
            ((1 : ℝ) /
              (6 * (48 * 4 ^ (n + 1) *
                zmodCanonicalEnergyLinearConstant n))) *
              (12 * (48 * 4 ^ (n + 1) *
                zmodCanonicalEnergyLinearConstant n) *
                (2 * sInf {root | modulus ≤ root ^ (n + 1)} + s) : ℕ) := by
  have constantPositive : 0 < zmodCanonicalEnergyLinearConstant n := by
    unfold zmodCanonicalEnergyLinearConstant
    exact Nat.add_pos_left
      (Nat.mul_pos (Finset.prod_pos fun _ _ ↦ by omega) (pow_pos (by omega) _)) _
  have DPositive :
      0 < 48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n := by
    positivity
  have uniformEndpointBudget := endpoint_budget_of_large_minimal_root
    modulus T.card n
    (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n)
    factorBaseAtLeastTwo minimalRoot rootLarge
  have uniformEndpointBudgetReal := natural_budget_gives_half_ratio
    modulus
    (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n)
    (2 * (n + 1) * (2 * T.card) ^ n + 1)
    DPositive uniformEndpointBudget
  obtain ⟨Good, goodCard, goodProperty⟩ :=
    zmodCanonical_oneTwelfth_linear_decomposition_coverage
      modulus X n hn hChar twoNonzeroBase B hDelta cubicNonsingular BNonzero T
      factorBasePositive factorBaseBound TArity fieldLarge factorBaseAtLeastTwo
      minimalRoot rootCovers intervalShort arityBelow
  refine ⟨Good, goodCard, ?_⟩
  intro u hu
  obtain ⟨factorBaseLarge, _, fullCoverage⟩ := goodProperty u hu
  refine ⟨factorBaseLarge, ?_⟩
  have totalLossSmall := canonicalDilation_endpoint_loss_small
    B u T n
    ((modulus : ℝ) /
      (2 * (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n)))
    (by
      simpa only [Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat] using
        uniformEndpointBudgetReal)
  have fullCoverage' :
      (modulus : ℝ) /
          (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n) ≤
        (decompositionCoverage (ECDLP.L43.shortW (0 : ZMod modulus) B)
          (fun x ↦ (u : ZMod modulus) ^ 2 * x ∈ T) n).card := by
    simpa [decompositionCoverage] using fullCoverage
  have totalLossSmall' :
      ((2 * (n + 1) *
          (ECDLP.L46.fbase
            (ECDLP.L43.shortW
              ((u : ZMod modulus) ^ 4 * 0)
              ((u : ZMod modulus) ^ 6 * B))
            (fun x ↦ x ∈ T)).card ^ n + 1 : ℕ) : ℝ) ≤
        ((modulus : ℝ) /
          (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n)) / 2 := by
    simpa [div_div, mul_comm] using totalLossSmall
  have machineHalf :=
    productionCoverage_preserves_half_real_lower_bound
      (0 : ZMod modulus) B u T n
      ((modulus : ℝ) /
        (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n))
      fullCoverage' totalLossSmall'
  have machineLower :
      (modulus : ℝ) /
          (2 * (48 * 4 ^ (n + 1) *
            zmodCanonicalEnergyLinearConstant n)) ≤
        (((decompositionCoverage
          (ECDLP.L43.shortW
            ((u : ZMod modulus) ^ 4 * 0)
            ((u : ZMod modulus) ^ 6 * B))
          (fun x ↦ x ∈ T ∧ x ≠ (T.card : ZMod modulus)) n).filter
          (fun R ↦ R ≠ 0)).card : ℝ) := by
    simpa [div_div, mul_comm] using machineHalf
  have pointCountBound :
      Fintype.card
          (ECDLP.L43.shortW
            ((u : ZMod modulus) ^ 4 * 0)
            ((u : ZMod modulus) ^ 6 * B)).Point ≤
        3 * modulus := by
    have encoded := curvePoint_card_le_three_mul_field_card
      (ECDLP.L43.shortW
        ((u : ZMod modulus) ^ 4 * 0)
        ((u : ZMod modulus) ^ 6 * B))
    rw [ZMod.card] at encoded
    exact encoded
  refine ⟨?_, ?_⟩
  · have machineLower' :
        (modulus : ℝ) /
            (2 * ((48 * 4 ^ (n + 1) *
              zmodCanonicalEnergyLinearConstant n : ℕ) : ℝ)) ≤
          (((decompositionCoverage
            (ECDLP.L43.shortW
              ((u : ZMod modulus) ^ 4 * 0)
              ((u : ZMod modulus) ^ 6 * B))
            (fun x ↦ x ∈ T ∧ x ≠ (T.card : ZMod modulus)) n).filter
            (fun R ↦ R ≠ 0)).card : ℝ) := by
      simpa only [Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat] using machineLower
    have fraction := half_field_coverage_gives_curve_fraction
      modulus
      (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n)
      (Fintype.card
        (ECDLP.L43.shortW
          ((u : ZMod modulus) ^ 4 * 0)
          ((u : ZMod modulus) ^ 6 * B)).Point)
      ((decompositionCoverage
        (ECDLP.L43.shortW
          ((u : ZMod modulus) ^ 4 * 0)
          ((u : ZMod modulus) ^ 6 * B))
        (fun x ↦ x ∈ T ∧ x ≠ (T.card : ZMod modulus)) n).filter
        (fun R ↦ R ≠ 0)).card
      DPositive pointCountBound machineLower'
    simpa only [Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat] using fraction
  · simpa only [Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat] using
      reciprocal_six_density_draw_schedule
        (48 * 4 ^ (n + 1) * zmodCanonicalEnergyLinearConstant n)
        (2 * sInf {root | modulus ≤ root ^ (n + 1)} + s) DPositive

end

end TensorBoundaryBounds
