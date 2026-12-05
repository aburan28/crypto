import CollectorBinding
import ECDLP.L46_Final
import ECDLP.L104_Final

/-!
# Boundary loss and the executable decomposition machine

The production nondegeneracy theorem uses a positive interval, while the
machine proved in `ECDLP.L104_Final` searches the canonical half-open interval
starting at zero.  This file records the exact finite loss caused by shrinking
a factor base and the semantic implication from a decomposition in a smaller
base to nonemptiness of the machine language.
-/

namespace TensorBoundaryBounds

noncomputable section

open scoped BigOperators

/-- Curve points admitting an ordered generic decomposition over `P`. -/
noncomputable def decompositionCoverage
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (n : ℕ) :
    Finset W.Point :=
  Finset.univ.filter fun R ↦ (ECDLP.L46.Dec W P n R).Nonempty

/-- Enlarging the coordinate predicate can only enlarge `Dec`. -/
theorem dec_mono
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) {P Q : K → Prop} (n : ℕ)
    (hQP : ∀ x, Q x → P x) (R : W.Point) :
    ECDLP.L46.Dec W Q n R ⊆ ECDLP.L46.Dec W P n R := by
  classical
  intro t ht
  simp only [ECDLP.L46.Dec, ECDLP.L46.fbase, Finset.mem_filter,
    Fintype.mem_piFinset, Finset.mem_univ, true_and] at ht ⊢
  exact ⟨fun i ↦ ⟨(ht.1 i).1, hQP _ (ht.1 i).2⟩, ht.2⟩

/-- Consequently, decomposition coverage is monotone in the factor base. -/
theorem decompositionCoverage_mono
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) {P Q : K → Prop} (n : ℕ)
    (hQP : ∀ x, Q x → P x) :
    decompositionCoverage W Q n ⊆ decompositionCoverage W P n := by
  classical
  intro R hR
  simp only [decompositionCoverage, Finset.mem_filter, Finset.mem_univ,
    true_and] at hR ⊢
  exact hR.mono (dec_mono W n hQP R)

/-- A discrete mean-value bound for natural powers.  If `b ≤ a ≤ b+d`,
then increasing the base by at most `d` increases its `m`-th power by at
most `m d a^(m-1)`. -/
theorem pow_sub_pow_le_linear (a b d m : ℕ) (hba : b ≤ a) (hab : a ≤ b + d) :
    a ^ m - b ^ m ≤ m * d * a ^ (m - 1) := by
  have pow_le_pow_add_linear : ∀ m : ℕ,
      a ^ m ≤ b ^ m + m * d * a ^ (m - 1) := by
    intro exponent
    induction exponent with
    | zero => simp
    | succ exponent inductionHypothesis =>
        by_cases exponentZero : exponent = 0
        · subst exponent
          simpa using hab
        · rw [pow_succ]
          have powerStep : a ^ (exponent - 1) * a = a ^ exponent := by
            rw [← pow_succ]
            congr
            omega
          calc
            a ^ exponent * a ≤
                (b ^ exponent + exponent * d * a ^ (exponent - 1)) * a :=
              Nat.mul_le_mul_right a inductionHypothesis
            _ = b ^ exponent * a + exponent * d * a ^ exponent := by
              rw [add_mul, mul_assoc (exponent * d), powerStep]
            _ ≤ b ^ exponent * (b + d) + exponent * d * a ^ exponent := by
              gcongr
            _ ≤ b ^ (exponent + 1) + d * a ^ exponent +
                exponent * d * a ^ exponent := by
              rw [mul_add, pow_succ]
              rw [mul_comm (b ^ exponent) d]
              exact Nat.add_le_add_right
                (Nat.add_le_add_left
                  (Nat.mul_le_mul_left d (pow_le_pow_left' hba exponent))
                  (b ^ (exponent + 1)))
                (exponent * d * a ^ exponent)
            _ = b ^ (exponent + 1) + (exponent + 1) * d * a ^ exponent := by
              ring
            _ = b ^ (exponent + 1) +
                (exponent + 1) * d * a ^ ((exponent + 1) - 1) := by simp
  rw [Nat.sub_le_iff_le_add, Nat.add_comm]
  exact pow_le_pow_add_linear m

/-- Characterization of the least integral root from the two adjacent power
inequalities used by the production minimal-root factor base. -/
theorem minimalIntegralRoot_eq (p root m : ℕ)
    (below : (root - 1) ^ m < p) (covers : p ≤ root ^ m) :
    sInf {candidate | p ≤ candidate ^ m} = root := by
  apply (csInf_eq_iff
    (show Set.Nonempty {candidate : ℕ | p ≤ candidate ^ m} from ⟨root, covers⟩)
    root).2
  refine ⟨covers, ?_⟩
  intro candidate candidateCovers
  change p ≤ candidate ^ m at candidateCovers
  by_contra notLe
  have candidateLe : candidate ≤ root - 1 := by omega
  have powerLe : candidate ^ m ≤ (root - 1) ^ m :=
    Nat.pow_le_pow_left candidateLe m
  omega

/-- Once the positive endpoint is removed, a minimal-root factor base lies in
the exact half-open interval searched by the upstream machine. -/
theorem endpoint_removed_predicate_le_machine
    {p : ℕ} [Fact p.Prime] (n : ℕ) (T : Finset (ZMod p))
    (cardBelow : T.card < p)
    (minimalRoot : (T.card - 1) ^ (n + 1) < p)
    (rootCovers : p ≤ T.card ^ (n + 1))
    (memberBound : ∀ x ∈ T, x.val ≤ T.card) :
    ∀ x, (x ∈ T ∧ x ≠ (T.card : ZMod p)) →
      x.val < sInf {root | p ≤ root ^ (n + 1)} := by
  have rootIdentity := minimalIntegralRoot_eq p T.card (n + 1)
    minimalRoot rootCovers
  rw [rootIdentity]
  intro x hx
  have le := memberBound x hx.1
  apply lt_of_le_of_ne le
  intro valueEq
  apply hx.2
  apply ZMod.val_injective p
  rw [ZMod.val_natCast_of_lt cardBelow]
  exact valueEq

/-- Removing one x-coordinate from a factor-base predicate removes at most
two curve points.  This is the precise endpoint cost behind passage from a
closed interval to the machine's half-open interval. -/
theorem card_fbase_le_endpoint_removed_add_two
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (endpoint : K) :
    (ECDLP.L46.fbase W P).card ≤
      (ECDLP.L46.fbase W (fun x ↦ P x ∧ x ≠ endpoint)).card + 2 := by
  classical
  let full := ECDLP.L46.fbase W P
  let reduced := ECDLP.L46.fbase W (fun x ↦ P x ∧ x ≠ endpoint)
  have reducedSubset : reduced ⊆ full := by
    intro S hS
    simp only [reduced, full, ECDLP.L46.fbase, Finset.mem_filter,
      Finset.mem_univ, true_and] at hS ⊢
    exact ⟨hS.1, hS.2.1⟩
  have lostSubset : full \ reduced ⊆
      full.filter (fun S ↦ ECDLP.L43.xc W S = some endpoint) := by
    intro S hS
    obtain ⟨hFull, hReduced⟩ := Finset.mem_sdiff.mp hS
    apply Finset.mem_filter.mpr
    refine ⟨hFull, ?_⟩
    simp only [full, ECDLP.L46.fbase, Finset.mem_filter,
      Finset.mem_univ, true_and] at hFull
    have endpointEq : ECDLP.L43.xco W S = endpoint := by
      by_contra endpointNe
      apply hReduced
      simp only [reduced, ECDLP.L46.fbase, Finset.mem_filter,
        Finset.mem_univ, true_and]
      exact ⟨hFull.1, hFull.2, endpointNe⟩
    cases S with
    | zero => exact absurd rfl hFull.1
    | some x y h =>
        simp only [ECDLP.L43.xco] at endpointEq
        simp [ECDLP.L43.xc, endpointEq]
  have lostCard : (full \ reduced).card ≤ 2 :=
    (Finset.card_le_card lostSubset).trans
      (ECDLP.L43.card_fibre_le_two W full (some endpoint))
  have partition : (full \ reduced).card + reduced.card = full.card :=
    Finset.card_sdiff_add_card_eq_card reducedSubset
  have bound : full.card ≤ reduced.card + 2 := by
    calc
      full.card = (full \ reduced).card + reduced.card := partition.symm
      _ ≤ 2 + reduced.card := Nat.add_le_add_right lostCard reduced.card
      _ = reduced.card + 2 := Nat.add_comm _ _
  simpa [full, reduced] using bound

/-- Removing one endpoint changes the `(n+1)`-tuple search space by at most
`2(n+1) f^n`, where `f` is the original factor-base size. -/
theorem endpoint_removed_power_difference_le
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (endpoint : K) (n : ℕ) :
    (ECDLP.L46.fbase W P).card ^ (n + 1) -
        (ECDLP.L46.fbase W (fun x ↦ P x ∧ x ≠ endpoint)).card ^ (n + 1) ≤
      2 * (n + 1) * (ECDLP.L46.fbase W P).card ^ n := by
  classical
  let full := ECDLP.L46.fbase W P
  let reduced := ECDLP.L46.fbase W (fun x ↦ P x ∧ x ≠ endpoint)
  have reducedSubset : reduced ⊆ full := by
    intro S hS
    simp only [reduced, full, ECDLP.L46.fbase, Finset.mem_filter,
      Finset.mem_univ, true_and] at hS ⊢
    exact ⟨hS.1, hS.2.1⟩
  have cardOrder : reduced.card ≤ full.card := Finset.card_le_card reducedSubset
  have endpointCost : full.card ≤ reduced.card + 2 := by
    simpa [full, reduced] using card_fbase_le_endpoint_removed_add_two W P endpoint
  have powerCost := pow_sub_pow_le_linear full.card reduced.card 2 (n + 1)
    cardOrder endpointCost
  simpa [full, reduced, Nat.add_sub_cancel, mul_assoc, mul_left_comm, mul_comm]
    using powerCost

/-- Exact finite boundary-loss inequality.  If `Q ⊆ P`, every point lost
when replacing `P` by `Q` is the sum of a tuple in the full Cartesian power
which is not in the smaller Cartesian power.  No genericity estimate is used.
-/
theorem decompositionCoverage_card_le_add_power_difference
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) {P Q : K → Prop} (n : ℕ)
    (hQP : ∀ x, Q x → P x) :
    (decompositionCoverage W P n).card ≤
      (decompositionCoverage W Q n).card +
        ((ECDLP.L46.fbase W P).card ^ (n + 1) -
          (ECDLP.L46.fbase W Q).card ^ (n + 1)) := by
  classical
  let FP := ECDLP.L46.fbase W P
  let FQ := ECDLP.L46.fbase W Q
  let tuplesP := Fintype.piFinset (fun _ : Fin (n + 1) ↦ FP)
  let tuplesQ := Fintype.piFinset (fun _ : Fin (n + 1) ↦ FQ)
  have factorBaseSubset : FQ ⊆ FP := by
    intro S hS
    simp only [FQ, FP, ECDLP.L46.fbase, Finset.mem_filter,
      Finset.mem_univ, true_and] at hS ⊢
    exact ⟨hS.1, hQP _ hS.2⟩
  have tupleSubset : tuplesQ ⊆ tuplesP := by
    intro t ht
    simp only [tuplesQ, tuplesP, Fintype.mem_piFinset] at ht ⊢
    exact fun i ↦ factorBaseSubset (ht i)
  have coverageSubset :
      decompositionCoverage W P n ⊆
        decompositionCoverage W Q n ∪
          (tuplesP \ tuplesQ).image (fun t ↦ ∑ i, t i) := by
    intro R hR
    simp only [decompositionCoverage, Finset.mem_filter, Finset.mem_univ,
      true_and] at hR
    obtain ⟨t, ht⟩ := hR
    by_cases small : t ∈ tuplesQ
    · apply Finset.mem_union_left
      simp only [decompositionCoverage, Finset.mem_filter, Finset.mem_univ,
        true_and]
      refine ⟨t, ?_⟩
      simp only [ECDLP.L46.Dec, Finset.mem_filter] at ht ⊢
      exact ⟨small, ht.2⟩
    · apply Finset.mem_union_right
      apply Finset.mem_image.mpr
      refine ⟨t, Finset.mem_sdiff.mpr ⟨?_, small⟩, ?_⟩
      · simp only [ECDLP.L46.Dec, Finset.mem_filter] at ht
        exact ht.1
      · simp only [ECDLP.L46.Dec, Finset.mem_filter] at ht
        exact ht.2.2
  calc
    (decompositionCoverage W P n).card ≤
        (decompositionCoverage W Q n ∪
          (tuplesP \ tuplesQ).image (fun t ↦ ∑ i, t i)).card :=
      Finset.card_le_card coverageSubset
    _ ≤ (decompositionCoverage W Q n).card +
        ((tuplesP \ tuplesQ).image (fun t ↦ ∑ i, t i)).card :=
      Finset.card_union_le _ _
    _ ≤ (decompositionCoverage W Q n).card +
        (tuplesP \ tuplesQ).card := by
      gcongr
      exact Finset.card_image_le
    _ = (decompositionCoverage W Q n).card +
        ((ECDLP.L46.fbase W P).card ^ (n + 1) -
          (ECDLP.L46.fbase W Q).card ^ (n + 1)) := by
      rw [Finset.card_sdiff_of_subset tupleSubset]
      simp [tuplesP, tuplesQ, FP, FQ]

/-- Quantitative endpoint bridge.  Coverage in the machine-compatible base is
at least full-base coverage minus `2(n+1) f^n`.  Thus the endpoint mismatch is
one degree lower than the full `(n+1)`-tuple search space. -/
theorem endpoint_removed_decompositionCoverage_lower_bound
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (endpoint : K) (n : ℕ) :
    (decompositionCoverage W P n).card -
        2 * (n + 1) * (ECDLP.L46.fbase W P).card ^ n ≤
      (decompositionCoverage W (fun x ↦ P x ∧ x ≠ endpoint) n).card := by
  rw [Nat.sub_le_iff_le_add]
  have exactLoss := decompositionCoverage_card_le_add_power_difference W n
    (P := P) (Q := fun x ↦ P x ∧ x ≠ endpoint) (fun _ hx ↦ hx.1)
  exact exactLoss.trans (Nat.add_le_add_left
    (endpoint_removed_power_difference_le W P endpoint n) _)

/-- Any real coverage lower bound loses at most half its value once the
explicit endpoint loss is at most half that bound.  This isolates the sole
numeric threshold needed to retain constant-density coverage. -/
theorem endpoint_removed_preserves_half_real_lower_bound
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (endpoint : K) (n : ℕ)
    (lower : ℝ)
    (fullCoverageLower : lower ≤ (decompositionCoverage W P n).card)
    (endpointLossSmall :
      ((2 * (n + 1) * (ECDLP.L46.fbase W P).card ^ n : ℕ) : ℝ) ≤ lower / 2) :
    lower / 2 ≤
      (decompositionCoverage W (fun x ↦ P x ∧ x ≠ endpoint) n).card := by
  have exactLoss := decompositionCoverage_card_le_add_power_difference W n
    (P := P) (Q := fun x ↦ P x ∧ x ≠ endpoint) (fun _ hx ↦ hx.1)
  have powerLoss := endpoint_removed_power_difference_le W P endpoint n
  have naturalBound : (decompositionCoverage W P n).card ≤
      (decompositionCoverage W (fun x ↦ P x ∧ x ≠ endpoint) n).card +
        2 * (n + 1) * (ECDLP.L46.fbase W P).card ^ n :=
    exactLoss.trans (Nat.add_le_add_left powerLoss _)
  have realBound : ((decompositionCoverage W P n).card : ℝ) ≤
      (decompositionCoverage W (fun x ↦ P x ∧ x ≠ endpoint) n).card +
        (2 * (n + 1) * (ECDLP.L46.fbase W P).card ^ n : ℕ) := by
    exact_mod_cast naturalBound
  linarith

/-- Removing the identity target costs at most one further covered point. -/
theorem endpoint_removed_nonzero_decompositionCoverage_lower_bound
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (endpoint : K) (n : ℕ) :
    (decompositionCoverage W P n).card -
          2 * (n + 1) * (ECDLP.L46.fbase W P).card ^ n - 1 ≤
      ((decompositionCoverage W (fun x ↦ P x ∧ x ≠ endpoint) n).filter
        (fun R ↦ R ≠ 0)).card := by
  let reducedCoverage :=
    decompositionCoverage W (fun x ↦ P x ∧ x ≠ endpoint) n
  have coverageLower :=
    endpoint_removed_decompositionCoverage_lower_bound W P endpoint n
  have nonzeroLoss : reducedCoverage.card ≤
      (reducedCoverage.filter (fun R ↦ R ≠ 0)).card + 1 := by
    have subset : reducedCoverage ⊆
        insert 0 (reducedCoverage.filter (fun R ↦ R ≠ 0)) := by
      intro R hR
      by_cases zero : R = 0
      · simp [zero]
      · exact Finset.mem_insert_of_mem (Finset.mem_filter.mpr ⟨hR, zero⟩)
    exact (Finset.card_le_card subset).trans (Finset.card_insert_le _ _)
  rw [Nat.sub_le_iff_le_add]
  exact coverageLower.trans (by simpa [reducedCoverage] using nonzeroLoss)

/-- The fixed-curve pulled-back coverage count is exactly the coverage count
on the isomorphic dilated curve with the unscaled coordinate predicate. -/
theorem productionCoverage_card_eq_dilatedCoverage
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (A B : K) (u : Kˣ) (T : Finset K) (n : ℕ) :
    (decompositionCoverage (ECDLP.L43.shortW A B)
      (fun x ↦ (u : K) ^ 2 * x ∈ T) n).card =
    (decompositionCoverage
      (ECDLP.L43.shortW ((u : K) ^ 4 * A) ((u : K) ^ 6 * B))
      (fun x ↦ x ∈ T) n).card := by
  unfold decompositionCoverage
  convert (ECDLP.L49.Gen_eq_E T n A B u).symm.trans
    (ECDLP.L46.Gen_eq T n ((u : K) ^ 4 * A) ((u : K) ^ 6 * B)) using 1 <;>
      apply congrArg Finset.card <;> ext R <;> simp

/-- Production-to-machine count bridge.  After transporting to the dilated
curve, deleting the positive interval endpoint and the identity target leaves
all but the explicit lower-order loss. -/
theorem productionCoverage_to_machineCompatibleCoverage
    {p : ℕ} [Fact p.Prime] (A B : ZMod p) (u : (ZMod p)ˣ)
    (T : Finset (ZMod p)) (n : ℕ) :
    (decompositionCoverage (ECDLP.L43.shortW A B)
        (fun x ↦ (u : ZMod p) ^ 2 * x ∈ T) n).card -
          2 * (n + 1) *
            (ECDLP.L46.fbase
              (ECDLP.L43.shortW
                ((u : ZMod p) ^ 4 * A) ((u : ZMod p) ^ 6 * B))
              (fun x ↦ x ∈ T)).card ^ n - 1 ≤
      ((decompositionCoverage
        (ECDLP.L43.shortW ((u : ZMod p) ^ 4 * A) ((u : ZMod p) ^ 6 * B))
        (fun x ↦ x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R ↦ R ≠ 0)).card := by
  rw [productionCoverage_card_eq_dilatedCoverage A B u T n]
  exact endpoint_removed_nonzero_decompositionCoverage_lower_bound
    (ECDLP.L43.shortW ((u : ZMod p) ^ 4 * A) ((u : ZMod p) ^ 6 * B))
    (fun x ↦ x ∈ T) (T.card : ZMod p) n

/-- A decomposition over any predicate contained in the canonical machine
interval makes the machine language nonempty at the target coordinates. -/
theorem strings_nonempty_of_dec_of_predicate_le_machine
    {p : ℕ} [Fact p.Prime] (hp2 : p ≠ 2) (n : ℕ)
    (A B : ZMod p) (P : ZMod p → Prop)
    (predicateBound : ∀ x, P x →
      x.val < sInf {root | p ≤ root ^ (n + 1)})
    (R : (ECDLP.L43.shortW A B).Point) (RNonzero : R ≠ 0)
    (nonsingular : ECDLP.L43.disc A B ≠ 0)
    (decomposition : (ECDLP.L46.Dec
      (ECDLP.L43.shortW A B) P n R).Nonempty) :
    (ECDLP.strings (n + 1)
      (p, A.val, B.val, (ECDLP.L30.coord _ R).1.val,
        (ECDLP.L30.coord _ R).2.val, [])).Nonempty := by
  rw [ECDLP.L46.strings_nonempty_iff' hp2 n]
  refine ⟨nonsingular, R, RNonzero, rfl, ?_⟩
  exact decomposition.mono
    (dec_mono (ECDLP.L43.shortW A B) n predicateBound R)

/-- Direct endpoint specialization: every nonzero target decomposable over the
positive minimal-root base with its last x-value deleted is accepted by the
canonical executable decomposition language. -/
theorem strings_nonempty_of_endpoint_removed_dec
    {p : ℕ} [Fact p.Prime] (hp2 : p ≠ 2) (n : ℕ)
    (A B : ZMod p) (T : Finset (ZMod p))
    (cardBelow : T.card < p)
    (minimalRoot : (T.card - 1) ^ (n + 1) < p)
    (rootCovers : p ≤ T.card ^ (n + 1))
    (memberBound : ∀ x ∈ T, x.val ≤ T.card)
    (R : (ECDLP.L43.shortW A B).Point) (RNonzero : R ≠ 0)
    (nonsingular : ECDLP.L43.disc A B ≠ 0)
    (decomposition : (ECDLP.L46.Dec (ECDLP.L43.shortW A B)
      (fun x ↦ x ∈ T ∧ x ≠ (T.card : ZMod p)) n R).Nonempty) :
    (ECDLP.strings (n + 1)
      (p, A.val, B.val, (ECDLP.L30.coord _ R).1.val,
        (ECDLP.L30.coord _ R).2.val, [])).Nonempty := by
  exact strings_nonempty_of_dec_of_predicate_le_machine hp2 n A B
    (fun x ↦ x ∈ T ∧ x ≠ (T.card : ZMod p))
    (endpoint_removed_predicate_le_machine n T cardBelow minimalRoot rootCovers memberBound)
    R RNonzero nonsingular decomposition

/-- `lexLeast` output soundness, absent from the pinned challenge interface:
every returned bitstring is a member of the decomposition language. -/
theorem lexLeast_some_mem_strings (m : ℕ) (x : ECDLP.Inst) (s : List Bool)
    (answer : ECDLP.lexLeast m x = some s) : s ∈ ECDLP.strings m x := by
  classical
  unfold ECDLP.lexLeast at answer
  split at answer <;> rename_i h
  · have chosenMem := h.choose_spec.1
    have chosenEq : h.choose = s := Option.some.inj answer
    simpa [chosenEq] using chosenMem
  · simp at answer

/-- Nonemptiness therefore produces an actual sound `lexLeast` witness, which
is precisely the value computed by the upstream `L104` machine. -/
theorem lexLeast_returns_witness (m : ℕ) (x : ECDLP.Inst)
    (nonempty : (ECDLP.strings m x).Nonempty) :
    ∃ s, ECDLP.lexLeast m x = some s ∧ s ∈ ECDLP.strings m x := by
  have isSome := ECDLP.lexLeast_isSome m x nonempty
  cases answer : ECDLP.lexLeast m x with
  | none => simp [answer] at isSome
  | some s =>
      have sound := lexLeast_some_mem_strings m x s answer
      exact ⟨s, rfl, sound⟩

/-- The upstream development supplies the actual finite-alphabet machine and
its `2^(L/k)`-for-every-`k` bound at every fixed decomposition arity. -/
theorem canonical_decomposition_machine_subexponential (m : ℕ) :
    ECDLP.SubexponentialRateStmt m :=
  ECDLP.L104R.subexponentialRate_all m

end

end TensorBoundaryBounds
