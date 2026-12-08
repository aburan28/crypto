import SemaevRelationSigns
import ECDLPv2.L116_Chernoff

/-!
# Direct binding to the pinned v2 relation collector

This module instantiates the history-dependent oracle interface and adaptive
cap theorem from the separately packaged v2 development with the exact
finite-label decomposition oracle proved in `SemaevRelationSigns`.
-/

namespace TensorBoundaryBounds

noncomputable section

open scoped BigOperators

/-- Answer type expected by the v2 collector for the concrete labeled factor
base and fixed decomposition arity. -/
abbrev LabeledDecompositionAnswer
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (n : ℕ) :=
  Option (Fin (n + 1) → Fin (ECDLP.L46.fbase W P).card)

/-- The exact oracle viewed through the v2 history-dependent interface.  It is
stateless: the transcript cannot alter its answer. -/
noncomputable def labeledHistoryOracle
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (n : ℕ) :
    List (LabeledDecompositionAnswer W P n) → W.Point →
      LabeledDecompositionAnswer W P n :=
  fun _ R ↦ labeledDecompositionOracle W P n R

/-- Decoder used by the v2 collector when the oracle answer is already the
optional label tuple. -/
def labeledAnswerDecoder
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (n : ℕ) :
    LabeledDecompositionAnswer W P n →
      Option (Fin (n + 1) → Fin (ECDLP.L46.fbase W P).card) :=
  id

/-- Exact discharge of the v2 collector's `hOrc` premise. -/
theorem labeledHistoryOracle_hOrc
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (n : ℕ) :
    ∀ (history : List (LabeledDecompositionAnswer W P n))
      (R : W.Point)
      (labels : Fin (n + 1) → Fin (ECDLP.L46.fbase W P).card),
      labeledAnswerDecoder W P n (labeledHistoryOracle W P n history R) =
          some labels →
        ∑ j, labeledFactorBasePoint (ECDLP.L46.fbase W P) (labels j) = R := by
  intro history R labels answer
  exact labeledDecompositionOracle_sound W P n R labels answer

/-- The acceptance-cardinality premise proved for the stateless labeled
oracle is exactly the history-uniform `hcG` premise required by v2. -/
theorem labeledHistoryOracle_uniform_acceptance
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (n : ℕ)
    (c : ℝ)
    (coverage : c * Fintype.card W.Point ≤
      ((Finset.univ.filter fun R : W.Point ↦
        (labeledDecompositionOracle W P n R).isSome = true).card : ℝ)) :
    ∀ history : List (LabeledDecompositionAnswer W P n),
      c * Fintype.card W.Point ≤
        ((Finset.univ.filter fun R : W.Point ↦
          (labeledAnswerDecoder W P n
            (labeledHistoryOracle W P n history R)).isSome = true).card : ℝ) := by
  intro history
  change c * Fintype.card W.Point ≤
    ((Finset.univ.filter fun R : W.Point ↦
      (labeledDecompositionOracle W P n R).isSome = true).card : ℝ)
  exact coverage

/-- Any nonnegative lower bound on the number of accepted curve points gives
an admissible v2 acceptance fraction after division by the curve-group
cardinality.  The upper bound `c ≤ 1` follows from the fact that the acceptance
set is a subset of the whole finite group. -/
theorem labeledOracle_normalized_coverage
    {K : Type*} [Field K] [Fintype K] [DecidableEq K]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (n : ℕ)
    (lower : ℝ) (lowerNonnegative : 0 ≤ lower)
    (coverage : lower ≤
      ((Finset.univ.filter fun R : W.Point ↦
        (labeledDecompositionOracle W P n R).isSome = true).card : ℝ)) :
    let c := lower / Fintype.card W.Point
    0 ≤ c ∧ c ≤ 1 ∧
      c * Fintype.card W.Point ≤
        ((Finset.univ.filter fun R : W.Point ↦
          (labeledDecompositionOracle W P n R).isSome = true).card : ℝ) := by
  classical
  dsimp only
  have groupCardPositiveNat : 0 < Fintype.card W.Point :=
    Fintype.card_pos_iff.mpr ⟨0⟩
  have groupCardPositiveReal : (0 : ℝ) < Fintype.card W.Point := by
    exact_mod_cast groupCardPositiveNat
  have acceptanceAtMostGroupNat :
      (Finset.univ.filter fun R : W.Point ↦
        (labeledDecompositionOracle W P n R).isSome = true).card ≤
        Fintype.card W.Point := by
    simpa using Finset.card_le_card
      (Finset.filter_subset
        (fun R : W.Point ↦
          (labeledDecompositionOracle W P n R).isSome = true)
        (Finset.univ : Finset W.Point))
  have acceptanceAtMostGroup :
      (((Finset.univ.filter fun R : W.Point ↦
        (labeledDecompositionOracle W P n R).isSome = true).card : ℕ) : ℝ) ≤
        Fintype.card W.Point := by
    exact_mod_cast acceptanceAtMostGroupNat
  have lowerAtMostGroup : lower ≤ Fintype.card W.Point :=
    coverage.trans acceptanceAtMostGroup
  refine ⟨div_nonneg lowerNonnegative groupCardPositiveReal.le,
    (div_le_one groupCardPositiveReal).2 lowerAtMostGroup, ?_⟩
  rw [div_mul_cancel₀ lower groupCardPositiveReal.ne']
  exact coverage

open Classical in
/-- Direct application of the pinned v2 adaptive Chernoff cap theorem to the
exact labeled decomposition oracle.  The only probabilistic inputs left are
the displayed coverage fraction and the draw-budget inequality. -/
theorem labeledDecompositionOracle_cap_bound
    {K A : Type*} [Field K] [Fintype K] [DecidableEq K]
    [AddCommGroup A] [Fintype A]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (n : ℕ)
    (ev : A →+ W.Point) (evSurjective : Function.Surjective ev)
    {s draws : ℕ} [NeZero draws]
    (shift : List (LabeledDecompositionAnswer W P n) → W.Point)
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card W.Point ≤
      ((Finset.univ.filter fun R : W.Point ↦
        (labeledDecompositionOracle W P n R).isSome = true).card : ℝ))
    (enoughDraws :
      2 * (((ECDLP.L46.fbase W P).card + s : ℕ) : ℝ) ≤ c * draws) :
    ((Finset.univ.filter fun tags : Fin draws → A ↦
        ¬ ECDLP.L116.AccAlg
          (f := (ECDLP.L46.fbase W P).card) (s := s) (Nd := draws)
          (labeledAnswerDecoder W P n)
          (ECDLP.L114.trans ev (labeledHistoryOracle W P n) shift []
            draws tags)).card : ℝ) *
        Real.exp ((((ECDLP.L46.fbase W P).card + s : ℕ) : ℝ) / 4) ≤
      (Fintype.card A : ℝ) ^ draws := by
  apply ECDLP.L116.cap_bound ev evSurjective
    (labeledHistoryOracle W P n) shift (labeledAnswerDecoder W P n)
    c cNonnegative cAtMostOne
  · exact labeledHistoryOracle_uniform_acceptance W P n c coverage
  · exact enoughDraws

open Classical in
/-- Convenience form of the direct v2 composition.  A raw lower bound on the
accepted-point count is normalized internally, so callers need provide only
that count bound and a draw budget at the resulting explicit fraction. -/
theorem labeledDecompositionOracle_cap_bound_of_lower
    {K A : Type*} [Field K] [Fintype K] [DecidableEq K]
    [AddCommGroup A] [Fintype A]
    (W : WeierstrassCurve.Affine K) (P : K → Prop) (n : ℕ)
    (ev : A →+ W.Point) (evSurjective : Function.Surjective ev)
    {s draws : ℕ} [NeZero draws]
    (shift : List (LabeledDecompositionAnswer W P n) → W.Point)
    (lower : ℝ) (lowerNonnegative : 0 ≤ lower)
    (coverage : lower ≤
      ((Finset.univ.filter fun R : W.Point ↦
        (labeledDecompositionOracle W P n R).isSome = true).card : ℝ))
    (enoughDraws :
      2 * (((ECDLP.L46.fbase W P).card + s : ℕ) : ℝ) ≤
        (lower / Fintype.card W.Point) * draws) :
    ((Finset.univ.filter fun tags : Fin draws → A ↦
        ¬ ECDLP.L116.AccAlg
          (f := (ECDLP.L46.fbase W P).card) (s := s) (Nd := draws)
          (labeledAnswerDecoder W P n)
          (ECDLP.L114.trans ev (labeledHistoryOracle W P n) shift []
            draws tags)).card : ℝ) *
        Real.exp ((((ECDLP.L46.fbase W P).card + s : ℕ) : ℝ) / 4) ≤
      (Fintype.card A : ℝ) ^ draws := by
  obtain ⟨cNonnegative, cAtMostOne, normalizedCoverage⟩ :=
    labeledOracle_normalized_coverage W P n lower lowerNonnegative coverage
  exact labeledDecompositionOracle_cap_bound W P n ev evSurjective shift
    (lower / Fintype.card W.Point) cNonnegative cAtMostOne
    normalizedCoverage enoughDraws

end

end TensorBoundaryBounds
