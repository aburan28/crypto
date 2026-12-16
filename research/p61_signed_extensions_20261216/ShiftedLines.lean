import PointX
import SignOrbits

noncomputable section
namespace SignedExtension
open Polynomial FixedResultant SplitOrder InvariantForm LastCoordinate LiftMean IntervalTarget

variable {K : Type} [Field K] {a b : K}

private def pairAt (x : K) : Option K → K × K
  | none => (1, 0)
  | some z => (x-z, 1)

private theorem shiftFactor (x : K) (z : Option K) :
    (factor z).comp (C x + X) = C (pairAt x z).1 + C (pairAt x z).2 * X := by
  cases z with
  | none => simp [FixedResultant.factor, pairAt]
  | some z =>
    simp only [FixedResultant.factor, pairAt, sub_comp, X_comp, C_comp, C_sub, map_one, one_mul]
    ring

variable [DecidableEq K]

private theorem pairPoint (x : K) (Q : (primary a b).Point) :
    pairAt x (pointX Q) = linePair x Q := by
  by_cases z : Q = 0
  · subst Q
    rw [linePair, ite_eq_left rfl]
    rfl
  · rw [pointXSome Q z, linePair, ite_eq_right z]
    rfl

variable (P : Slot → Bool → (primary a b).Point) (op : ∀ j s, P j (!s) = -P j s)

include op in
private theorem prefixReversal (w w' : Slot → Bool) (flip : Bool)
    (same : ∀ j, j ≠ finalSlot → w' j = if flip then !(w j) else w j) :
    pointX (prefixPoint P w') = pointX (prefixPoint P w) := by
  cases flip
  · apply congrArg pointX
    exact Finset.sum_congr rfl fun j hj => congrArg (P j) (same j (Finset.mem_erase.mp hj).1)
  · rw [← pointXNeg (prefixPoint P w)]
    apply congrArg pointX
    unfold prefixPoint
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun j hj =>
      (congrArg (P j) (same j (Finset.mem_erase.mp hj).1)).trans (op j (w j))

include op in
/-- Shift each factor and permute the product to the relative sign indexing.
The same pair of coefficients works for every representative of the index. -/
theorem shiftedLines (b0 : Slot → Bool) (r : Fin 4096 → Slot → Bool)
    (anchor : ∀ i, r i (.inl 0) = true)
    (cover : ∀ b : Slot → Bool, ∃ i, ∀ j ∈ further, r i j = b j)
    (f : K[X]) (prod : ∃ c : K, f = C c * ∏ i, factor (pointX (prefixPoint P (r i))))
    (x : K) :
    ∃ (s : K) (u v : Fin 4096 → K),
      f.comp (C x + X) = C s * ∏ i, (C (u i) + C (v i) * X) ∧
      ∀ b : Slot → Bool, (u (code (compareBits b0 b)).1, v (code (compareBits b0 b)).1) =
        linePair x (prefixPoint P b) := by
  obtain ⟨e, align⟩ := reindex b0 r anchor cover
  obtain ⟨c, hf⟩ := prod
  let z (k) := pointX (prefixPoint P (r (e k)))
  refine ⟨c, fun k => (pairAt x (z k)).1, fun k => (pairAt x (z k)).2, ?_, ?_⟩
  · rw [hf, mul_comp, C_comp, Polynomial.prod_comp]
    apply congrArg (C c * ·)
    symm
    exact Fintype.prod_equiv e _ _ fun k => (shiftFactor x (z k)).symm
  · intro w
    obtain ⟨flip, h⟩ := align w
    change pairAt x (pointX (prefixPoint P (r (e (code (compareBits b0 w)).1)))) = _
    rw [prefixReversal P op w _ flip h, pairPoint]

end SignedExtension
#print axioms SignedExtension.shiftedLines
