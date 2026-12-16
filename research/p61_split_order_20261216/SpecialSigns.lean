import LocalFactors

noncomputable section
namespace SplitOrder
open InvariantForm LabelRadicals LastCoordinate LiftMean IntervalTarget CommonCurve
open WordEnergy WordEnergy.Family

open scoped Classical in
/-- Relative sign classes admitting a completion with zero group sum. -/
def zeroClasses {G : Type} [AddCommGroup G] (b0 : Slot → Bool) (P : Slot → Bool → G) :
    Finset (Fin 4096) :=
  Finset.univ.filter fun k => ∃ b : Slot → Bool,
    (code (compareBits b0 b)).1 = k ∧ ∑ j, P j (b j) = 0

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]

private theorem normalNeg (a : ZMod p) (t : interval p h) (y : ZMod p) :
    normalized A B a (t, -y) = -normalized A B a (t, y) := by
  by_cases ok : y^2 = cubic A B (a * t.val)
  · have ok' : (-y)^2 = cubic A B (a * t.val) := by rwa [neg_sq]
    rw [normalized, dite_eq_left ok', normalized, dite_eq_left ok,
      WeierstrassCurve.Affine.Point.neg_some, WeierstrassCurve.Affine.Point.some.injEq]
    simp [primary, WeierstrassCurve.Affine.negY]
  · simp [normalized, ok]

variable (c : Inputs h A B) (i : Labels (interval p h)) (a : ZMod p)
    (e0 : Event (interval p h)) (he0 : e0 ∈ sample c.family i a)
    (r : (interval p h) → ZMod p) (b0 : Slot → Bool)
    (orientation : ∀ j, (entries e0 j).2 =
      if b0 j then r (loc e0 j) else -r (loc e0 j))
    (P : Slot → Bool → (primary A B).Point)
    (good : ∀ j b, P j b =
      normalized A B a (loc e0 j, if b then r (loc e0 j) else -r (loc e0 j)))

include good in
/-- A matching of equal labels with opposite signs still cancels after
specialization, even if additional coincidences arise. -/
theorem balancedSubset : balancedClasses (loc e0) b0 ⊆ zeroClasses b0 P := by
  classical
  intro k hk
  simp only [balancedClasses, Finset.mem_filter, Finset.mem_univ, true_and] at hk
  obtain ⟨b, hb, bal⟩ := hk
  obtain ⟨τ, inv, free, spec⟩ := matchSigns (loc e0) b bal
  simp only [zeroClasses, Finset.mem_filter, Finset.mem_univ, true_and]
  refine ⟨b, hb, ?_⟩
  refine Finset.sum_ninvolution τ ?_ (fun j _ => free j) (fun _ => Finset.mem_univ _) inv
  intro j
  rw [good, good, (spec j).1, (spec j).2]
  cases b j <;> simp [normalNeg]

include he0 orientation good in
/-- Choose the same sign as the reference exactly when the ordinates
agree. This recovers the comparison bits even at a self-opposite value. -/
theorem observedZero (e : Event (interval p h)) (he : e ∈ sample c.family i a) :
    (tag head13 (head13 e0) e).1 ∈ zeroClasses b0 P := by
  classical
  let b (j : Slot) := if (entries e j).2 = (entries e0 j).2 then b0 j else !(b0 j)
  have cmp (j) : decide (b j = b0 j) = decide ((entries e j).2 = (entries e0 j).2) := by
    by_cases eq : (entries e j).2 = (entries e0 j).2 <;> simp [b, eq]
  have bits : compareBits b0 b = fun k => decide (head13 e k = head13 e0 k) := by
    funext k
    refine Fin.addCases (m := 7) (n := 6) ?_ ?_ k
    · intro j
      simp only [compareBits, head13, Fin.append_left]
      exact cmp (.inl j)
    · intro j
      simp only [compareBits, head13, Fin.append_right]
      exact cmp (.inr j.castSucc)
  simp only [zeroClasses, Finset.mem_filter, Finset.mem_univ, true_and]
  refine ⟨b, by rw [bits]; rfl, ?_⟩
  have l := LastCoordinate.labels c.family i a e he
  have l0 := LastCoordinate.labels c.family i a e0 he0
  have sameLoc (j) : loc e j = loc e0 j := by
    cases j with
    | inl k => exact congrFun (l.1.trans l0.1.symm) k
    | inr k => exact congrFun (l.2.trans l0.2.symm) k
  have agree (j) : (entries e j).2 = if b j then r (loc e0 j) else -r (loc e0 j) := by
    by_cases eq : (entries e j).2 = (entries e0 j).2
    · simp only [b, ite_eq_left eq]
      rw [eq, orientation]
    · have same : (entries e j).2^2 = (entries e0 j).2^2 := by
        rw [ordinateSq c i a e he, ordinateSq c i a e0 he0, sameLoc]
      simp only [b, ite_eq_right eq]
      rw [(sq_eq_sq_iff_eq_or_eq_neg.mp same).resolve_left eq, orientation]
      cases b0 j <;> simp
  have actual : ∑ j, normalized A B a (entries e j) = 0 := by
    rw [Fintype.sum_sum_type]
    simp only [entries, signs, Sum.elim_inl, Sum.elim_inr, Function.comp_apply, flipY,
      normalNeg, Finset.sum_neg_distrib, commonSums c i a e he, add_neg_cancel]
  refine Eq.trans (Finset.sum_congr rfl fun j _ => ?_) actual
  rw [good]
  exact congrArg (normalized A B a) (Prod.ext (sameLoc j).symm (agree j).symm)

private theorem countClasses {E : Type} (S : Finset E) (f : E → Fin 4096 × Bool)
    (Z T : Finset (Fin 4096)) (sub : T ⊆ Z) (inj : Set.InjOn f (S : Set E))
    (hits : ∀ e ∈ S, (f e).1 ∈ Z) (fresh : ∀ e ∈ S, (f e).1 ∉ T) :
    S.card ≤ 2 * (Z.card - T.card) := by
  have bound := Finset.card_le_card_of_injOn f
    (t := (Z \ T) ×ˢ (Finset.univ : Finset Bool))
    (fun e he => Finset.mem_product.mpr
      ⟨Finset.mem_sdiff.mpr ⟨hits e he, fresh e he⟩, Finset.mem_univ _⟩) inj
  rwa [Finset.card_product, Finset.card_sdiff_of_subset sub,
    Finset.card_univ, Fintype.card_bool, mul_comm] at bound

include he0 orientation good in
/-- Each residual event occupies one of two orientations of a specialized
zero class that did not already cancel by a matching of the labels. -/
theorem specialCount :
    (sample c.family i a).card ≤
      2 * ((zeroClasses b0 P).card - (balancedClasses (loc e0) b0).card) := by
  exact countClasses _ (tag head13 (head13 e0)) _ _
    (balancedSubset a e0 r b0 P good) (tagInj c i a e0 he0)
    (observedZero c i a e0 he0 r b0 orientation P good)
    (avoidsBalanced c i a e0 he0 r b0 orientation)

end SplitOrder
#print axioms SplitOrder.balancedSubset
#print axioms SplitOrder.observedZero
#print axioms SplitOrder.specialCount
