import Positions

noncomputable section
namespace InvariantForm
open WordEnergy WordEnergy.Family IntervalTarget LiftMean CommonCurve LabelRadicals LastCoordinate

abbrev Slot := Fin 7 ⊕ Fin 7

def finalSlot : Slot := Sum.inr (Fin.last 6)

private theorem sameLast {G : Type} [AddCommGroup G] (f g : Slot → G)
    (hf : ∑ j, f j = 0) (hg : ∑ j, g j = 0)
    (prior : ∀ j, j ≠ finalSlot → f j = g j) : f finalSlot = g finalSlot := by
  have all : ∑ j, (f j - g j) = 0 := by rw [Finset.sum_sub_distrib, hf, hg, sub_self]
  rw [Finset.sum_eq_single finalSlot] at all
  · exact sub_eq_zero.mp all
  · exact fun j _ hj => sub_eq_zero.mpr (prior j hj)
  · simp

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]

private theorem normalFlip (a : ZMod p) (t : (interval p h) × ZMod p) :
    normalized A B a (flipY t) = -normalized A B a t := by
  by_cases ok : t.2^2 = cubic A B (a * t.1.val)
  · have ok' : (flipY t).2^2 = cubic A B (a * (flipY t).1.val) := by
      simpa [flipY] using ok
    rw [normalized, dite_eq_left ok', normalized, dite_eq_left ok,
      WeierstrassCurve.Affine.Point.neg_some, WeierstrassCurve.Affine.Point.some.injEq]
    simp [flipY, primary, WeierstrassCurve.Affine.negY]
  · simp [normalized, flipY, ok]

variable (c : Inputs h A B) (i : Labels (interval p h)) (a : ZMod p)
    (e : Event (interval p h)) (he : e ∈ sample c.family i a)

include he in
private theorem actualZero : ∑ j, normalized A B a (entries e j) = 0 := by
  rw [Fintype.sum_sum_type]
  simp only [entries, signs, Sum.elim_inl, Sum.elim_inr, Function.comp_apply, normalFlip,
    Finset.sum_neg_distrib, commonSums c i a e he, add_neg_cancel]

include he in
/-- If a completion of the first thirteen signs were balanced, it would
sum to zero. Cancellation would then identify its last point with the
actual last point, contradicting the absence of a full matching. -/
theorem prefixUnbalanced (r : (interval p h) → ZMod p) (b : Slot → Bool)
    (orient : ∀ j, j ≠ finalSlot →
      (entries e j).2 = if b j then r (loc e j) else -r (loc e j))
    (last : (entries e finalSlot).2^2 = r (loc e finalSlot)^2) :
    ∃ t, net (loc e) b t ≠ 0 := by
  by_contra! balanced
  obtain ⟨τ, inv, free, spec⟩ := matchSigns (loc e) b balanced
  let alt (j : Slot) := (loc e j, if b j then r (loc e j) else -r (loc e j))
  have zero : ∑ j, normalized A B a (alt j) = 0 := by
    refine Finset.sum_ninvolution τ ?_ (fun j _ => free j) (fun _ => Finset.mem_univ _) inv
    intro j
    have neg : alt (τ j) = flipY (alt j) := by
      simp only [alt, flipY, (spec j).1, (spec j).2]
      cases b j <;> simp
    rw [neg, normalFlip, add_neg_cancel]
  have eq := sameLast _ _ (actualZero c i a e he) zero
    (fun j hj => congrArg (normalized A B a) (Prod.ext rfl (orient j hj)))
  have ok : (alt finalSlot).2^2 = cubic A B (a * (alt finalSlot).1.val) := by
    have sq := last.symm.trans (ordinateSq c i a e he finalSlot)
    cases hb : b finalSlot <;> simpa [alt, hb] using sq
  have coord := congrArg xy eq
  rw [normalXY _ _ _ _ (ordinateSq c i a e he finalSlot), normalXY _ _ _ _ ok] at coord
  obtain ⟨t, ht⟩ := unbalanced c i a e he r b (by
    intro j
    by_cases hj : j = finalSlot
    · subst j
      exact (Prod.mk.inj coord).2
    · exact orient j hj)
  exact ht (balanced t)

end InvariantForm
#print axioms InvariantForm.prefixUnbalanced
