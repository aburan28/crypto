import EventForm

noncomputable section
namespace LabelRadicals
open Polynomial WordEnergy WordEnergy.Family LiftMean IntervalTarget LastCoordinate

/-- Group the contributions without assuming distinct labels. -/
theorem regroup {I L K : Type} [Fintype I] [Fintype L] [DecidableEq L] [Field K]
    (t : I → L) (b : I → Bool) (v : L → K) :
    (∑ j, if b j then v (t j) else -v (t j)) = ∑ z, (net t b z : K) * v z := by
  rw [← Finset.sum_fiberwise Finset.univ t]
  apply Finset.sum_congr rfl
  intro z _
  let S := Finset.univ.filter fun j => t j = z
  let P := S.filter fun j => b j = true
  let N := S.filter fun j => ¬ b j = true
  let g (j : I) := if b j then v (t j) else -v (t j)
  have pos : ∑ j ∈ P, g j = ∑ _ ∈ P, v z := by
    refine Finset.sum_congr rfl fun j hj => ?_
    obtain ⟨hs,hb⟩ := Finset.mem_filter.mp hj
    simp only [g, ite_eq_left hb, (Finset.mem_filter.mp hs).2]
  have neg : ∑ j ∈ N, g j = ∑ _ ∈ N, -v z := by
    refine Finset.sum_congr rfl fun j hj => ?_
    obtain ⟨hs,hb⟩ := Finset.mem_filter.mp hj
    simp only [g, ite_eq_right hb, (Finset.mem_filter.mp hs).2]
  have split : ∑ j ∈ P, g j + ∑ j ∈ N, g j = ∑ j ∈ S, g j :=
    Finset.sum_filter_add_sum_filter_not S (fun j => b j = true) g
  change ∑ j ∈ S, g j = _
  rw [← split, pos, neg, Finset.sum_const, Finset.sum_const, nsmul_eq_mul, nsmul_eq_mul]
  simp only [net, P, N, S, Finset.filter_filter, Bool.not_eq_true, Int.cast_sub,
    Int.cast_natCast, sub_mul, mul_neg]
  rw [sub_eq_add_neg]

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B) (i : Labels (interval p h)) (a : ZMod p)
    (e : Event (interval p h)) (he : e ∈ sample c.family i a)
    {K : Type} [Field K] [Algebra (ZMod p)[X] K] (y : (interval p h) → K)

include he in
/-- The numerator uses the label. The denominator is the generic lift with
the sign of the actual position, negating the right-hand word. -/
theorem positions (inj : Function.Injective (algebraMap (ZMod p)[X] K))
    (square : ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] K (rad A B t.val))
    (r : (interval p h) → ZMod p) (b : Fin 7 ⊕ Fin 7 → Bool)
    (orientation : ∀ j, (entries e j).2 = if b j then r (loc e j) else -r (loc e j)) :
    (∑ j, algebraMap (ZMod p)[X] K (C (loc e j).val) /
      (if b j then y (loc e j) else -y (loc e j))) ≠ 0 := by
  let v (t : interval p h) := algebraMap (ZMod p)[X] K (C t.val) / y t
  have eq : (∑ j, algebraMap (ZMod p)[X] K (C (loc e j).val) /
      (if b j then y (loc e j) else -y (loc e j))) = form y (net (loc e) b) := by
    refine Eq.trans ?_ ((regroup (loc e) b v).trans ?_)
    · apply Finset.sum_congr rfl
      intro j _
      cases b j <;> simp [v, div_neg]
    · apply Finset.sum_congr rfl
      intro t _
      simp only [v, map_mul, map_intCast, mul_div_assoc]
  rw [eq]
  exact nonzero c i a e he y inj square r b orientation

end LabelRadicals
#print axioms LabelRadicals.regroup
#print axioms LabelRadicals.positions
