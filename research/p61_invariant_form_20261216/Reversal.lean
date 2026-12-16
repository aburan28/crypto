import Abscissa

namespace InvariantForm
open LiftMean LabelRadicals IntervalTarget Polynomial WeierstrassCurve.Affine

variable {p h : ℕ} [Fact p.Prime] {K : Type} [Field K] [Algebra (ZMod p) K]
    [Algebra (ZMod p)[X] K] [IsScalarTower (ZMod p) (ZMod p)[X] K]
    {A B : ZMod p} [(primary A B).IsElliptic] [DecidableEq K]
    (y : (interval p h) → K)
    (sq : ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] K (rad A B t.val))

/-- A balanced sign pattern cancels in the group by matching the original
positions, with no division by the number of elements in a pair. -/
theorem balancedZero (t : Fin 7 ⊕ Fin 7 → interval p h) (b : Fin 7 ⊕ Fin 7 → Bool)
    (netZero : ∀ u, net t b u = 0) : ∑ j, lift y sq (t j) (b j) = 0 := by
  obtain ⟨τ, inv, free, spec⟩ := matchSigns t b netZero
  refine Finset.sum_ninvolution τ ?_ (fun j _ => free j) (fun _ => Finset.mem_univ _) inv
  intro j
  rw [(spec j).1, (spec j).2]
  apply Point.add_of_Y_eq rfl
  cases b j <;> simp [primary, negY]

/-- A point cancelling an affine lift is finite and has the same abscissa. -/
theorem cancelsAbove (t : interval p h)
    (P : (primary (algebraMap (ZMod p) K A) (algebraMap (ZMod p) K B)).Point)
    (b : Bool) (cancel : P + lift y sq t b = 0) :
    P ≠ 0 ∧ (xy P).1 = algebraMap (ZMod p)[X] K (C t.val * X) := by
  rw [eq_neg_of_add_eq_zero_left cancel, lift, Point.neg_some]
  exact ⟨Point.some_ne_zero _, rfl⟩

end InvariantForm
#print axioms InvariantForm.balancedZero
#print axioms InvariantForm.cancelsAbove
