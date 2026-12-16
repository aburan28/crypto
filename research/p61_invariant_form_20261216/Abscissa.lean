import SignedLift

namespace InvariantForm
open LiftMean LabelRadicals IntervalTarget Polynomial WeierstrassCurve.Affine

variable {p h : ℕ} [Fact p.Prime] {K : Type} [Field K] [Algebra (ZMod p) K]
    [Algebra (ZMod p)[X] K] [IsScalarTower (ZMod p) (ZMod p)[X] K]
    {A B : ZMod p} [(primary A B).IsElliptic] [DecidableEq K]

/-- A finite point above a label's generic abscissa cancels one of its
two signed lifts. The point at infinity is excluded before reading its coordinates. -/
theorem sameAbscissa (y : (interval p h) → K)
    (sq : ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] K (rad A B t.val))
    (t : interval p h)
    (P : (primary (algebraMap (ZMod p) K A) (algebraMap (ZMod p) K B)).Point)
    (nz : P ≠ 0) (hx : (xy P).1 = algebraMap (ZMod p)[X] K (C t.val * X)) :
    ∃ b : Bool, P + lift y sq t b = 0 := by
  have hp := IntervalTarget.onCurve P nz
  have hq := IntervalTarget.onCurve (lift y sq t true) (Point.some_ne_zero _)
  rw [hx] at hp
  have eq : (xy P).2 ^ 2 = y t ^ 2 := hp.trans hq.symm
  cases P with
  | zero => exact (nz rfl).elim
  | some x w _ =>
    change w ^ 2 = y t ^ 2 at eq
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp eq with pos | neg
    · refine ⟨false, Point.add_of_Y_eq hx ?_⟩
      simp [primary, negY, pos]
    · refine ⟨true, Point.add_of_Y_eq hx ?_⟩
      simp [primary, negY, neg]

end InvariantForm
#print axioms InvariantForm.sameAbscissa
