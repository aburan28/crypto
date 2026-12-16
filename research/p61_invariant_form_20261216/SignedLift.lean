import Speed

noncomputable section
namespace InvariantForm
open Polynomial LiftMean LabelRadicals IntervalTarget

variable {p h : ℕ} [Fact p.Prime] {K : Type} [Field K] [Algebra (ZMod p) K]

theorem baseElliptic (A B : ZMod p) [(primary A B).IsElliptic] :
    (primary (algebraMap (ZMod p) K A) (algebraMap (ZMod p) K B)).IsElliptic := by
  simpa [primary, WeierstrassCurve.map] using
    (inferInstance : (WeierstrassCurve.map (primary A B) (algebraMap (ZMod p) K)).IsElliptic)

variable [Algebra (ZMod p)[X] K] [IsScalarTower (ZMod p) (ZMod p)[X] K]
    {A B : ZMod p} [(primary A B).IsElliptic]

private theorem constantMap (u : ZMod p) :
    algebraMap (ZMod p)[X] K (C u) = algebraMap (ZMod p) K u := by
  rw [IsScalarTower.algebraMap_apply (ZMod p) (ZMod p)[X] K, Polynomial.algebraMap_eq]

/-- An affine point above the label times the common variable, with the
prescribed choice of sign for its ordinate. -/
def lift (y : (interval p h) → K)
    (sq : ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] K (rad A B t.val))
    (t : interval p h) (b : Bool) :
    (primary (algebraMap (ZMod p) K A) (algebraMap (ZMod p) K B)).Point :=
  .some (algebraMap (ZMod p)[X] K (C t.val * X)) (if b then y t else -y t) (by
    have := baseElliptic (K := K) A B
    rw [← WeierstrassCurve.Affine.equation_iff_nonsingular]
    cases b <;> simp [WeierstrassCurve.Affine.equation_iff, primary, sq, rad, constantMap])

theorem speedLift (D : Derivation (ZMod p) K K) (dx : D (algebraMap (ZMod p)[X] K X) = 1)
    (y : (interval p h) → K)
    (sq : ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] K (rad A B t.val))
    (t : interval p h) (b : Bool) :
    speed D (xy (lift y sq t b)).1 (xy (lift y sq t b)).2 =
      algebraMap (ZMod p)[X] K (C t.val) / (if b then y t else -y t) := by
  simp [speed, lift, xy, constantMap, dx]

end InvariantForm
#print axioms InvariantForm.baseElliptic
#print axioms InvariantForm.lift
#print axioms InvariantForm.speedLift
