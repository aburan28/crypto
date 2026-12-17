import TrueCollisions

noncomputable section
namespace CommonCurve
open LiftMean IntervalTarget WordEnergy WordEnergy.Family LastCoordinate

variable {F : Type} [Field F] [DecidableEq F] {s : Finset F}

section
variable (A B : F) [(primary A B).IsElliptic] (a : F) (t : s × F)

/-- Extend the affine chart to all label/ordinate pairs by sending
off-curve inputs to infinity. -/
def normalized : (primary A B).Point :=
  if ok : t.2^2 = cubic A B (a * (t.1 : F)) then
    .some (a * (t.1 : F)) t.2 (by
      rw [← WeierstrassCurve.Affine.equation_iff_nonsingular]
      simpa [WeierstrassCurve.Affine.equation_iff, primary, cubic] using ok)
  else 0

theorem normalXY (ok : t.2^2 = cubic A B (a * (t.1 : F))) :
    xy (normalized A B a t) = (a * (t.1 : F), t.2) := by
  rw [normalized, dite_eq_left ok]
  rfl

theorem normalNe (ok : t.2^2 = cubic A B (a * (t.1 : F))) :
    normalized A B a t ≠ 0 := by
  rw [normalized, dite_eq_left ok]
  exact WeierstrassCurve.Affine.Point.some_ne_zero _

end

variable {β : Type*} [Fintype F] [DecidableEq β] {A B : F} [(primary A B).IsElliptic]
    {z : ℚ} (d : Family A B s z β) (i : Labels s) (a : F)

/-- The sample fixes the label at each position. The curve point recovers
the ordinate, so faithfulness needs no division by the parameter. -/
theorem faithful :
    ∀ e ∈ sample d i a, ∀ e' ∈ sample d i a,
      normalized A B a (e.2.2 (Fin.last 6)) = normalized A B a (e'.2.2 (Fin.last 6)) →
        e.2.2 (Fin.last 6) = e'.2.2 (Fin.last 6) := by
  intro e he e' he' eq
  have label := congrFun (LastCoordinate.labels d i a e he).2 (Fin.last 6)
  have label' := congrFun (LastCoordinate.labels d i a e' he').2 (Fin.last 6)
  have h := congrArg xy eq
  rw [normalXY, normalXY] at h
  · exact Prod.ext (label.trans label'.symm) (Prod.mk.inj h).2
  · rw [label']
    exact (squares d i a e' he').2 _
  · rw [label]
    exact (squares d i a e he).2 _

end CommonCurve
#print axioms CommonCurve.normalXY
#print axioms CommonCurve.normalNe
#print axioms CommonCurve.faithful
