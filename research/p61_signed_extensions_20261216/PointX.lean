import MatchRoots

noncomputable section
namespace SignedExtension
open Polynomial FixedResultant LiftMean IntervalTarget WeierstrassCurve.Affine

variable {K : Type} [Field K] {a b : K}

def pointX (P : (primary a b).Point) : Option K :=
  match P with
  | .zero => none
  | .some x _ _ => some x

theorem pointXNeg (P : (primary a b).Point) : pointX (-P) = pointX P := by
  cases P with
  | zero => rfl
  | some x y eq => rw [Point.neg_some]; rfl

theorem pointXSome (P : (primary a b).Point) (nz : P ≠ 0) :
    pointX P = some (xy P).1 := by
  cases P with
  | zero => exact (nz rfl).elim
  | some => rfl

theorem opposite (P Q : (primary a b).Point) (np : P ≠ 0) (nq : Q ≠ 0)
    (hx : (xy P).1 = (xy Q).1) (hy : (xy P).2 = -(xy Q).2) : P = -Q := by
  rcases P with _ | ⟨x,y,h⟩
  · exact (np rfl).elim
  rcases Q with _ | ⟨z,w,g⟩
  · exact (nq rfl).elim
  rw [Point.neg_some, Point.some.injEq]
  exact ⟨hx, by simpa [xy, primary, negY] using hy⟩

end SignedExtension
#print axioms SignedExtension.pointXNeg
#print axioms SignedExtension.pointXSome
#print axioms SignedExtension.opposite
