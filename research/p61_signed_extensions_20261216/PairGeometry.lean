import PairAlgebra
import PointX

noncomputable section
namespace SignedExtension
open Polynomial FixedResultant LiftMean IntervalTarget WeierstrassCurve.Affine

variable {K : Type} [Field K] [DecidableEq K] {a b : K}

private theorem secantX {x y z w : K} (h : (primary a b).Nonsingular x y)
    (g : (primary a b).Nonsingular z w) (diff : x ≠ z) :
    pointX (Point.some x y h + Point.some z w g) =
      some (((y-w)/(x-z))^2-x-z) := by
  rw [Point.add_some (fun e => diff e.1)]
  change some ((primary a b).addX x z ((primary a b).slope x z y w)) = _
  rw [slope_of_X_ne diff]
  simp [primary, addX]

/-- On the diagonal, one extension is at infinity. At a point fixed by
negation the other extension is also at infinity. -/
private theorem diagonal {x y : K} (h : (primary a b).Nonsingular x y) :
    ∃ c : K, tri a b x x = C c * factor (pointX (Point.some x y h + Point.some x y h)) := by
  have hx : y^2 = x^3 + a*x + b := by simpa [primary, equation_iff] using h.1
  by_cases eq : y = -y
  · have opposite : y = (primary a b).negY x y := by simpa [primary, negY] using eq
    refine ⟨(3*x^2+a)^2, ?_⟩
    rw [Point.add_of_Y_eq rfl opposite, verticalPair a b x y hx eq]
    exact (mul_one _).symm
  · have distinct : y ≠ (primary a b).negY x y := by simpa [primary, negY] using eq
    refine ⟨-(2*y)^2, ?_⟩
    rw [Point.add_some (fun e => distinct e.2), tangentPair a b x y hx eq]
    change _ = C _ * (X - C ((primary a b).addX x x ((primary a b).slope x x y y)))
    rw [slope_of_Y_ne rfl distinct]
    simp [primary, addX, negY]

/-- The next factor records the abscissae of both signed extensions,
including coincident results. Each infinite result contributes one. -/
theorem pointPair (P Q : (primary a b).Point) (nq : Q ≠ 0) :
    ∃ c : K, stepFactor a b (xy Q).1 (pointX P) =
      C c * (factor (pointX (P + Q)) * factor (pointX (P + -Q))) := by
  rcases P with _ | ⟨x,y,h⟩
  · refine ⟨1, ?_⟩
    change (X - C (xy Q).1)^2 =
      C (1 : K) * (factor (pointX (0 + Q)) * factor (pointX (0 + -Q)))
    rw [zero_add, zero_add, pointXNeg, pointXSome Q nq, map_one, one_mul, pow_two]
    rfl
  rcases Q with _ | ⟨z,w,g⟩
  · exact (nq rfl).elim
  have hx : y^2 = x^3 + a*x + b := by simpa [primary, equation_iff] using h.1
  have hz : w^2 = z^3 + a*z + b := by simpa [primary, equation_iff] using g.1
  change ∃ c : K, tri a b x z = C c * _
  by_cases same : x = z
  · subst z
    obtain ⟨c, eq⟩ := diagonal h
    refine ⟨c, ?_⟩
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp (hx.trans hz.symm) with agree | opp
    · subst w
      rw [add_neg_cancel]
      change _ = C c * (_ * 1)
      rwa [mul_one]
    · have e : Point.some x w g = -Point.some x y h := by
        rw [Point.neg_some, Point.some.injEq]
        exact ⟨rfl, by simp [primary, negY, opp]⟩
      rw [e, neg_neg, add_neg_cancel]
      change _ = C c * (1 * _)
      rwa [one_mul]
  · refine ⟨(x-z)^2, ?_⟩
    rw [Point.neg_some, secantX h g same, secantX h _ same, secantPair a b x z y w hx hz same]
    simp only [FixedResultant.factor, primary, negY, zero_mul, sub_zero]

end SignedExtension
#print axioms SignedExtension.pointPair
