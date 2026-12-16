import TargetScale

noncomputable section
namespace CommonCurve
open LiftMean IntervalTarget
variable {F : Type} [Field F] [DecidableEq F] (A B u : F) (hu : u ≠ 0)

include hu in
/-- Inverse dilation divides the secant or tangent slope by `u`, including the
vertical-line convention and the zero-denominator branch of field division. -/
theorem slopeBack (x z y w : F) :
    (primary (u^4*A) (u^6*B)).slope x z y w / u =
      (primary A B).slope (x/u^2) (z/u^2) (y/u^3) (w/u^3) := by
  simp only [WeierstrassCurve.Affine.slope, WeierstrassCurve.Affine.negY,
    primary, mul_zero, zero_mul, add_zero, sub_zero, ← neg_div,
    div_left_inj' (pow_ne_zero 2 hu), div_left_inj' (pow_ne_zero 3 hu)]
  split
  · split
    · exact zero_div _
    · rw [← sub_div]
      by_cases h : y - -y = 0
      · simp [h]
      · field_simp
  · rw [← sub_div, ← sub_div]
    have hx : x - z ≠ 0 := sub_ne_zero.mpr (by assumption)
    field_simp

open WeierstrassCurve.Affine

variable [(primary A B).IsElliptic]

private def down (P : (primary (u^4*A) (u^6*B)).Point) : (primary A B).Point :=
  match P with
  | .zero => 0
  | .some x y h => .some (x/u^2) (y/u^3) (by
    rw [← equation_iff_nonsingular]
    have he : y^2 = x^3 + u^4*A*x + u^6*B := by
      simpa [equation_iff, primary] using h.1
    simp [equation_iff, primary, div_pow, he]
    field_simp [hu])

/-- Inverse dilation on the whole point group, including infinity. -/
def back : (primary (u^4*A) (u^6*B)).Point →+ (primary A B).Point where
  toFun := down A B u hu
  map_zero' := rfl
  map_add' := by
    rintro (_ | ⟨x, y, h⟩) (_ | ⟨z, w, g⟩)
    · rfl
    · rfl
    · rfl
    have opposite : (x/u^2 = z/u^2 ∧ y/u^3 = (primary A B).negY (z/u^2) (w/u^3)) ↔
        (x = z ∧ y = (primary (u^4*A) (u^6*B)).negY z w) := by
      simp [primary, negY, ← neg_div, div_left_inj' (pow_ne_zero 2 hu),
        div_left_inj' (pow_ne_zero 3 hu)]
    by_cases e : x = z ∧ y = (primary (u^4*A) (u^6*B)).negY z w
    · have f := opposite.mpr e
      rw [Point.add_of_Y_eq e.1 e.2]
      simp only [down]
      rw [Point.add_of_Y_eq f.1 f.2]
    · rw [Point.add_some e]
      simp only [down]
      rw [Point.add_some (mt opposite.mp e), Point.some.injEq, ← slopeBack A B u hu]
      simp [primary, addY, negY]
      constructor <;> field_simp

theorem backXY (P : (primary (u^4*A) (u^6*B)).Point) :
    xy (back A B u hu P) = ((xy P).1/u^2, (xy P).2/u^3) := by
  cases P with
  | zero =>
    change ((0 : F), 0) = (0/u^2, 0/u^3)
    simp
  | some => rfl

theorem backNe (P : (primary (u^4*A) (u^6*B)).Point) (h : P ≠ 0) :
    back A B u hu P ≠ 0 := by
  cases P with
  | zero => exact (h rfl).elim
  | some => exact Point.some_ne_zero _

end CommonCurve

#print axioms CommonCurve.slopeBack
#print axioms CommonCurve.back
#print axioms CommonCurve.backXY
#print axioms CommonCurve.backNe
