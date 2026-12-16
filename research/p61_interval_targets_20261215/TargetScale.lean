import OrderSize

noncomputable section
namespace IntervalTarget
open LiftMean SetupCost

variable {F : Type} [Field F]

/-- Dilation is a bijection of the two sets of affine targets. -/
def scale (A B u : F) (hu : u ≠ 0) : Target A B ≃ Target (u^4*A) (u^6*B) where
  toFun t := ⟨(u^2 * t.1.1, u^3 * t.1.2), by
    change (u^3 * t.1.2)^2 = cubic (u^4*A) (u^6*B) (u^2 * t.1.1)
    rw [mul_pow, t.2]
    unfold cubic
    ring⟩
  invFun t := ⟨(t.1.1 / u^2, t.1.2 / u^3), by
    change (t.1.2 / u^3)^2 = cubic A B (t.1.1 / u^2)
    rw [div_pow, t.2]
    unfold cubic
    field_simp⟩
  left_inv t := by
    apply Subtype.ext
    exact Prod.ext (mul_div_cancel_left₀ _ (pow_ne_zero 2 hu))
      (mul_div_cancel_left₀ _ (pow_ne_zero 3 hu))
  right_inv t := by
    apply Subtype.ext
    exact Prod.ext (mul_div_cancel₀ _ (pow_ne_zero 2 hu))
      (mul_div_cancel₀ _ (pow_ne_zero 3 hu))

@[simp] theorem scaledXY (A B u : F) (hu : u ≠ 0) (t : Target A B) :
    (scale A B u hu t).1 = (u^2 * t.1.1, u^3 * t.1.2) := rfl

theorem scaledElliptic (A B u : F) [(primary A B).IsElliptic] (hu : u ≠ 0) :
    (primary (u^4*A) (u^6*B)).IsElliptic := by
  have delta : (primary (u^4*A) (u^6*B)).Δ = u^12 * (primary A B).Δ := by
    simp only [primary, WeierstrassCurve.Δ, WeierstrassCurve.b₂, WeierstrassCurve.b₄,
      WeierstrassCurve.b₆, WeierstrassCurve.b₈]
    ring
  constructor
  rw [delta]
  exact ((isUnit_iff_ne_zero.mpr hu).pow 12).mul (primary A B).isUnit_Δ

variable {A B : F}

/-- Match the coordinate convention used by the interval counting specification. -/
def xy (P : (primary A B).Point) : F × F :=
  match P with
  | .zero => (0, 0)
  | .some x y _ => (x, y)

theorem onCurve (P : (primary A B).Point) (h : P ≠ 0) :
    (xy P).2^2 = cubic A B (xy P).1 := by
  cases P with
  | zero => exact (h rfl).elim
  | some x y he =>
    simpa [xy, WeierstrassCurve.Affine.equation_iff, primary, cubic] using he.1

@[simp] theorem negX (P : (primary A B).Point) : (xy (-P)).1 = (xy P).1 := by
  cases P <;> rfl

end IntervalTarget

#print axioms IntervalTarget.scale
#print axioms IntervalTarget.scaledXY
#print axioms IntervalTarget.scaledElliptic
#print axioms IntervalTarget.onCurve
#print axioms IntervalTarget.negX
