import Cubics
import Mathlib.AlgebraicGeometry.EllipticCurve.Affine.Point
import Mathlib.SetTheory.Cardinal.NatCard

noncomputable section
namespace LiftMean
variable {F : Type*} [Field F]

def primary (A B : F) : WeierstrassCurve.Affine F := ⟨0, 0, 0, A, B⟩

def secondary (A B : F) : WeierstrassCurve.Affine F := ⟨0, A, 0, 0, B^2⟩

theorem secondaryDiscriminant (A B : F) :
    (secondary A B).Δ = B^2 * (primary A B).Δ := by
  simp only [primary, secondary, WeierstrassCurve.Δ, WeierstrassCurve.b₂,
    WeierstrassCurve.b₄, WeierstrassCurve.b₆, WeierstrassCurve.b₈]
  ring

theorem secondaryElliptic (A B : F) [(primary A B).IsElliptic] (hB : B ≠ 0) :
    (secondary A B).IsElliptic := by
  constructor
  rw [secondaryDiscriminant]
  exact ((isUnit_iff_ne_zero.mpr hB).pow 2).mul (primary A B).isUnit_Δ

/-- Group the finite affine solutions by their first coordinate. -/
private def byCoordinate (W : WeierstrassCurve.Affine F) (f : F → F)
    (eq : ∀ x y, W.Equation x y ↔ y^2 = f x) :
    {xy : F × F // W.Equation xy.1 xy.2} ≃ (Σ x : F, {y : F // y^2 = f x}) where
  toFun z := ⟨z.1.1, z.1.2, (eq _ _).mp z.2⟩
  invFun z := ⟨(z.1, z.2.1), (eq _ _).mpr z.2.2⟩
  left_inv _ := rfl
  right_inv _ := rfl

variable [Fintype F] [DecidableEq F]

/-- The option contributes the point at infinity, including when a fibre has
exactly one root. This identity imposes no bound on the trace. -/
private theorem pointTrace (W : WeierstrassCurve.Affine F) [W.IsElliptic]
    (f : F → F) (eq : ∀ x y, W.Equation x y ↔ y^2 = f x) (odd : ringChar F ≠ 2) :
    trace f = (Fintype.card F : ℤ) + 1 - Nat.card W.Point := by
  have roots (x : F) :
      (Nat.card {y : F // y^2 = f x} : ℤ) = quadraticChar F (f x) + 1 := by
    have h := quadraticChar_card_sqrts odd (f x)
    rw [Set.toFinset_card, ← Nat.card_eq_fintype_card] at h
    exact h
  rw [Nat.card_congr W.pointEquiv]
  change trace f = (Fintype.card F : ℤ) + 1 -
    Nat.card (Option {xy : F × F // W.Equation xy.1 xy.2})
  rw [Finite.card_option, Nat.card_congr (byCoordinate W f eq), Nat.card_sigma]
  simp only [trace, Nat.cast_add, Nat.cast_one, Nat.cast_sum, roots,
    Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one]
  ring

theorem primaryTrace (A B : F) [(primary A B).IsElliptic] (odd : ringChar F ≠ 2) :
    trace (cubic A B) = (Fintype.card F : ℤ) + 1 - Nat.card (primary A B).Point := by
  apply pointTrace _ _ _ odd
  intro x y
  simp [WeierstrassCurve.Affine.equation_iff, primary, cubic]

theorem secondaryTrace (A B : F) [(primary A B).IsElliptic] (odd : ringChar F ≠ 2)
    (hB : B ≠ 0) :
    trace (dual A B) = (Fintype.card F : ℤ) + 1 - Nat.card (secondary A B).Point := by
  let : (secondary A B).IsElliptic := secondaryElliptic A B hB
  apply pointTrace _ _ _ odd
  intro x y
  simp [WeierstrassCurve.Affine.equation_iff, secondary, dual]

end LiftMean
#print axioms LiftMean.secondaryDiscriminant
#print axioms LiftMean.secondaryElliptic
#print axioms LiftMean.primaryTrace
#print axioms LiftMean.secondaryTrace
