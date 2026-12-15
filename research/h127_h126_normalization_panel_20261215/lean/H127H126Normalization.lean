import Mathlib.Tactic

/-!
# H127 conditional H126 normalization law

The executable elliptic-curve layer supplies the two coordinate-scaling laws
for a regular Miller value and its leading local unit. This file formalizes the
resulting quotient identity and cubic-class equivalence in a commutative
multiplicative group. It does not formalize the elliptic curve, Miller divisor,
local parameter, or either scaling premise.
-/

namespace H127H126Normalization

section Scaling

variable {G : Type*} [CommGroup G]

/-- The H126 normalized value scales by `u^6` when the Miller value scales by
`u^2` and the leading local unit scales by `u^-4`. -/
theorem normalized_scale (u f a : G) :
    (u ^ 2 * f) / (u⁻¹ ^ 4 * a) = u ^ 6 * (f / a) := by
  simp only [div_eq_mul_inv, mul_inv_rev, inv_pow, inv_inv]
  have hu : u ^ 6 = u ^ 2 * u ^ 4 := by
    rw [← pow_add]
  calc
    u ^ 2 * f * (a⁻¹ * u ^ 4) = (u ^ 2 * f) * (u ^ 4 * a⁻¹) := by
      rw [mul_comm a⁻¹ (u ^ 4)]
    _ = (u ^ 2 * u ^ 4) * (f * a⁻¹) := mul_mul_mul_comm _ _ _ _
    _ = u ^ 6 * (f * a⁻¹) := by rw [hu]

/-- The scale multiplier is itself a cube. -/
theorem sixth_power_is_cube (u : G) : u ^ 6 = (u ^ 2) ^ 3 := by
  group

/-- Two nonzero field values represent the same cubic class when their ratio
is multiplication by a cube. -/
def CubicEquivalent (x y : G) : Prop := ∃ c : G, y = c ^ 3 * x

theorem cubicEquivalent_refl (x : G) : CubicEquivalent x x := by
  refine ⟨1, ?_⟩
  simp

/-- The normalized scaled value is in the same cubic class as the original
normalized value. -/
theorem normalized_cubicEquivalent (u f a : G) :
    CubicEquivalent (f / a) ((u ^ 2 * f) / (u⁻¹ ^ 4 * a)) := by
  refine ⟨u ^ 2, ?_⟩
  rw [normalized_scale]
  rw [sixth_power_is_cube]

/-- Any class map constant on multiplication by cubes gives identical output
on the original and scaled normalized values. -/
theorem class_invariant_of_cube_rule
    {C : Type*} (classOf : G → C)
    (hcube : ∀ c x : G, classOf (c ^ 3 * x) = classOf x)
    (u f a : G) :
    classOf ((u ^ 2 * f) / (u⁻¹ ^ 4 * a)) = classOf (f / a) := by
  rw [normalized_scale, sixth_power_is_cube]
  exact hcube (u ^ 2) (f / a)

end Scaling

end H127H126Normalization

#print axioms H127H126Normalization.normalized_scale
#print axioms H127H126Normalization.sixth_power_is_cube
#print axioms H127H126Normalization.cubicEquivalent_refl
#print axioms H127H126Normalization.normalized_cubicEquivalent
#print axioms H127H126Normalization.class_invariant_of_cube_rule

