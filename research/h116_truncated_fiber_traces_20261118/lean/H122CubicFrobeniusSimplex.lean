import Mathlib.Tactic

/-!
# H122 cubic trace-torsor and Frobenius-simplex identities

Translation by a fixed rational third identifies a cubic trace fiber with the
kernel of `1 + sigma + sigma^2`.  The affine triangle determinant used by the
experiment is invariant under cyclic row rotation and changes sign when all
three ordinates are negated.  Nothing here asserts a property of the concrete
coordinate-minimum section.
-/

namespace H122CubicFrobeniusSimplex

section TraceTorsor

variable {A : Type*} [AddCommGroup A]

/-- Cubic group trace attached to an additive endomorphism. -/
def traceThree (sigma : A →+ A) (P : A) : A :=
  P + sigma P + sigma (sigma P)

/-- Translation by a fixed point turns a cubic trace fiber into the
trace-zero kernel. -/
theorem traceFiber_to_traceZero (sigma : A →+ A) {P R : A}
    (hR : sigma R = R)
    (htrace : traceThree sigma P = R + R + R) :
    traceThree sigma (P - R) = 0 := by
  simp only [traceThree, map_sub, hR]
  have htrace' : P + sigma P + sigma (sigma P) = R + R + R := htrace
  have hrewrite :
      P - R + (sigma P - R) + (sigma (sigma P) - R) =
        (P + sigma P + sigma (sigma P)) - (R + R + R) := by
    abel
  rw [hrewrite, htrace']
  abel

/-- Adding a fixed rational third to a trace-zero point returns to the cubic
trace fiber. -/
theorem traceZero_to_traceFiber (sigma : A →+ A) {T R : A}
    (hR : sigma R = R) (hzero : traceThree sigma T = 0) :
    traceThree sigma (T + R) = R + R + R := by
  simp only [traceThree, map_add, hR]
  rw [show T + R + (sigma T + R) + (sigma (sigma T) + R) =
      traceThree sigma T + (R + R + R) by
    simp only [traceThree]
    abel]
  rw [hzero, zero_add]

/-- The complete cubic trace fiber is explicitly equivalent to the fixed
trace-zero kernel. -/
def traceFiberEquivTraceZero (sigma : A →+ A) (R : A) (hR : sigma R = R) :
    {P : A // traceThree sigma P = R + R + R} ≃
      {T : A // traceThree sigma T = 0} where
  toFun P := ⟨P.1 - R, traceFiber_to_traceZero sigma hR P.2⟩
  invFun T := ⟨T.1 + R, traceZero_to_traceFiber sigma hR T.2⟩
  left_inv P := by
    apply Subtype.ext
    simp
  right_inv T := by
    apply Subtype.ext
    simp

end TraceTorsor

section Determinant

variable {R : Type*} [CommRing R]

/-- Determinant of the three affine rows `(1,x_i,y_i)`. -/
def affineTriangleDet
    (x0 y0 x1 y1 x2 y2 : R) : R :=
  x0 * y1 + x1 * y2 + x2 * y0 -
    (y0 * x1 + y1 * x2 + y2 * x0)

/-- A cyclic rotation of the three affine rows leaves the determinant fixed. -/
theorem affineTriangleDet_cyclic
    (x0 y0 x1 y1 x2 y2 : R) :
    affineTriangleDet x1 y1 x2 y2 x0 y0 =
      affineTriangleDet x0 y0 x1 y1 x2 y2 := by
  simp only [affineTriangleDet]
  ring

/-- Negating every ordinate negates the affine triangle determinant. -/
theorem affineTriangleDet_negY
    (x0 y0 x1 y1 x2 y2 : R) :
    affineTriangleDet x0 (-y0) x1 (-y1) x2 (-y2) =
      -affineTriangleDet x0 y0 x1 y1 x2 y2 := by
  simp only [affineTriangleDet]
  ring

end Determinant

end H122CubicFrobeniusSimplex

#print axioms H122CubicFrobeniusSimplex.traceFiber_to_traceZero
#print axioms H122CubicFrobeniusSimplex.traceZero_to_traceFiber
#print axioms H122CubicFrobeniusSimplex.traceFiberEquivTraceZero
#print axioms H122CubicFrobeniusSimplex.affineTriangleDet_cyclic
#print axioms H122CubicFrobeniusSimplex.affineTriangleDet_negY
