import FormStep
import ProjectiveRoots
import TriangleRegular

noncomputable section
namespace FixedResultant
open Polynomial LiftMean

variable {K : Type} [Field K]

/-- A root at infinity contributes the square of the new linear factor. -/
def stepFactor (a b x : K) : Option K → K[X]
  | none => (X - C x)^2
  | some t => tri a b t x

theorem stepProduct {d : ℕ} (a b x c : K) (z : Fin d → Option K) :
    step a b x (C c * ∏ i, factor (z i)) d = C (c^2) * ∏ i, stepFactor a b x (z i) := by
  have base (t : Option K) : (factor t).map C = factor (t.map C) := by
    cases t <;> simp [factor]
  have prod := fixedProduct (fun i => (z i).map C) (C c) _ (triDegree (C a) (C b) (C x) X)
  rw [Fintype.card_fin] at prod
  rw [step, Polynomial.map_mul, map_C, Polynomial.map_prod]
  have all : (∏ i, (factor (z i)).map C) = ∏ i, factor ((z i).map C) :=
    Finset.prod_congr rfl (fun i _ => base (z i))
  rw [all]
  rw [prod, C_pow]
  congr 1
  refine Finset.prod_congr rfl fun i _ => ?_
  cases z i with
  | none => exact triInfinity a b x
  | some t => exact triValue a b x t

/-- Over the algebraic closure every projective root contributes a
nonzero polynomial, including repeated roots and roots at infinity. -/
theorem stepNonzero (a b x : K) [(primary a b).IsElliptic] (odd : (4 : K) ≠ 0)
    (f : K[X]) (d : ℕ) (nz : f ≠ 0) (deg : f.natDegree ≤ d) :
    step a b x f d ≠ 0 := by
  let φ := algebraMap K (AlgebraicClosure K)
  have elliptic : (primary (φ a) (φ b)).IsElliptic := by
    simpa [primary, WeierstrassCurve.map] using
      (inferInstance : (WeierstrassCurve.map (primary a b) φ).IsElliptic)
  have four : (4 : AlgebraicClosure K) ≠ 0 := by
    simpa only [map_ofNat] using (map_ne_zero_iff φ φ.injective).mpr odd
  obtain ⟨z, c, hc, split⟩ := allRoots (f.map φ) d (Polynomial.map_ne_zero nz)
    (natDegree_map_le.trans deg)
  apply (Polynomial.map_ne_zero_iff φ.injective).mp
  rw [stepMap, split, stepProduct]
  refine mul_ne_zero (C_ne_zero.mpr (pow_ne_zero 2 hc)) (Finset.prod_ne_zero_iff.mpr ?_)
  intro i _
  cases z i with
  | none => exact pow_ne_zero 2 (X_sub_C_ne_zero (φ x))
  | some t => exact triNonzero _ _ t _ four (curveSimple (φ a) (φ b))

end FixedResultant
#print axioms FixedResultant.stepProduct
#print axioms FixedResultant.stepNonzero
