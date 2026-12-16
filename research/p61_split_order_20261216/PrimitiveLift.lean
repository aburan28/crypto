import LocalFactors
import Mathlib.RingTheory.PowerSeries.Inverse

namespace SplitOrder
open Polynomial
open scoped PowerSeries

variable {F : Type} [Field F] {d : ℕ}

/-- Comparability under the valuation on the fraction field lets us
extract one common scalar, even if both coordinates are zero. -/
theorem normalizePair (x y : FractionRing (PowerSeries F)) :
    ∃ (s : FractionRing (PowerSeries F)) (l m : PowerSeries F),
      x = s * algebraMap (PowerSeries F) (FractionRing (PowerSeries F)) l ∧
      y = s * algebraMap (PowerSeries F) (FractionRing (PowerSeries F)) m ∧
      (l = 1 ∨ m = 1) := by
  let v := ValuationRing.valuation (PowerSeries F) (FractionRing (PowerSeries F))
  rcases le_total (v x) (v y) with h | h
  · obtain ⟨a, ha⟩ := (show ∃ a : PowerSeries F, a • y = x from h)
    refine ⟨y, a, 1, ?_, by simp, Or.inr rfl⟩
    rw [mul_comm, ← Algebra.smul_def, ha]
  · obtain ⟨a, ha⟩ := (show ∃ a : PowerSeries F, a • x = y from h)
    refine ⟨x, 1, a, by simp, ?_, Or.inl rfl⟩
    rw [mul_comm, ← Algebra.smul_def, ha]

/-- A product of linear factors, each with one coordinate equal to one,
retains a nonzero coefficient after reduction to the residue field. -/
private theorem primitiveProduct (l m : Fin d → PowerSeries F)
    (units : ∀ i, l i = 1 ∨ m i = 1) :
    ∃ n, IsUnit ((∏ i, (C (l i) + C (m i) * X)).coeff n) := by
  let Q := ∏ i, (C (l i) + C (m i) * X)
  have nz : Q.map PowerSeries.constantCoeff ≠ 0 := by
    rw [Polynomial.map_prod]
    apply Finset.prod_ne_zero_iff.mpr
    intro i _
    rw [Polynomial.map_add, Polynomial.map_mul, map_C, map_C, map_X]
    intro zero
    rcases units i with hi | hi
    · have h := congrArg (fun q : F[X] => q.coeff 0) zero
      simp [hi] at h
    · have h := congrArg (fun q : F[X] => q.coeff 1) zero
      simp [hi] at h
  refine ⟨(Q.map PowerSeries.constantCoeff).natDegree, ?_⟩
  apply PowerSeries.isUnit_iff_constantCoeff.mpr
  apply isUnit_iff_ne_zero.mpr
  have lead := leadingCoeff_ne_zero.mpr nz
  rw [leadingCoeff, coeff_map] at lead
  exact lead

/-- Reading a unit coefficient recovers the scalar in the original ring. -/
private theorem descend {R K : Type} [CommRing R] [IsDomain R] [Field K] [Algebra R K]
    [IsFractionRing R K] (P Q : R[X]) (b : K)
    (eq : P.map (algebraMap R K) = C b * Q.map (algebraMap R K))
    (unit : ∃ n, IsUnit (Q.coeff n)) :
    ∃ a : R, P = C a * Q := by
  obtain ⟨n,hn⟩ := unit
  obtain ⟨w, hw⟩ := hn.exists_right_inv
  have atn := congrArg (fun q : K[X] => q.coeff n) eq
  simp only [coeff_map, coeff_C_mul] at atn
  have hit : algebraMap R K (P.coeff n * w) = b := by
    rw [_root_.map_mul, atn, mul_assoc, ← _root_.map_mul, hw, map_one, mul_one]
  refine ⟨P.coeff n * w, Polynomial.map_injective _ (IsFractionRing.injective R K) ?_⟩
  rw [eq, Polynomial.map_mul, map_C, hit]

/-- Lift the factorization with primitive coordinates. The scalar absorbs all
common factors, including those coming from poles of the original coefficients. -/
theorem primitiveLiftUnits (P : Polynomial (PowerSeries F)) (c : FractionRing (PowerSeries F))
    (u v : Fin d → FractionRing (PowerSeries F)) (ne : P ≠ 0)
    (prod : P.map (algebraMap (PowerSeries F) (FractionRing (PowerSeries F))) =
      C c * ∏ i, (C (u i) + C (v i) * X)) :
    ∃ (a : PowerSeries F) (l m : Fin d → PowerSeries F),
      a ≠ 0 ∧ (∀ i, l i = 1 ∨ m i = 1) ∧
      P = C a * ∏ i, (C (l i) + C (m i) * X) := by
  let f := algebraMap (PowerSeries F) (FractionRing (PowerSeries F))
  choose s l m hu hv units using fun i => normalizePair (u i) (v i)
  let Q := ∏ i, (C (l i) + C (m i) * X)
  have eq (i) : C (u i) + C (v i) * X =
      C (s i) * ((C (l i) + C (m i) * X).map f) := by
    rw [hu, hv, _root_.map_mul, _root_.map_mul, Polynomial.map_add,
      Polynomial.map_mul, map_C, map_C, map_X, mul_add, mul_assoc]
  have whole : P.map f = C (c * ∏ i, s i) * Q.map f := by
    rw [prod]
    simp_rw [eq]
    rw [Finset.prod_mul_distrib, _root_.map_mul, _root_.map_prod, mul_assoc,
      Polynomial.map_prod]
  obtain ⟨a,ha⟩ := descend P Q _ whole (primitiveProduct l m units)
  have nz : a ≠ 0 := by
    intro zero
    exact ne (by rw [ha, zero, map_zero, zero_mul])
  exact ⟨a, l, m, nz, units, ha⟩

theorem primitiveLift (P : Polynomial (PowerSeries F)) (c : FractionRing (PowerSeries F))
    (u v : Fin d → FractionRing (PowerSeries F)) (ne : P ≠ 0)
    (prod : P.map (algebraMap (PowerSeries F) (FractionRing (PowerSeries F))) =
      C c * ∏ i, (C (u i) + C (v i) * X)) :
    ∃ (a : PowerSeries F) (l m : Fin d → PowerSeries F),
      P = C a * ∏ i, (C (l i) + C (m i) * X) := by
  obtain ⟨a, l, m, _, _, ha⟩ := primitiveLiftUnits P c u v ne prod
  exact ⟨a, l, m, ha⟩

end SplitOrder

#print axioms SplitOrder.normalizePair
#print axioms SplitOrder.primitiveLiftUnits
#print axioms SplitOrder.primitiveLift
