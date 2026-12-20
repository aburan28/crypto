import LocalFactors
import Mathlib.RingTheory.AdicCompletion.Completeness
import Mathlib.RingTheory.Henselian
import Mathlib.RingTheory.PowerSeries.Inverse

noncomputable section
namespace SplitOrder
open Polynomial

variable {F : Type} [Field F]

/-- Expand at the parameter a, with the series variable measuring displacement. -/
def around (a : F) : F[X] →+* PowerSeries F :=
  Polynomial.eval₂RingHom PowerSeries.C (PowerSeries.C a + PowerSeries.X)

theorem specialize (a : F) (f : F[X]) :
    PowerSeries.constantCoeff (around a f) = f.eval a := by
  change PowerSeries.constantCoeff (f.eval₂ PowerSeries.C (PowerSeries.C a + PowerSeries.X)) = _
  have comp : (PowerSeries.constantCoeff (R := F)).comp PowerSeries.C = RingHom.id F := by
    ext x
    exact PowerSeries.constantCoeff_C x
  rw [hom_eval₂, comp, map_add, PowerSeries.constantCoeff_C, PowerSeries.constantCoeff_X, add_zero]
  rfl

theorem aroundFactor (a : F) : around a (X - C a) = PowerSeries.X := by
  change (X - C a).eval₂ PowerSeries.C (PowerSeries.C a + PowerSeries.X) = _
  rw [eval₂_sub, eval₂_X, eval₂_C, add_sub_cancel_left]

/-- Strip one linear factor at a time, cancelling its image in the series ring. -/
theorem descend (a : F) (f : F[X]) (n : ℕ)
    (dv : (PowerSeries.X : PowerSeries F)^n ∣ around a f) : (X - C a)^n ∣ f := by
  induction n generalizing f with
  | zero => rw [pow_zero]; exact one_dvd _
  | succ n ih =>
    rw [pow_succ'] at dv
    have vanishes := PowerSeries.X_dvd_iff.mp ((dvd_mul_right _ _).trans dv)
    rw [specialize] at vanishes
    obtain ⟨g, rfl⟩ := dvd_iff_isRoot.mpr vanishes
    rw [map_mul, aroundFactor, mul_dvd_mul_iff_left PowerSeries.X_ne_zero] at dv
    rw [pow_succ']
    exact mul_dvd_mul_left _ (ih g dv)

/-- Hensel lifting gives a single exact series matching the chosen simple
root and hence compatible roots at every finite precision. -/
theorem liftRoot (a : F) (f : F[X]) (z : F) (hz : z^2 = f.eval a) (simple : 2*z ≠ 0) :
    ∃ w : PowerSeries F, w^2 = around a f ∧ PowerSeries.constantCoeff w = z := by
  let I : Ideal (PowerSeries F) := Ideal.span {PowerSeries.X}
  let q : (PowerSeries F)[X] := X^2 - C (around a f)
  have start : q.eval (PowerSeries.C z) ∈ I := by
    rw [Ideal.mem_span_singleton, PowerSeries.X_dvd_iff]
    simp [q, specialize, hz]
  have unit : IsUnit (q.derivative.eval (PowerSeries.C z)) := by
    rw [PowerSeries.isUnit_iff_constantCoeff, isUnit_iff_ne_zero]
    simpa [q, derivative_X_pow, ← one_add_one_eq_two] using simple
  obtain ⟨w, root, congruent⟩ := HenselianRing.is_henselian q
    (monic_X_pow_sub_C _ (by decide)) (PowerSeries.C z) start (unit.map (Ideal.Quotient.mk I))
  rw [Ideal.mem_span_singleton, PowerSeries.X_dvd_iff, map_sub, PowerSeries.constantCoeff_C,
    sub_eq_zero] at congruent
  exact ⟨w, by simpa [q, IsRoot, sub_eq_zero] using root, congruent⟩

end SplitOrder
#print axioms SplitOrder.aroundFactor
#print axioms SplitOrder.specialize
#print axioms SplitOrder.descend
#print axioms SplitOrder.liftRoot
