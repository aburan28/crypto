import CubicLabels
import RadicalLaw

noncomputable section
namespace LabelRadicals
open Polynomial LiftMean IntervalTarget

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} (c : Inputs h A B)
    {K : Type} [Field K] [Algebra (ZMod p)[X] K]
    (y : (interval p h) → K)
    (inj : Function.Injective (algebraMap (ZMod p)[X] K))
    (square : ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] K (rad A B t.val))

/-- The coefficient on the generic parameter differential, omitting the
common factor one half. The index set includes labels of weight zero. -/
def form (m : (interval p h) → ℤ) : K :=
  ∑ t, algebraMap (ZMod p)[X] K (C ((m t : ZMod p) * t.val)) / y t

include c inj square in
theorem rootNe (t : interval p h) : y t ≠ 0 := by
  intro hz
  have bad := square t
  rw [hz, zero_pow (by decide : 2 ≠ 0), ← map_zero (algebraMap (ZMod p)[X] K)] at bad
  exact (radIrreducible c t).ne_zero (inj bad.symm)

set_option maxHeartbeats 550000 in
include c inj square in
/-- No relation with constant coefficients survives clearing the radicals,
except when each coefficient vanishes in the prime field. -/
theorem independent (v : (interval p h) → ZMod p)
    (hz : ∑ t, algebraMap (ZMod p)[X] K (C (v t)) / y t = 0) :
    ∀ t, v t = 0 := by
  have clear : ∑ t, algebraMap (ZMod p)[X] K (C (v t)) *
      ∏ j ∈ Finset.univ.erase t, y j = 0 := by
    have mult := congrArg (fun z => z * ∏ t, y t) hz
    rw [Finset.sum_mul, zero_mul] at mult
    refine Eq.trans (Finset.sum_congr rfl fun t _ => ?_) mult
    rw [← Finset.mul_prod_erase Finset.univ y (Finset.mem_univ t), ← mul_assoc,
      div_mul_cancel₀ _ (rootNe c y inj square t)]
  have units : ∀ t, C (v t) ≠ 0 → IsUnit (C (v t)) := by
    intro t ht
    exact (isUnit_iff_ne_zero.mpr (fun he => ht (by rw [he,map_zero]))).map C
  have z := separate (fun t : interval p h => rad A B t.val) (fun t => C (v t)) y inj square
    (radCoprime c) (radNonunit c) units clear
  intro t
  exact C_injective ((z t).trans (map_zero C).symm)

include c inj square in
theorem smallCounts (m : (interval p h) → ℤ) (small : ∀ t, |m t| ≤ 14)
    (zero : form y m = 0) : ∀ t, m t = 0 := by
  intro t
  have eq := independent c y inj square (fun j => (m j : ZMod p) * j.val) zero t
  have cast := (mul_eq_zero.mp eq).resolve_right (c.labels t.val t.property).1
  refine Int.eq_zero_of_dvd_of_natAbs_lt_natAbs
    ((ZMod.intCast_zmod_eq_zero_iff_dvd (m t) p).mp cast) ?_
  have hs := small t
  rw [Int.abs_eq_natAbs] at hs
  have := c.large
  omega

end LabelRadicals
#print axioms LabelRadicals.rootNe
#print axioms LabelRadicals.independent
#print axioms LabelRadicals.smallCounts
