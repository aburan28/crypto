import Local
import Mathlib.Algebra.Polynomial.RingDivision
import Mathlib.Algebra.Polynomial.Eval.Coeff
import Mathlib.Algebra.Field.Rat

noncomputable section
namespace LastCoordinate.Checks
open Polynomial

/-- T(T-X)² has a permanent T factor. -/
def splitP : Polynomial (ℚ[X]) := X * ((X - C X) * (X - C X))

theorem splitCoeff : splitP.coeff 1 = (X : ℚ[X])^2 := by
  rw [splitP, coeff_X_mul]
  simp [coeff_zero_eq_eval_zero, pow_two]

theorem splitDegree : splitP.natTrailingDegree = 1 := by
  have nz : splitP.coeff 1 ≠ 0 := by simp [splitCoeff]
  have ne : splitP ≠ 0 := by intro h; simp [h] at nz
  refine le_antisymm (natTrailingDegree_le_of_ne_zero nz) (le_natTrailingDegree ne ?_)
  intro i hi
  have : i = 0 := by omega
  subst i
  exact coeff_X_mul_zero _

theorem splitOrder : (splitP.coeff splitP.natTrailingDegree).rootMultiplicity 0 = 2 := by
  rw [splitDegree, splitCoeff]
  simpa using rootMultiplicity_X_sub_C_pow (0:ℚ) 2

/-- T²-X specializes to two copies of T. -/
def branch : Polynomial (ℚ[X]) := X^2 - C X

theorem reduction : branch.map (evalRingHom (0:ℚ)) = X * X := by
  simp [branch, pow_two]

theorem branchCoeff : branch.coeff 0 = -X := by
  simp [branch, coeff_X_pow]

theorem branchDegree : branch.natTrailingDegree = 0 := by
  exact natTrailingDegree_eq_zero.mpr (Or.inr (by simp [branchCoeff]))

theorem branchOrder : (branch.coeff 0).rootMultiplicity 0 = 1 := by
  rw [branchCoeff]
  have h := rootMultiplicity_mul_X_sub_C_pow (a := (0:ℚ)) (n := 1) (p := C (-1)) (by simp)
  rw [rootMultiplicity_C] at h
  simpa using h

/-- Even arbitrary slopes cannot lift both vanishing factors modulo X². -/
theorem noLift (u v : Fin 2 → ℚ[X]) (hit : ∀ i, (u i).eval 0 = 0) :
    ¬ (∀ j, (X - C (0:ℚ))^2 ∣ branch.coeff j - (∏ i, line (u i) (v i)).coeff j) := by
  intro split
  have h := LastCoordinate.order Finset.univ u v 0 0
  have both : (Finset.univ.filter fun i => (u i).eval 0 = 0) = Finset.univ :=
    Finset.filter_true_of_mem (fun i _ => hit i)
  rw [both, Finset.card_univ, Fintype.card_fin, Nat.sub_zero] at h
  have dv : (X - C (0:ℚ))^2 ∣ branch.coeff 0 := by
    simpa only [sub_add_cancel] using dvd_add (split 0) h
  have mult := (le_rootMultiplicity_iff (show branch.coeff 0 ≠ 0 by simp [branchCoeff])).mpr dv
  rw [branchOrder] at mult
  omega

end LastCoordinate.Checks

#print axioms LastCoordinate.Checks.splitCoeff
#print axioms LastCoordinate.Checks.splitDegree
#print axioms LastCoordinate.Checks.splitOrder
#print axioms LastCoordinate.Checks.reduction
#print axioms LastCoordinate.Checks.branchCoeff
#print axioms LastCoordinate.Checks.branchDegree
#print axioms LastCoordinate.Checks.branchOrder
#print axioms LastCoordinate.Checks.noLift
