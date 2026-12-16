import LocalInput
import Mathlib.Algebra.Polynomial.SpecificDegree

noncomputable section
namespace LabelRadicals
open Polynomial IntervalTarget LiftMean

/-- Substituting a label times the common variable into the cubic. -/
def rad {F : Type} [Field F] (A B t : F) : F[X] :=
  (C t * X)^3 + C A * (C t * X) + C B

private theorem degreeRad {F : Type} [Field F] (A B t : F) (ht : t ≠ 0) :
    (rad A B t).natDegree = 3 := by
  have top : ((C t * X)^3).natDegree = 3 := by
    rw [natDegree_pow, natDegree_C_mul ht, natDegree_X, mul_one]
  have low : (C A * (C t * X)).natDegree ≤ 1 := by
    apply le_trans natDegree_mul_le
    rw [natDegree_C, natDegree_C_mul ht, natDegree_X, zero_add]
  have lt : (C A * (C t * X)).natDegree < ((C t * X)^3).natDegree := by omega
  rw [rad, natDegree_add_eq_left_of_natDegree_lt, natDegree_add_eq_left_of_natDegree_lt lt, top]
  rw [natDegree_C, natDegree_add_eq_left_of_natDegree_lt lt, top]
  decide

private theorem coeffRad {F : Type} [Field F] (A B t : F) :
    (rad A B t).coeff 3 = t^3 := by
  simp [rad, mul_pow, ← map_pow, coeff_X_pow]

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p}

theorem radIrreducible (c : Inputs h A B) (i : interval p h) :
    Irreducible (rad A B i.val) := by
  have hi := (c.labels i.val i.property).1
  apply irreducible_of_degree_le_three_of_not_isRoot
  · rw [degreeRad A B _ hi]
    decide
  · intro x
    simpa [IsRoot, rad, cubic] using c.noRoot (i.val*x)

theorem radNonunit (c : Inputs h A B) (i : interval p h) :
    ¬ IsUnit (rad A B i.val) :=
  (radIrreducible c i).not_isUnit

/-- Cubing a label does not wrap in the prime field, even if cubing the
whole field is many-to-one. -/
private theorem labelCube (gap : h^7 ≤ p-1) (i : interval p h) :
    (i.val^3).val = i.val.val^3 := by
  obtain ⟨pos, bound⟩ := (intervalMem gap i.val).mp i.property
  have hp := (Fact.out : p.Prime).one_lt
  have : Fact (1 < p) := ⟨hp⟩
  apply ZMod.val_pow
  calc
    i.val.val^3 ≤ h^3 := Nat.pow_le_pow_left (by omega) _
    _ ≤ h^7 := Nat.pow_le_pow_right (by omega) (by decide)
    _ < p := by omega

/-- Associated cubics would have equal constant terms, forcing their unit
factor to be one. Comparing cubic terms then identifies the labels. -/
theorem radCoprime (c : Inputs h A B) (i j : interval p h) (hne : i ≠ j) :
    IsCoprime (rad A B i.val) (rad A B j.val) := by
  have hi := radIrreducible c i
  rw [hi.coprime_iff_not_dvd, hi.dvd_irreducible_iff_associated (radIrreducible c j)]
  rintro ⟨u, he⟩
  obtain ⟨r, _, hr⟩ := Polynomial.isUnit_iff.mp u.isUnit
  rw [← hr] at he
  have const := congrArg (eval 0) he
  have hr1 : r = 1 := by
    apply mul_left_cancel₀ c.nzB
    simpa [rad] using const
  rw [hr1, map_one, mul_one] at he
  have cubes := congrArg (fun q : (ZMod p)[X] => q.coeff 3) he
  simp only [coeffRad] at cubes
  have eq := congrArg ZMod.val cubes
  rw [labelCube c.lo i, labelCube c.lo j] at eq
  exact hne (Subtype.ext (ZMod.val_injective p ((Nat.pow_left_inj (by decide : 3 ≠ 0)).mp eq)))

end LabelRadicals

#print axioms LabelRadicals.radIrreducible
#print axioms LabelRadicals.radNonunit
#print axioms LabelRadicals.radCoprime
