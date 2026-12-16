import Mathlib.Algebra.Polynomial.FieldDivision
import Mathlib.NumberTheory.LegendreSymbol.QuadraticChar.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

noncomputable section
namespace CubicBias
open Polynomial

abbrev Idx (A B : ℕ) := Bool × Fin A × Fin B

variable {p : ℕ} [Fact p.Prime] {A B : ℕ}

def atom (f : (ZMod p)[X]) (i : Idx A B) :=
  f ^ (if i.1 then (p-1)/2 else 0) * X ^ i.2.1.val * X ^ (p*i.2.2.val)

theorem atomNe (f : (ZMod p)[X]) (deg : f.natDegree = 3) (i : Idx A B) :
    atom f i ≠ 0 := by
  have nz : f ≠ 0 := ne_zero_of_natDegree_gt (n := 0) (by omega)
  exact mul_ne_zero (mul_ne_zero (pow_ne_zero _ nz) (pow_ne_zero _ X_ne_zero))
    (pow_ne_zero _ X_ne_zero)

private theorem degreeEq (f : (ZMod p)[X]) (deg : f.natDegree = 3) (i : Idx A B) :
    (atom f i).natDegree = (if i.1 then (p-1)/2 else 0) * 3 + i.2.1.val + p*i.2.2.val := by
  have nz : f ≠ 0 := ne_zero_of_natDegree_gt (n := 0) (by omega)
  rw [atom, natDegree_mul (mul_ne_zero (pow_ne_zero _ nz) (pow_ne_zero _ X_ne_zero))
      (pow_ne_zero _ X_ne_zero), natDegree_mul (pow_ne_zero _ nz) (pow_ne_zero _ X_ne_zero),
    natDegree_pow, deg, natDegree_X_pow, natDegree_X_pow]

theorem atomDegree (f : (ZMod p)[X]) (deg : f.natDegree = 3) (i : Idx A B) :
    (atom f i).natDegree ≤ A-1 + p*(B-1) + 3*((p-1)/2) := by
  rw [degreeEq f deg]
  have := Nat.mul_le_mul_left p (show i.2.2.val ≤ B-1 by omega)
  split <;> omega

/-- The two families have disjoint degree residues in the intervals
starting at zero and at (p−3)/2. -/
private theorem degreeMod (f : (ZMod p)[X]) (deg : f.natDegree = 3)
    (small : 2*A + 3 ≤ p) (i : Idx A B) :
    (atom f i).natDegree % p = (if i.1 then (p-3)/2 else 0) + i.2.1.val := by
  rw [degreeEq f deg, Nat.add_mul_mod_self_left]
  obtain ⟨t, ht⟩ := (Fact.out : p.Prime).odd_of_ne_two (by omega)
  split
  · rw [show (p-1)/2 * 3 + i.2.1.val = (p-3)/2 + i.2.1.val + p * 1 by omega,
      Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt (by omega)]
  · exact Nat.mod_eq_of_lt (by omega)

/-- The degree residue recovers the family and first exponent. Removing
these contributions recovers the remaining exponent by cancellation. -/
theorem leadingDistinct (f : (ZMod p)[X]) (deg : f.natDegree = 3)
    (A B : ℕ) (small : 2*A + 3 ≤ p) :
    Function.Injective (fun i : Idx A B => (atom f i).natDegree) := by
  rintro ⟨s,i,j⟩ ⟨t,k,l⟩ eq
  have rem := congrArg (· % p) eq
  simp only [degreeMod f deg small] at rem
  have both : s = t ∧ i = k := by
    cases s <;> cases t <;> simp only [Bool.false_eq_true, ite_false, ite_true] at rem
    · exact ⟨rfl, Fin.ext (Nat.add_left_cancel rem)⟩
    · omega
    · omega
    · exact ⟨rfl, Fin.ext (Nat.add_left_cancel rem)⟩
  obtain ⟨rfl, rfl⟩ := both
  simp only [degreeEq f deg, Nat.add_left_cancel_iff] at eq
  have last : j = l := Fin.ext (Nat.mul_left_cancel (by omega : 0 < p) eq)
  rw [last]

end CubicBias

#print axioms CubicBias.atomNe
#print axioms CubicBias.atomDegree
#print axioms CubicBias.leadingDistinct
