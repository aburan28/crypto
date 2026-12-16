import Mathlib.Algebra.Polynomial.FieldDivision
import Mathlib.NumberTheory.LegendreSymbol.QuadraticChar.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

noncomputable section
namespace CubicBias
open Polynomial

variable {p : ℕ} [Fact p.Prime]

/-- The polynomial remaining after multiplying the ordinary k-th derivative
by f^k and retaining the original factor f^e. Subtraction takes place in
the coefficient field, also when k exceeds e. -/
def jet (f : (ZMod p)[X]) (e i : ℕ) : ℕ → (ZMod p)[X]
  | 0 => X^i
  | k+1 => f * derivative (jet f e i k) +
      C ((e : ZMod p) - k) * derivative f * jet f e i k

private theorem mulDerivativeDegree (f g : (ZMod p)[X]) (deg : f.natDegree = 3) :
    (f * derivative g).natDegree ≤ g.natDegree + 2 := by
  by_cases zero : g.natDegree = 0
  · obtain ⟨z,rfl⟩ := natDegree_eq_zero.mp zero
    simp
  · exact natDegree_mul_le.trans (by have := natDegree_derivative_le g; omega)

/-- A cubic raises the degree budget by at most two per derivative. -/
theorem jetDegree (f : (ZMod p)[X]) (deg : f.natDegree = 3) (e i k : ℕ) :
    (jet f e i k).natDegree ≤ i + 2*k := by
  induction k with
  | zero => simp [jet]
  | succ k ih =>
    rw [jet]
    refine (natDegree_add_le _ _).trans (max_le ?_ ?_)
    · exact (mulDerivativeDegree f _ deg).trans (by omega)
    · have dh := natDegree_derivative_le f
      have le : (C ((e : ZMod p) - k) * derivative f).natDegree ≤ 2 :=
        natDegree_mul_le.trans (by rw [natDegree_C]; omega)
      exact natDegree_mul_le.trans (by omega)

private theorem weightedPower (f g : (ZMod p)[X]) (k : ℕ) :
    f * derivative (f^k * g) =
      C (k : ZMod p) * derivative f * (f^k * g) + f^(k+1) * derivative g := by
  rw [derivative_mul]
  cases k with
  | zero => simp
  | succ k =>
    rw [derivative_pow_succ, Nat.cast_succ]
    ring

/-- The p-th power contributes nothing under differentiation. Keeping it
outside the jet makes the degree bound independent of j and p. -/
theorem jetFormula (f : (ZMod p)[X]) (e i j k : ℕ) :
    f^k * derivative^[k] (f^e * X^i * X^(p*j)) = f^e * jet f e i k * X^(p*j) := by
  have frozen : derivative (X^(p*j) : (ZMod p)[X]) = 0 := by
    rw [derivative_X_pow, Nat.cast_mul, ZMod.natCast_self, zero_mul, map_zero, zero_mul]
  induction k with
  | zero => simp [jet]
  | succ k ih =>
    have h := congrArg (fun q => f * derivative q) ih
    rw [weightedPower, ih, mul_assoc (f^e), weightedPower, derivative_mul,
      frozen, mul_zero, add_zero] at h
    rw [Function.iterate_succ_apply', eq_sub_of_add_eq' h, jet, map_sub]
    ring

end CubicBias
#print axioms CubicBias.jetDegree
#print axioms CubicBias.jetFormula
