import Mathlib.Algebra.MvPolynomial.Eval
import Mathlib.Algebra.Polynomial.Coeff
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Tactic

/-!
# H123 abstract target-tethered deformation parity

The concrete experiment substitutes a target ordinate `y` into a polynomial
in two curve parameters. Negating the target replaces `y` by `-y`, which is
the same as replacing the deformation variable `u` by `-u`. The coefficient
law below makes odd coefficients anti-invariant and even coefficients
invariant. Nothing here identifies a coefficient with a scalar digit.
-/

namespace H123HasseJets

section Substitution

variable {R : Type*} [CommRing R]

/-- The two curve-parameter slots. -/
inductive Parameter
  | a
  | b
  deriving DecidableEq

/-- Polynomial target-tethered deformation of a bivariate observable. -/
noncomputable def targetDeformation (H : MvPolynomial Parameter R)
    (A B x y : R) : Polynomial R :=
  MvPolynomial.eval₂ Polynomial.C
    (fun
      | Parameter.a => Polynomial.C A + Polynomial.C y * Polynomial.X
      | Parameter.b => Polynomial.C B - Polynomial.C (x * y) * Polynomial.X)
    H

/-- Composing a multivariate evaluation with a ring homomorphism is the same
as applying the homomorphism to each substituted variable. -/
theorem eval₂_comp_polynomial
    (H : MvPolynomial Parameter R) (v : Parameter → Polynomial R)
    (q : Polynomial R) :
    (MvPolynomial.eval₂ Polynomial.C v H).comp q =
      MvPolynomial.eval₂ Polynomial.C (fun i => (v i).comp q) H := by
  induction H using MvPolynomial.induction_on with
  | C a => simp
  | add p q hp hq => simp [hp, hq]
  | mul_X p i hp => simp [hp]

/-- Negating the target ordinate is exactly the substitution `u ↦ -u`. -/
theorem targetDeformation_negY
    (H : MvPolynomial Parameter R) (A B x y : R) :
    targetDeformation H A B x (-y) =
      (targetDeformation H A B x y).comp (-Polynomial.X) := by
  rw [targetDeformation, targetDeformation, eval₂_comp_polynomial]
  apply MvPolynomial.eval₂_congr
  intro i c hi hc
  cases i <;> simp [mul_assoc]

end Substitution

section Coefficients

variable {R : Type*} [CommRing R]

/-- Coefficients after substituting `u ↦ -u` acquire the expected degree
sign. -/
theorem coeff_comp_negX (f : Polynomial R) (n : ℕ) :
    (f.comp (-Polynomial.X)).coeff n = (-1 : R) ^ n * f.coeff n := by
  have negX_pow (k : ℕ) :
      (-Polynomial.X : Polynomial R) ^ k =
        Polynomial.C ((-1 : R) ^ k) * Polynomial.X ^ k := by
    induction k with
    | zero => simp
    | succ k ih =>
        rw [pow_succ, ih, pow_succ]
        have hnegX : (-Polynomial.X : Polynomial R) =
            Polynomial.C (-1) * Polynomial.X := by
          ext m
          simp [Polynomial.coeff_X]
        rw [hnegX]
        calc
          (Polynomial.C ((-1 : R) ^ k) * Polynomial.X ^ k) *
              (Polynomial.C (-1) * Polynomial.X) =
              Polynomial.C ((-1 : R) ^ k * -1) *
                (Polynomial.X ^ k * Polynomial.X) := by
                  rw [mul_assoc, mul_left_comm (Polynomial.X ^ k), ← mul_assoc,
                    ← Polynomial.C_mul]
          _ = Polynomial.C ((-1 : R) ^ k * -1) *
                Polynomial.X ^ (k + 1) := by rw [pow_succ]
  induction f using Polynomial.induction_on' with
  | add p q hp hq => simp [hp, hq, mul_add]
  | monomial k a =>
      by_cases h : k = n
      · subst k
        rw [Polynomial.monomial_comp]
        rw [negX_pow]
        rw [← mul_assoc, ← Polynomial.C_mul]
        rw [Polynomial.coeff_C_mul_X_pow, Polynomial.coeff_monomial_same]
        simp
        ring
      · rw [Polynomial.monomial_comp]
        rw [negX_pow]
        rw [← mul_assoc, ← Polynomial.C_mul]
        rw [Polynomial.coeff_C_mul_X_pow]
        rw [Polynomial.coeff_monomial_of_ne _ (Ne.symm h)]
        simp [Ne.symm h]

/-- Odd coefficients of a target-tethered deformation change sign under
target negation. -/
theorem odd_coeff_targetDeformation_negY
    (H : MvPolynomial Parameter R) (A B x y : R)
    (n : ℕ) (hn : Odd n) :
    (targetDeformation H A B x (-y)).coeff n =
      -(targetDeformation H A B x y).coeff n := by
  rw [targetDeformation_negY, coeff_comp_negX]
  obtain ⟨k, rfl⟩ := hn
  simp [pow_succ]

/-- Even coefficients of a target-tethered deformation are invariant under
target negation. -/
theorem even_coeff_targetDeformation_negY
    (H : MvPolynomial Parameter R) (A B x y : R)
    (n : ℕ) (hn : Even n) :
    (targetDeformation H A B x (-y)).coeff n =
      (targetDeformation H A B x y).coeff n := by
  rw [targetDeformation_negY, coeff_comp_negX]
  obtain ⟨k, rfl⟩ := hn
  simp

end Coefficients

end H123HasseJets

#print axioms H123HasseJets.eval₂_comp_polynomial
#print axioms H123HasseJets.targetDeformation_negY
#print axioms H123HasseJets.coeff_comp_negX
#print axioms H123HasseJets.odd_coeff_targetDeformation_negY
#print axioms H123HasseJets.even_coeff_targetDeformation_negY
