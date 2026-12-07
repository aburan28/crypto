/-
Formal check of the P1 facts at p = 47 (research/g3_affine_isogeny_points_20261202).

What this file proves, by kernel evaluation and norm_num only (no native_decide):
  * the k = 1 point counts of C : y^2 = f(x) and of the plane quartic X over F_47;
  * the Frobenius arithmetic: from N = (41, 2267, 103469) the genus-3 Newton identities and the
    functional equation give #J = 90523, which is prime, and the Weil bound on s_1;
  * (comment corrected 2026-12-04, see ERRATA.md E3) `counts_agree` is a tautology: `NX` is defined with the
    same literals as `N`, so it proves nothing about X. Only `N_1` of C and of X is tied to the actual curves
    (`count_C_k1`, `count_X_k1_*`); N_2, N_3 of X are not checked by this file.
What it does NOT prove: the values N_2 and N_3 themselves (counts over F_{47^2}, F_{47^3}); those
are inputs here, checked only by the independent native replay. Group-level and arithmetic only.
-/
import Mathlib

namespace P1Arithmetic

abbrev F := ZMod 47

/-- The septic of `C : y^2 = f(x)`. -/
def f (x : F) : F := x^7 + 16*x^6 + 38*x^5 + 29*x^4 + 5*x^3 + 21*x^2 + 20*x + 33

/-- The plane quartic `X`, written `G(x, y, z)`. -/
def G (x y z : F) : F :=
  z^4 + 32*y*z^3 + 21*y^2*z^2 + 10*y^3*z + 8*y^4 + 42*x*z^3 + 24*x*y*z^2 + 22*x*y^2*z
  + 25*x*y^3 + 6*x^2*z^2 + 14*x^2*y*z + 5*x^2*y^2 + 31*x^3*z + 41*x^3*y + 42*x^4

/-- `N_1(C)`: affine solutions plus the single point at infinity. -/
theorem count_C_k1 :
    (Finset.univ.filter (fun xy : F × F => xy.2^2 = f xy.1)).card + 1 = 41 := by
  decide +kernel

/-- `N_1(X)`: affine chart `z = 1` plus the points `[x : y : 0]` on the line at infinity
(nonzero solutions of `G(x, y, 0) = 0`; there are none, so `N_1(X) = 41 + 0`). -/
theorem count_X_k1_affine :
    (Finset.univ.filter (fun xy : F × F => G xy.1 xy.2 1 = 0)).card = 41 := by
  decide +kernel

theorem count_X_k1_infinity :
    (Finset.univ.filter (fun xy : F × F => (xy ≠ (0, 0)) ∧ G xy.1 xy.2 0 = 0)).card = 0 := by
  decide +kernel

/-- Frobenius arithmetic. `s k = p^k + 1 - N_k`. -/
def p : ℤ := 47
def N : ℕ → ℤ
  | 1 => 41 | 2 => 2267 | 3 => 103469 | _ => 0
def s (k : ℕ) : ℤ := p^k + 1 - N k
def e1 : ℤ := s 1
def e2 : ℤ := (e1 * s 1 - s 2) / 2
def e3 : ℤ := (e2 * s 1 - e1 * s 2 + s 3) / 3

theorem power_sums : s 1 = 7 ∧ s 2 = -57 ∧ s 3 = 355 := by decide

/-- Both Newton divisions are exact. -/
theorem newton_exact : (e1 * s 1 - s 2 = 2 * e2) ∧ (e2 * s 1 - e1 * s 2 + s 3 = 3 * e3) := by decide

theorem elementary : e1 = 7 ∧ e2 = 53 ∧ e3 = 375 := by decide

/-- `#J = 1 - e1 + e2 - e3 + e4 - e5 + e6` with the functional equation
`e4 = p e2`, `e5 = p^2 e1`, `e6 = p^3`. -/
def orderJ : ℤ := 1 - e1 + e2 - e3 + p * e2 - p^2 * e1 + p^3

theorem orderJ_eq : orderJ = 90523 := by decide

theorem orderJ_prime : Nat.Prime 90523 := by norm_num

/-- Weil bound on the trace: `s_1^2 ≤ 36 p`. -/
theorem weil_s1 : (s 1)^2 ≤ 36 * p := by decide

/-- C and X share `(N_1, N_2, N_3)`, so they share the power sums, `e_i`, L-polynomial and `#J`
(here as a statement about the counts used above, `N_X = N_C`). -/
def NX : ℕ → ℤ
  | 1 => 41 | 2 => 2267 | 3 => 103469 | _ => 0

theorem counts_agree : ∀ k ∈ ({1, 2, 3} : Finset ℕ), NX k = N k := by decide

end P1Arithmetic
