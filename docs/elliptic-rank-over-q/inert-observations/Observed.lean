import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

namespace EllipticRank.Observed

open Finset

variable {ι : Type} {K : Type} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

theorem eulerFactor (x : K) (hx : 0 ≤ x) :
    (1+(3/2)*x)^2 ≤ (1+x)^3 := by
  have h : 0 ≤ x^2*(3+4*x) := by positivity
  nlinarith

theorem euler (s : Finset ι) (x : ι → K) (hx : ∀ i ∈ s, 0 ≤ x i) :
    (∏ i ∈ s, (1+(3/2)*x i))^2 ≤ (∏ i ∈ s, (1+x i))^3 := by
  rw [← prod_pow, ← prod_pow]
  exact prod_le_prod₀ (fun _ _ => sq_nonneg _) (fun i hi => eulerFactor _ (hx i hi))

theorem colorBound (s : Finset ι) (b w mass : ι → K)
    (hw : ∀ i ∈ s, 0 < w i) (hm : ∀ i ∈ s, 0 ≤ mass i)
    (hb : ∀ i ∈ s, b i ^ 2 ≤ 4*mass i) :
    (∑ i ∈ s, b i)^2 ≤
    (∑ i ∈ s, (w i)⁻¹) * (4 * ∑ i ∈ s, w i * mass i) := by
  rw [mul_sum]
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul
  · exact fun i hi => inv_nonneg.mpr (hw i hi).le
  · intro i hi
    exact mul_nonneg (by norm_num) (mul_nonneg (hw i hi).le (hm i hi))
  · intro i hi
    apply (hb i hi).trans_eq
    have h : w i ≠ 0 := (hw i hi).ne'
    field_simp

theorem finalBound (M D S B E : K) (hm : 0 < M)
    (he : 0 ≤ E) (hE : M*E ≤ B) (hb : B^2 ≤ D*(4*S)) (hS : S^2 ≤ M^3) :
    M*E^4 ≤ 16*D^2 := by
  have h0 : (M*E)^2 ≤ D*(4*S) := (pow_le_pow_left₀ (mul_nonneg hm.le he) hE 2).trans hb
  apply le_of_mul_le_mul_left _ (pow_pos hm 3)
  calc
    M^3*(M*E^4) = ((M*E)^2)^2 := by ring
    _ ≤ (D*(4*S))^2 := pow_le_pow_left₀ (sq_nonneg _) h0 2
    _ = 16*D^2*S^2 := by ring
    _ ≤ 16*D^2*M^3 := mul_le_mul_of_nonneg_left hS (by positivity)
    _ = M^3*(16*D^2) := by ring

theorem signedSum (s : Finset ι) (f w : ι → K)
    (hw : ∀ i ∈ s, |w i| ≤ 1) :
    |∑ i ∈ s, w i * f i| ≤ ∑ i ∈ s, |f i| := by
  apply (abs_sum_le_sum_abs _ _).trans
  apply sum_le_sum
  intro i hi
  rw [abs_mul]
  exact mul_le_of_le_one_left (abs_nonneg _) (hw i hi)

omit [LinearOrder K] [IsStrictOrderedRing K] in
theorem blindBit (p q : K) :
    2*p-(p+q)=p-q ∧ 2*q-(p+q)= -(p-q) := by constructor <;> ring

theorem plane (survive : ℕ → K) (h : survive 0=1)
    (hs : ∀ n, survive (n+1)=survive n/2) (k : ℕ) :
    survive k - survive (k+1) = (1/2:K)^(k+1) := by
  have h0 : ∀ m, survive m = (1/2:K)^m := by
    intro m
    induction m with
    | zero => rw [h,pow_zero]
    | succ n ih => rw [hs,ih,pow_succ]; ring
  rw [h0, h0, pow_succ]; ring

theorem interval (n s t m b : K) (hn : 0 ≤ n) (hs : 0 ≤ s) (hst : s ≤ t)
    (h : n*t^2 ≤ m^2) (hm : 0 ≤ m) (hb : b^2 ≤ n*(t^2-s^2)^2) :
    b ≤ 2*m*(t-s) := by
  have aux : n*(t+s)^2 ≤ 4*m^2 := by
    have h1 : (t+s)^2 ≤ (2*t)^2 := pow_le_pow_left₀ (by linarith) (by linarith) 2
    nlinarith [mul_le_mul_of_nonneg_left h1 hn]
  have bound : b^2 ≤ (2*m*(t-s))^2 := by
    calc
      _ ≤ n*(t^2-s^2)^2 := hb
      _ = n*(t+s)^2*(t-s)^2 := by ring
      _ ≤ 4*m^2*(t-s)^2 := mul_le_mul_of_nonneg_right aux (sq_nonneg _)
      _ = _ := by ring
  have h0 : 0 ≤ 2*m*(t-s) := mul_nonneg (by positivity) (sub_nonneg.mpr hst)
  nlinarith

theorem witness : (35:ℕ) = 5*7 ∧ (91:ℕ) = 13*7 ∧
    35%8=91%8 ∧ 5%8=13%8 := by decide

end EllipticRank.Observed
