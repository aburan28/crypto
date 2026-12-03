/-
  Arithmetic of the cube-root barrier (Mathlib).
  Index calculus: |FB| = r^{1/m}, total = |FB| * T, so a cube-root total needs
  T = r^{1/3 - 1/m}.  The treewidth floor gives T >= r^{1/4}; the two are
  compatible exactly when m >= 12.  Multi-target: with N = r^{1/3} targets the
  shared table is sqrt(N r) = r^{2/3} and the per-target walk is r^{1/3}.
-/

import Mathlib

open Real

namespace CubeRootBarrier

/-- The index-calculus split: `r^{1/m} * r^{1/3 - 1/m} = r^{1/3}`. -/
theorem ic_split (r : ℝ) (hr : 0 < r) (m : ℕ) (hm : 0 < m) :
    r ^ ((1 : ℝ) / m) * r ^ ((1 : ℝ) / 3 - 1 / m) = r ^ ((1 : ℝ) / 3) := by
  rw [← Real.rpow_add hr]
  congr 1
  have hm' : (m : ℝ) ≠ 0 := by exact_mod_cast (Nat.pos_iff_ne_zero.mp hm)
  field_simp
  ring

/-- The floor and the budget are compatible exactly when `m >= 12`:
`1/4 <= 1/3 - 1/m  ↔  12 <= m`. -/
theorem window (m : Nat) (hm : 0 < m) :
    (1 : ℝ) / 4 ≤ (1 : ℝ) / 3 - 1 / m ↔ 12 ≤ m := by
  have hm' : (0 : ℝ) < m := by exact_mod_cast hm
  have h1 : (1 : ℝ) / 3 - 1 / m = ((m : ℝ) - 3) / (3 * m) := by
    field_simp
  rw [h1, le_div_iff₀ (by positivity : (0 : ℝ) < 3 * m)]
  constructor
  · intro h
    by_contra hlt
    have hlt' : (m : ℝ) < 12 := by exact_mod_cast lt_of_not_ge hlt
    nlinarith
  · intro h
    have h' : (12 : ℝ) ≤ m := by exact_mod_cast h
    nlinarith

/-- Multi-target: with `N = r^{1/3}` targets the shared table is
`sqrt(N r) = r^{2/3}`, and the per-target walk is `r / r^{2/3} = r^{1/3}`. -/
theorem multi_target (r : ℝ) (hr : 0 < r) :
    Real.sqrt (r ^ ((1 : ℝ) / 3) * r) = r ^ ((2 : ℝ) / 3) ∧
      r / r ^ ((2 : ℝ) / 3) = r ^ ((1 : ℝ) / 3) := by
  constructor
  · have hmul : r ^ ((1 : ℝ) / 3) * r = r ^ ((1 : ℝ) / 3 + 1) := by
      rw [Real.rpow_add hr, Real.rpow_one]
    rw [hmul, show (1 : ℝ) / 3 + 1 = 4 / 3 by norm_num, Real.sqrt_eq_rpow,
      ← Real.rpow_mul (le_of_lt hr)]
    congr 1
    norm_num
  · have hsub : r / r ^ ((2 : ℝ) / 3) = r ^ (1 - 2 / 3 : ℝ) := by
      rw [Real.rpow_sub hr, Real.rpow_one]
    rw [hsub]
    congr 1
    norm_num

/-- AM-GM: `2 sqrt(S r) <= S + r`. -/
theorem advice_amgm (S r : ℝ) (hS : 0 < S) (hr : 0 < r) :
    2 * Real.sqrt (S * r) ≤ S + r := by
  have hmul : Real.sqrt (S * r) = Real.sqrt S * Real.sqrt r := by
    rw [Real.sqrt_mul (le_of_lt hS)]
  have hS2 : Real.sqrt S ^ 2 = S := Real.sq_sqrt (le_of_lt hS)
  have hr2 : Real.sqrt r ^ 2 = r := Real.sq_sqrt (le_of_lt hr)
  have hnn : 0 ≤ (Real.sqrt S - Real.sqrt r) ^ 2 := sq_nonneg _
  nlinarith

/-- Without advice, building an `S`-point table and walking costs at least
`2 sqrt r`: `S + r/S >= 2 sqrt r`. -/
theorem advice_bound (S r : ℝ) (hS : 0 < S) (hr : 0 < r) :
    2 * Real.sqrt r ≤ S + r / S := by
  have h := advice_amgm S (r / S) hS (div_pos hr hS)
  have hmul : S * (r / S) = r := by
    field_simp
  rwa [hmul] at h

/-- Door 2: affine-shift targets collide trivially —
`(Q + t1 • P) - (Q + t2 • P) = (t1 - t2) • P`. -/
theorem door2_shift {G : Type*} [AddCommGroup G] (P Q : G) (t1 t2 : ℤ) :
    (Q + t1 • P) - (Q + t2 • P) = (t1 - t2) • P := by
  rw [sub_smul]
  abel

end CubeRootBarrier
