import Init.Omega

/-!
# A1 threshold lemmas

Machine-checked arithmetic behind the A1 exclusions in
`research/a1_semaev_scoping_20261206`:

* `two_pow_pred_gt`: for every `m >= 3`, `m < 2^(m-1)`.  Hence the univariate
  Coppersmith threshold exponent `1/2^(m-1)` is strictly below the density-one
  exponent `1/m`, so the standard small-root bound cannot reach a density-one
  factor base for `m >= 3`.
* `box_ge_enum`: the box variety has at least as many points as the direct
  search's candidate count, `L^(m-1) <= L^m` for `L >= 1`.
-/

/-- Auxiliary form: for every `k`, `k + 3 < 2^(k+2)`. -/
theorem aux (k : Nat) : k + 3 < 2 ^ (k + 2) := by
  induction k with
  | zero => decide
  | succ k ih =>
      have hpow : 2 ^ (k + 1 + 2) = 2 ^ (k + 2) * 2 := by
        rw [show k + 1 + 2 = (k + 2) + 1 by omega, Nat.pow_succ]
      rw [hpow]
      have hle : k + 4 ≤ 2 ^ (k + 2) := by omega
      have hlt : 2 ^ (k + 2) < 2 ^ (k + 2) * 2 := by
        rw [Nat.mul_two]
        exact Nat.lt_add_of_pos_right (by omega)
      omega

/-- For every `m >= 3`, `m < 2^(m-1)`. -/
theorem two_pow_pred_gt (m : Nat) (h : 3 ≤ m) : m < 2 ^ (m - 1) := by
  have hkm : m - 3 + 3 = m := by omega
  have hke : m - 3 + 2 = m - 1 := by omega
  have := aux (m - 3)
  rw [hke, hkm] at this
  exact this

/-- The box variety is at least as large as the direct search's candidate set:
`L^(m-1) <= L^m` for `L >= 1`. -/
theorem box_ge_enum (L m : Nat) (hL : 1 ≤ L) : L ^ (m - 1) ≤ L ^ m := by
  cases m with
  | zero => simp
  | succ k =>
      rw [Nat.succ_sub_one, Nat.pow_succ]
      exact Nat.le_mul_of_pos_right (L ^ k) (by omega)

/-- The elimination gap: for `L <= p`, `L^e <= p^e`, so enumerating the
algebraic solution set (`p^(m-1)` points) is never cheaper than the direct box
search (`L^(m-1)` candidates). -/
theorem elim_gap (p L e : Nat) (h : L ≤ p) : L ^ e ≤ p ^ e :=
  Nat.pow_le_pow_left h e
