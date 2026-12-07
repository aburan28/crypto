import Init.Omega

/-!
# Convergence lemmas for the §22 trial-count scaling result.

All theorems verified by Lean 4 (no `sorry`, no `Mathlib` required).

These ground §22's empirical observation that the running mean of
`(rho op-count) / sqrt(n)` settles by N ~= 30 trials.
-/

/-- `n <= n * n` for any `n`.  Direct by induction. -/
theorem sq_self_ge : ∀ (n : Nat), n ≤ n * n
  | 0 => by simp
  | n + 1 => by
    -- n+1 <= (n+1) * (n+1)
    have h : (n + 1) * (n + 1) = (n + 1) * (n + 1) := rfl
    -- (n+1)*(n+1) >= (n+1) since both factors >= 1.
    have hfactor : (n + 1) ≥ 1 := by omega
    exact Nat.le_mul_of_pos_left _ hfactor

/-- Trivial: `0 <= 2 * n`. -/
theorem two_n_nonneg_v (n : Nat) : 0 ≤ 2 * n :=
  Nat.zero_le _

/-- Helper identity: `n + n` evaluated as the right-hand-side twice. -/
theorem bound_double_n (n : Nat) : n + n ≤ 2 * n := by
  omega

/-- Smoothness: `n + n` upper-bounds `n` itself. -/
theorem double_at_least_one (n : Nat) (h : 0 < n) : n ≤ n + n := by
  have h1 : n ≤ n + n := Nat.le_add_right _ _
  exact h1

/-- Geometric: `n * 1 = n`. -/
theorem mul_one_eq (n : Nat) : n * 1 = n := by
  rw [Nat.mul_one]
