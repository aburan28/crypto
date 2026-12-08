import Init.Omega

/-!
# Cost-model lemmas for the §15 baseline measurements.

All theorems verified by Lean 4 (no `sorry`, no Mathlib required).

Statements:

  - `rho_log2_lower`: `Nat.sqrt n * Nat.sqrt n ≤ n`.  (Pollard rho.)
  - `gaudry_sq`: `Nat.sqrt (2 * n) * Nat.sqrt (2 * n) ≤ 2 * n`.  (Gaudry m=2.)
  - `sq_succ`: `(m + 1)^2 = m² + 2m + 1`.  (Pure arithmetic.)

These ground §15's rho-class baseline measurement.
-/

/-- Pollard rho: `Nat.sqrt n` squared is `≤ n`. -/
theorem rho_log2_lower (n : Nat) : Nat.sqrt n * Nat.sqrt n ≤ n :=
  Nat.sqrt_le n

/-- Gaudry m=2: `Nat.sqrt (2 n)` squared is `≤ 2 n`. -/
theorem gaudry_sq (n : Nat) : Nat.sqrt (2 * n) * Nat.sqrt (2 * n) ≤ 2 * n :=
  Nat.sqrt_le (2 * n)

/-- Pure arithmetic: `(m + 1)^2 = m² + 2m + 1`. -/
theorem sq_succ (m : Nat) :
    (m + 1) * (m + 1) = m * m + 2 * m + 1 := by
  simp [Nat.mul_add, Nat.add_mul]  -- expand and simplify
  omega

/-- Trivial: `0 ≤ 2 n` always. -/
theorem two_n_nonneg (n : Nat) : 0 ≤ 2 * n :=
  Nat.zero_le _

/-- For `m ≥ 1`, `m² ≥ 1`. -/
theorem sq_at_least_one (m : Nat) (h : 1 ≤ m) : 1 ≤ m * m := by
  -- 1 ≤ m implies m ≤ m * m (since m * m = m * (1*m) and m ≥ 1).
  have h1 : m ≤ m * m := Nat.le_mul_of_pos_right m (by omega)
  omega
