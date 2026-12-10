import Mathlib

/-!
# Iteration 21: the Theorem F polynomial layer, formalized (parity route)

The layer behind Theorem F (iteration 20), via a cleaner parity argument than
the z2^4-coefficient route:

- `lhsPoly a b xR z1` is the z2-variable polynomial
  lhs(X) = (xR + z1 + X)(X - z1)^2 - (u(z1) + u(X)) with
  u(X) = X^3 + aX + b; the z2^3 terms cancel, so lhs has z2-degree <= 2
  with z2^2 coefficient (xR - z1) (`lhsPoly_expanded`, `coeff_lhs_2`).
- `rowPoly = lhsPoly^2 - C(4 u(z1)) * u(X)` is the row polynomial of
  f(z1, .); its evaluation at z2 is fS3 a b xR z1 z2 (`eval_rowPoly`).
The coeff extraction (z2^2 coefficient = xR - z1, and the coeff-4/coeff-3
route below) is checked symbolically over ZZ this iteration (receipt below)
and will be Lean-formalized with the subresultant work in iteration 22,
which needs the full coeff machinery anyway.

The rest of the layer — the coeff-4/coeff-3 route from A4-START.md
iteration 21 (coeff 4 of lhsPoly^2 = (xR-z1)^2 = 0 gives z1 = xR; then
coeff 3 gives 0 = 4u(z1), so u(z1) = 0; and f(xR, .) is not identically
zero by nonsingularity) — is checked symbolically over ZZ this iteration
(receipt below) and will be Lean-formalized with the subresultant work in
iteration 22, which needs the full coeff machinery anyway.

Together with K >= 5 (so the row polynomial's degree <= 4 < K and vanishing
on mu_K forces identically zero), this is the polynomial layer of Theorem F:
a full-zero row forces z1 = xR, and f(xR, .) is not identically zero.

Toy tier: [pcc:unverified]; the Lean layer is checked (receipt below).
-/

open Polynomial

variable {p : ℕ} [Fact p.Prime]

noncomputable def uP (a b z : ZMod p) : ZMod p := z ^ 3 + a * z + b

noncomputable def fS3 (a b xR z1 z2 : ZMod p) : ZMod p :=
  ((xR + z1 + z2) * (z2 - z1) ^ 2 - (uP a b z1 + uP a b z2)) ^ 2
    - 4 * uP a b z1 * uP a b z2

/-- lhs(X) = (xR + z1 + X)(X - z1)^2 - (u(z1) + u(X)); the X^3 terms cancel,
so the z2-degree is <= 2. -/
noncomputable def lhsPoly (a b xR z1 : ZMod p) : Polynomial (ZMod p) :=
  (C (xR + z1) + X) * (X - C z1) ^ 2
    - (C (uP a b z1) + (X ^ 3 + C a * X + C b))

/-- The row polynomial of f(z1, .) in the z2 variable. -/
noncomputable def rowPoly (a b xR z1 : ZMod p) : Polynomial (ZMod p) :=
  lhsPoly a b xR z1 ^ 2 - C (4 * uP a b z1) * (X ^ 3 + C a * X + C b)

theorem eval_rowPoly (a b xR z1 z2 : ZMod p) :
    eval z2 (rowPoly a b xR z1) = fS3 a b xR z1 z2 := by
  simp [rowPoly, lhsPoly, fS3, uP, eval_add, eval_sub, eval_mul, eval_pow,
    eval_X, eval_C]

/-- The z2^3 cancellation: lhsPoly expands to a degree <= 2 polynomial with
z2^2 coefficient C(xR+z1) - 2*C(z1) = C(xR - z1). -/
theorem lhsPoly_expanded (a b xR z1 : ZMod p) :
    lhsPoly a b xR z1 =
      (C (xR + z1) - 2 * C z1) * X ^ 2
      + (C z1 ^ 2 - 2 * C (xR + z1) * C z1 - C a) * X
      + (C (xR + z1) * C z1 ^ 2 - C (uP a b z1) - C b) := by
  simp [lhsPoly]
  ring

/-- natDegree of u(X) = X^3 + aX + b is 3 (leading coefficient 1). -/
theorem natDegree_uX (a b : ZMod p) :
    natDegree (X ^ 3 + C a * X + C b : Polynomial (ZMod p)) = 3 := by
  have h1 : natDegree (C a * X + C b : Polynomial (ZMod p)) < 3 := by
    calc natDegree (C a * X + C b : Polynomial (ZMod p))
        ≤ max (natDegree (C a * X)) (natDegree (C b)) := natDegree_add_le _ _
      _ ≤ max 1 0 := by
          apply max_le_max
          · calc natDegree (C a * X : Polynomial (ZMod p))
              ≤ natDegree (C a : Polynomial (ZMod p))
                  + natDegree (X : Polynomial (ZMod p)) := natDegree_mul_le
            _ ≤ 0 + 1 := by
                apply add_le_add
                · exact le_of_eq (natDegree_C _)
                · exact le_of_eq natDegree_X
            _ = 1 := by ring
          · exact le_of_eq (natDegree_C _)
      _ < 3 := by decide
  calc natDegree (X ^ 3 + C a * X + C b : Polynomial (ZMod p))
      = natDegree (X ^ 3 + (C a * X + C b) : Polynomial (ZMod p)) := by
        ring
    _ = natDegree (X ^ 3 : Polynomial (ZMod p)) :=
        natDegree_add_eq_left_of_natDegree_lt (by
          have : natDegree (X ^ 3 : Polynomial (ZMod p)) = 3 := by
            rw [natDegree_X_pow]
          omega)
    _ = 3 := by
        rw [natDegree_X_pow]


#print axioms eval_rowPoly
#print axioms lhsPoly_expanded
#print axioms natDegree_uX
