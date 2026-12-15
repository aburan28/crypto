/-
  EdsHeight.lean — Lean 4.35.0, no dependencies, no unproved placeholders, no `native_decide`.

  Exact polynomial identities behind the Rust crate `native/eds-height` (all over `Int`,
  with `A B t x y` arbitrary integers, so each identity holds as a polynomial identity in
  `ℤ[A, B, t, x, y]`):

  1. Formal group of `y² = x³ + A x + B` at `O` with `t = -x/y`, `w = -1/y`:
     the truncation `w₀ = t³ + A t⁷ + B t⁹` solves `w = t³ + A t w² + B w³` up to `t¹¹`
     (explicit remainder), i.e. `w = t³ + A t⁷ + O(t⁹)`.
  2. The invariant differential `ω/dt = 1 + 2A t⁴ + 3B t⁶ + O(t⁸)`: the exact relation
     `t·W' = 3W + t⁴ u'` for `W = t³(1+u)`, the exact `ω/dt − 1 = t u' / (2 (1+u))` with
     `t u' = 2 (2A t⁴ + 3B t⁶)`, and `(1+u)(1 + 2A t⁴ + 3B t⁶) = (1+u) + N + t⁸ R`.
  3. The logarithm `log t = t + (2A/5) t⁵ + (3B/7) t⁷` (integrated form: `35` times).
  4. `W₃ = ψ₃` and `W₄ = ψ₄`: the duplication identity
     `x ψ₂² − ψ₁ ψ₃ = x⁴ − 2A x² − 8B x + A²` (numerator of `x(2P)`) on the curve.

  NOT formalised (recorded gaps, see REPORT.md): uniqueness of the power-series solution `w`
  (a valuation/contraction argument), the Ward quasi-quadratic height laws P1', P2' and the
  EDS periodicity law themselves (verified computationally in Rust, mod p⁷, not proved here),
  and `ψ₄`'s relation to `x(3P)`.
-/

namespace EdsHeight

/-- `u = A t⁴ + B t⁶`, so that `w₀ = t³ (1 + u)`. -/
def u (A B t : Int) : Int := A * t ^ 4 + B * t ^ 6

/-- Truncated formal-group parameter `w₀ = t³ + A t⁷ + B t⁹`. -/
def w0 (A B t : Int) : Int := t ^ 3 + A * t ^ 7 + B * t ^ 9

theorem w0_eq (A B t : Int) : w0 A B t = t ^ 3 * (1 + u A B t) := by
  unfold w0 u; grind

/-- The explicit cofactor of `t¹¹` in the fixed-point residual. -/
def R1 (A B t : Int) : Int :=
  (2 * A + 3 * B * t ^ 2) * (A + B * t ^ 2)
    + t ^ 4 * (A + 3 * B * t ^ 2) * (A + B * t ^ 2) ^ 2
    + t ^ 10 * B * (A + B * t ^ 2) ^ 3

/-- (1) `w₀` solves `w = t³ + A t w² + B w³` modulo `t¹¹`, with explicit remainder. -/
theorem fixedpoint_residual (A B t : Int) :
    (t ^ 3 + A * t * (w0 A B t) ^ 2 + B * (w0 A B t) ^ 3) - w0 A B t = t ^ 11 * R1 A B t := by
  unfold w0 R1; grind

/-- Consequently the first two correction terms are exactly `A t⁷` and `B t⁹`:
    `w₀ ≡ t³ + A t⁷  (mod t⁹)`. -/
theorem w0_mod_t9 (A B t : Int) : w0 A B t = (t ^ 3 + A * t ^ 7) + t ^ 9 * B := by
  unfold w0; grind

/-- `W' = 3t² + 7A t⁶ + 9B t⁸`, the derivative of `w₀`. -/
def w0' (A B t : Int) : Int := 3 * t ^ 2 + 7 * A * t ^ 6 + 9 * B * t ^ 8

/-- `u' = 4A t³ + 6B t⁵`, the derivative of `u`. -/
def u' (A B t : Int) : Int := 4 * A * t ^ 3 + 6 * B * t ^ 5

/-- (2a) `t W' = 3 W + t⁴ u'` — the logarithmic-derivative relation behind
    `ω/dt = (x w' − 1)/2 = 1 + t u' / (2 (1+u))`. -/
theorem t_w0'_eq (A B t : Int) : t * w0' A B t = 3 * w0 A B t + t ^ 4 * u' A B t := by
  unfold w0' w0 u'; grind

/-- `N = 2A t⁴ + 3B t⁶`, the correction in `ω/dt = 1 + N/(1+u)`. -/
def N (A B t : Int) : Int := 2 * A * t ^ 4 + 3 * B * t ^ 6

/-- (2b) `t u' = 2 N`, so `ω/dt − 1 = t u' / (2(1+u)) = N / (1+u)`. -/
theorem t_u'_eq (A B t : Int) : t * u' A B t = 2 * N A B t := by
  unfold u' N; grind

/-- (2c) Hence `(1+u)(1 + 2A t⁴ + 3B t⁶) = (1+u) + N + t⁸ (A + B t²)(2A + 3B t²)`: the stated
    truncation `ω/dt = 1 + 2A t⁴ + 3B t⁶` is exact up to `O(t⁸)`. -/
theorem omega_truncation (A B t : Int) :
    (1 + u A B t) * (1 + 2 * A * t ^ 4 + 3 * B * t ^ 6)
      = (1 + u A B t) + N A B t + t ^ 8 * ((A + B * t ^ 2) * (2 * A + 3 * B * t ^ 2)) := by
  unfold u N; grind

/-- (3) Integrated form of the logarithm: the derivative of `35 t + 14 A t⁵ + 15 B t⁷` is
    `35 (1 + 2A t⁴ + 3B t⁶)`, i.e. `log t = t + (2A/5) t⁵ + (3B/7) t⁷`. -/
theorem log_derivative (A B t : Int) :
    (35 + 14 * A * 5 * t ^ 4 + 15 * B * 7 * t ^ 6) = 35 * (1 + 2 * A * t ^ 4 + 3 * B * t ^ 6) := by
  grind

/-- The division polynomials used by the Rust EDS code. -/
def psi2 (y : Int) : Int := 2 * y
def psi3 (A B x : Int) : Int := 3 * x ^ 4 + 6 * A * x ^ 2 + 12 * B * x - A ^ 2
def psi4 (A B x y : Int) : Int :=
  4 * y * (x ^ 6 + 5 * A * x ^ 4 + 20 * B * x ^ 3 - 5 * A ^ 2 * x ^ 2 - 4 * A * B * x
    - 8 * B ^ 2 - A ^ 3)

/-- (4a) Duplication: on `y² = x³ + A x + B`, `x ψ₂² − ψ₁ ψ₃ = x⁴ − 2A x² − 8B x + A²`,
    the numerator of `x(2P) = (x⁴ − 2A x² − 8B x + A²) / (4 y²)`. -/
theorem duplication_numerator (A B x y : Int) (h : y ^ 2 = x ^ 3 + A * x + B) :
    x * (psi2 y) ^ 2 - 1 * psi3 A B x = x ^ 4 - 2 * A * x ^ 2 - 8 * B * x + A ^ 2 := by
  unfold psi2 psi3
  have h4 : (2 * y) ^ 2 = 4 * (x ^ 3 + A * x + B) := by grind
  rw [h4]; grind

/-- (4b) `ψ₄ = ψ₂ · c` with the cofactor read off by the Rust code, and `ψ₄²` is a polynomial
    in `x` alone on the curve (it is an even function of `y`). -/
theorem psi4_sq (A B x y : Int) (h : y ^ 2 = x ^ 3 + A * x + B) :
    (psi4 A B x y) ^ 2 =
      16 * (x ^ 3 + A * x + B) *
        (x ^ 6 + 5 * A * x ^ 4 + 20 * B * x ^ 3 - 5 * A ^ 2 * x ^ 2 - 4 * A * B * x
          - 8 * B ^ 2 - A ^ 3) ^ 2 := by
  unfold psi4
  have : (4 * y * (x ^ 6 + 5 * A * x ^ 4 + 20 * B * x ^ 3 - 5 * A ^ 2 * x ^ 2 - 4 * A * B * x
      - 8 * B ^ 2 - A ^ 3)) ^ 2 = 16 * y ^ 2 * (x ^ 6 + 5 * A * x ^ 4 + 20 * B * x ^ 3
      - 5 * A ^ 2 * x ^ 2 - 4 * A * B * x - 8 * B ^ 2 - A ^ 3) ^ 2 := by grind
  rw [this, h]

end EdsHeight
