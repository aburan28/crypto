/-
  MartingaleChain.lean - route 2's lemma chain, Lean-ready skeleton:
  from per-scale approximate injectivity to the anti-concentration form
  (star) of hNC (HNC_ROADMAP section 3, route 2; session-plan item 3).

  The decomposition of the campaign's single remaining objective:

    hNC (star) = hScale (the per-scale dyadic step bound - OPEN, the
                 analytic core; empirically verified, batch 21)
               + hAzuma (Azuma-Hoeffding + the union bound over 2^l
                 patterns - standard concentration machinery)
               + the assembly arithmetic (PROVED here).

  The chain: with dyadically decaying per-scale steps c_j <= A / 2^j
  (A = 2^(d-l) the mean), the squared-step budget V = sum c_j^2 is
  bounded by (4/3) A^2 independently of the number of scales
  (dyadic_step_sum); Azuma + the union bound give
  N <= A + sqrt(2 V ln(2 2^l)) (hAzuma); and the assembly (star_excess)
  gives N <= A * (1 + K sqrt(l)) with K = sqrt((16/3) ln 2) - the
  anti-concentration form (star): excess O(sqrt l) = O(sqrt b), which
  suffices for door-1 closure (O(sqrt b) <= b/4 at b >= 16,
  Door4Chain.door1_closed).

  Proved here: `dyadic_step_sum`, `star_excess`. The hypotheses are
  theorem parameters (no sorryAx; audit: standard three).
-/

import Mathlib

open Finset Real

namespace MartingaleChain

/-! ## 1. The geometric bound on the squared steps -/

/-- **Dyadic step budget.** The sum of squared steps with dyadically
decaying bounds `a / 2^j` is at most `(4/3) * a^2`, independently of
the number of scales. Proof: the strengthened telescoping form
`S_n + (1/3) a^2 / 4^n <= (4/3) a^2` is preserved by the induction
(the new step a^2/4^(n+1) plus its own tail budget (1/3)a^2/4^(n+1) is
exactly (4/3)a^2/4^(n+1) = (1/3)a^2/4^n, the previous tail). -/
theorem dyadic_step_sum (n : ℕ) (a : ℝ) :
    (∑ j ∈ range n, (a / 2 ^ j) ^ 2) ≤ (4 / 3) * a ^ 2 := by
  have key : ∀ m : ℕ, (∑ j ∈ range m, (a / 2 ^ j) ^ 2)
      + (4 / 3) * a ^ 2 / 4 ^ m ≤ (4 / 3) * a ^ 2 := by
    intro m
    induction m with
    | zero =>
      simp
    | succ m ih =>
      rw [Finset.sum_range_succ]
      -- the step identity: (a / 2^m)^2 = a^2 / 4^m
      have h2m : ((2:ℝ) ^ m) ^ 2 = 4 ^ m := by
        have h1 : ((2:ℝ) ^ m) ^ 2 = 2 ^ m * 2 ^ m := pow_two _
        have h2 : (2:ℝ) ^ m * 2 ^ m = 2 ^ (m + m) := (pow_add 2 m m).symm
        have h3 : m + m = 2 * m := by omega
        have h4 : (2:ℝ) ^ (2 * m) = (2 ^ 2) ^ m := pow_mul 2 2 m
        have h5 : (2:ℝ) ^ 2 = 4 := by norm_num
        rw [h1, h2, h3, h4, h5]
      have hstep : (a / 2 ^ m) ^ 2 = a ^ 2 / 4 ^ m := by
        rw [div_pow, h2m]
      rw [hstep]
      -- telescoping: a^2/4^m + (4/3)a^2/4^(m+1) = (4/3)a^2/4^m
      have htele : a ^ 2 / 4 ^ m + (4 / 3) * a ^ 2 / 4 ^ (m + 1)
          = (4 / 3) * a ^ 2 / 4 ^ m := by
        have h4 : (4:ℝ) ^ (m + 1) = 4 * 4 ^ m := by
          rw [pow_succ]; ring
        rw [h4]
        field_simp
        ring
      rw [add_assoc, htele]
      exact ih
  have hlim : 0 ≤ (4 / 3) * a ^ 2 / 4 ^ n := by
    positivity
  have hkey := key n
  nlinarith [hkey, hlim]

/-! ## 2. The assembly: from the two hypotheses to (star) -/

/-- Two to a natural power is at least one. -/
theorem two_pow_ge_one (n : ℕ) : (1:ℝ) ≤ (2:ℝ) ^ n := by
  induction n with
  | zero => norm_num
  | succ n ih =>
    rw [pow_succ]
    nlinarith [ih]

/-- **The (star) excess, assembled.** Given:
  * `hAzuma`: the count satisfies the Azuma + union-bound deviation
    `N ≤ A + sqrt (2 * V * ln (2 * 2^ℓ))` (`A = 2^(d−ℓ)` the mean,
    `V` the squared-step budget);
  * `hScale`: the dyadic per-scale bound `V ≤ (4/3) * A^2`
    (by `dyadic_step_sum`);
then `N ≤ A * (1 + K * sqrt ℓ)` with the explicit constant
`K = sqrt((16/3) ln 2)` — the anti-concentration form (star) of hNC. -/
theorem star_excess (d ℓ : ℕ) (N A V : ℝ)
    (hA : 0 < A) (hV : 0 ≤ V)
    (hAzuma : N ≤ A + Real.sqrt (2 * V * Real.log (2 * (2:ℝ) ^ ℓ)))
    (hScale : V ≤ (4 / 3) * A ^ 2)
    (hℓ : 1 ≤ ℓ) :
    N ≤ A * (1 + Real.sqrt (16 / 3 * Real.log 2) * Real.sqrt (ℓ : ℝ)) := by
  have hlogpos : (0:ℝ) < Real.log 2 :=
    Real.log_pos (by norm_num : (1:ℝ) < 2)
  -- 2^ℓ ≥ 1 (tiny induction)
  have h2ge1 : (1:ℝ) ≤ (2:ℝ) ^ ℓ := two_pow_ge_one ℓ
  have h2pos : (0:ℝ) < 2 * (2:ℝ) ^ ℓ := by positivity
  -- ln(2 * 2^ℓ) = (ℓ+1) * ln 2 ≤ 2ℓ * ln 2
  have hlogle : Real.log (2 * (2:ℝ) ^ ℓ) ≤ 2 * (ℓ:ℝ) * Real.log 2 := by
    have h1 : 2 * (2:ℝ) ^ ℓ = (2:ℝ) ^ (ℓ + 1) := by
      rw [pow_succ]; ring
    rw [h1, Real.log_pow (2:ℝ) (ℓ + 1)]
    push_cast
    have hℓr : (1:ℝ) ≤ (ℓ:ℝ) := by exact_mod_cast hℓ
    nlinarith [hlogpos, hℓr]
  -- L ≥ 0
  have h1lt : (1:ℝ) < 2 * (2:ℝ) ^ ℓ := by nlinarith [h2ge1]
  have hL : (0:ℝ) ≤ Real.log (2 * (2:ℝ) ^ ℓ) :=
    le_of_lt (Real.log_pos h1lt)
  -- V * L ≤ (4/3) A² * (2ℓ ln 2), then 2 V L ≤ (16/3) ln2 * ℓ * A²
  have hA2 : (0:ℝ) ≤ A ^ 2 := sq_nonneg A
  have hA23 : (0:ℝ) ≤ 4 / 3 * A ^ 2 := by positivity
  have hVL1 : V * Real.log (2 * (2:ℝ) ^ ℓ) 
      ≤ (4 / 3) * A ^ 2 * Real.log (2 * (2:ℝ) ^ ℓ) :=
    mul_le_mul_of_nonneg_right hScale hL
  have hVL2 : (4 / 3) * A ^ 2 * Real.log (2 * (2:ℝ) ^ ℓ) 
      ≤ (4 / 3) * A ^ 2 * (2 * (ℓ:ℝ) * Real.log 2) :=
    mul_le_mul_of_nonneg_left hlogle hA23
  have hVL := hVL1.trans hVL2
  have h2VL : 2 * V * Real.log (2 * (2:ℝ) ^ ℓ)
      ≤ 16 / 3 * Real.log 2 * (ℓ:ℝ) * A ^ 2 := by
    nlinarith [hVL, hA2, hlogpos]
  -- take the square root and factor out A
  have hsqrt := Real.sqrt_le_sqrt h2VL
  have hsplit : Real.sqrt (16 / 3 * Real.log 2 * (ℓ:ℝ) * A ^ 2)
      = Real.sqrt (16 / 3 * Real.log 2) * Real.sqrt (ℓ:ℝ) * A := by
    rw [Real.sqrt_mul (by positivity), Real.sqrt_mul (by positivity),
      Real.sqrt_sq (le_of_lt hA)]
  rw [hsplit] at hsqrt
  -- assemble: N ≤ A + sqrt(2VL) ≤ A + sqrtK * sqrt(ℓ) * A
  nlinarith [hAzuma, hsqrt, hA]

end MartingaleChain
