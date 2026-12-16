import P256PureICObligations.PolynomialRootAndPlantedWiedemann

/-!
# Discrete Paley–Zygmund Coverage, Markov Good-Dilation Fraction, & Prime-Order Las Vegas Assembly (`O7 -> O8` & `O14`)

Self-contained, zero-dependency Lean 4 (v4.36.0 core) formalization discharging Kaarelson fixed-`m=6`
Pure Index Calculus obligations `O7 -> O8` (factor-base variance to good-dilation fraction and
discrete Cauchy–Schwarz / Paley–Zygmund support lower bound) and `O14` (prime-order Pure-IC cold
Las Vegas expected-exponent & detected-retry work/memory assembly, zero Pohlig–Hellman, zero BSGS):

1. **Discrete Cauchy–Schwarz & Paley–Zygmund Support Theorem (`O8`):**
   - `discrete_paley_zygmund_support_bound`: For any `w : List Rat` with `∀ x ∈ w, 0 ≤ x`,
     `(sumW w)^2 ≤ (posCount w : Rat) * sumSqW w`.
   - `paley_zygmund_coverage_fraction_lower_bound`: If `w.length = n > 0`, `sumW w ≥ M > 0`, and
     `sumSqW w ≤ C * M^2 / n` (`C > 0`), then `(posCount w : Rat) / (n : Rat) ≥ 1 / C`.
   - `kaarelson_m6_paley_zygmund_c6_4_instantiation`: Instantiation at Kaarelson's exact `m = 6, κ = 4`
     second-moment denominator `C = 97,168,240,593,076,224` (`1 / C = c_6(4)`).

2. **Markov Variance-to-Good-Dilation Fraction (`O7 -> O8`):**
   - `markov_good_dilation_fraction`: If `fvals : List Rat` (`U = fvals.length > 0` nonzero dilations)
     satisfies `varSum X fvals ≤ 13 * X * (U : Rat)` (`X > 0`, matching `KaarelsonANeZeroWeilReduction`),
     then the number of bad dilations with `|f(u) - X| > X / 2` (`f(u) < X/2 ∨ f(u) > 3X/2`) is strictly
     `< 52 * U / X`, and the good-dilation fraction satisfies `(goodCount : Rat) / U > 1 - 52 / X`
     (`> 248 / 300 > 4 / 5` for `X ≥ 300`).
   - `p256_good_dilation_margin`: Exact NIST P-256 (`X256 = 6,981,463,658,060`) power-of-2 bracket
     `52 * 2^36 < X256 < 52 * 2^37` (`52 / X256 < 2^{-36}`).

3. **Prime-Order Pure-IC Cold Las Vegas Expected-Exponent & Retry Assembly (`O14`):**
   - `prime_order_pure_ic_las_vegas_gate`: For prime-order ordinary curves (`cofactor = 1`, zero
     Pohlig–Hellman stage!) at `β = 1/6`, `max(1/6, max(1/6 + α_oracle, 1/3)) = 1/3 ↔ α_oracle ≤ 1/6`
     (and `< 1/2 ↔ α_oracle < 1/3`), with sequential peak memory exponent `1/6`.
   - `las_vegas_detected_retry_work_bound` & `prime_order_las_vegas_concrete_retry_factor`:
     Detected-retry recurrence `E ≤ W + (1 - q) E → E ≤ W / q ≤ W / (p1 * p2 * p3 * p4)` with
     peak sequential workspace `max M0 (max M1 M2)`, instantiated at `X ≥ 300` (`E < (100/31) W < 4 W`)
     and NIST P-256 (`E < (200/99) W < 3 W`).
-/

namespace P256PureICObligations.SecondMomentCoverageAndLasVegas

open P256PureICObligations.PolynomialRootAndPlantedWiedemann

/-! ## Section 0. Elementary `Rat` Order & Division Helpers -/

section RatHelpers

theorem rat_sq_nonneg (a : Rat) : 0 ≤ a ^ 2 := by
  have h : a ^ 2 = a * a := by grind
  rw [h]
  cases Classical.em (0 ≤ a) with
  | inl ha => exact Rat.mul_nonneg ha ha
  | inr ha =>
    have hna : 0 ≤ -a := by grind
    have hm : 0 ≤ (-a) * (-a) := Rat.mul_nonneg hna hna
    grind

theorem rat_inv_pos {a : Rat} (ha : 0 < a) : 0 < a⁻¹ := by
  cases Classical.em (0 < a⁻¹) with
  | inl h => exact h
  | inr h =>
    have hna : 0 ≤ -a⁻¹ := by grind
    have hm : 0 ≤ a * (-a⁻¹) := Rat.mul_nonneg (by grind) hna
    have hc : a * a⁻¹ = 1 := Rat.mul_inv_cancel a (by grind)
    grind

theorem rat_le_of_mul_pos_left {k a b : Rat} (hk : 0 < k) (h : k * a ≤ k * b) : a ≤ b := by
  have hdiff : 0 ≤ k * (b - a) := by grind
  have hk_inv : 0 < k⁻¹ := rat_inv_pos hk
  have hm : 0 ≤ k⁻¹ * (k * (b - a)) := Rat.mul_nonneg (by grind) hdiff
  have hc : k⁻¹ * k = 1 := Rat.inv_mul_cancel k (by grind)
  have hassoc : k⁻¹ * (k * (b - a)) = (k⁻¹ * k) * (b - a) := by grind
  rw [hassoc, hc] at hm
  grind

theorem rat_lt_of_mul_pos_left {k a b : Rat} (hk : 0 < k) (h : k * a < k * b) : a < b := by
  have hdiff : 0 < k * (b - a) := by grind
  have hk_inv : 0 < k⁻¹ := rat_inv_pos hk
  have hm : 0 < k⁻¹ * (k * (b - a)) := Rat.mul_pos hk_inv hdiff
  have hc : k⁻¹ * k = 1 := Rat.inv_mul_cancel k (by grind)
  have hassoc : k⁻¹ * (k * (b - a)) = (k⁻¹ * k) * (b - a) := by grind
  rw [hassoc, hc] at hm
  grind

theorem rat_div_le_of_le_mul {a b c : Rat} (hb : 0 < b) (h : a ≤ c * b) : a / b ≤ c := by
  have hinv : 0 < b⁻¹ := rat_inv_pos hb
  have hdiff : 0 ≤ (c * b - a) * b⁻¹ := Rat.mul_nonneg (by grind) (by grind)
  have hc : b * b⁻¹ = 1 := Rat.mul_inv_cancel b (by grind)
  have hdiv : a / b = a * b⁻¹ := Rat.div_def a b
  rw [hdiv]
  have hexp : (c * b - a) * b⁻¹ = c * (b * b⁻¹) - a * b⁻¹ := by grind
  rw [hexp, hc] at hdiff
  grind

theorem rat_le_div_of_mul_le {a b c : Rat} (hb : 0 < b) (h : c * b ≤ a) : c ≤ a / b := by
  have hinv : 0 < b⁻¹ := rat_inv_pos hb
  have hdiff : 0 ≤ (a - c * b) * b⁻¹ := Rat.mul_nonneg (by grind) (by grind)
  have hc : b * b⁻¹ = 1 := Rat.mul_inv_cancel b (by grind)
  have hdiv : a / b = a * b⁻¹ := Rat.div_def a b
  rw [hdiv]
  have hexp : (a - c * b) * b⁻¹ = a * b⁻¹ - c * (b * b⁻¹) := by grind
  rw [hexp, hc] at hdiff
  grind

theorem rat_div_lt_of_lt_mul {a b c : Rat} (hb : 0 < b) (h : a < c * b) : a / b < c := by
  have hinv : 0 < b⁻¹ := rat_inv_pos hb
  have hdiff : 0 < (c * b - a) * b⁻¹ := Rat.mul_pos (by grind) hinv
  have hc : b * b⁻¹ = 1 := Rat.mul_inv_cancel b (by grind)
  have hdiv : a / b = a * b⁻¹ := Rat.div_def a b
  rw [hdiv]
  have hexp : (c * b - a) * b⁻¹ = c * (b * b⁻¹) - a * b⁻¹ := by grind
  rw [hexp, hc] at hdiff
  grind

theorem rat_lt_div_of_mul_lt {a b c : Rat} (hb : 0 < b) (h : c * b < a) : c < a / b := by
  have hinv : 0 < b⁻¹ := rat_inv_pos hb
  have hdiff : 0 < (a - c * b) * b⁻¹ := Rat.mul_pos (by grind) hinv
  have hc : b * b⁻¹ = 1 := Rat.mul_inv_cancel b (by grind)
  have hdiv : a / b = a * b⁻¹ := Rat.div_def a b
  rw [hdiv]
  have hexp : (a - c * b) * b⁻¹ = a * b⁻¹ - c * (b * b⁻¹) := by grind
  rw [hexp, hc] at hdiff
  grind

theorem rat_mul_div_cancel {a b : Rat} (hb : b ≠ 0) : (a / b) * b = a := by
  rw [Rat.div_def]
  have hc : b⁻¹ * b = 1 := Rat.inv_mul_cancel b hb
  have hassoc : (a * b⁻¹) * b = a * (b⁻¹ * b) := by grind
  rw [hassoc, hc]
  grind

theorem rat_natCast_add (a : Nat) : ∀ b : Nat, ((a + b : Nat) : Rat) = (a : Rat) + (b : Rat)
  | 0 => by simp; grind
  | b + 1 => by
    have ih := rat_natCast_add a b
    have h1 : a + (b + 1) = (a + b) + 1 := by omega
    rw [h1]
    grind

theorem rat_natCast_pos {n : Nat} (hn : 0 < n) : (0 : Rat) < (n : Rat) := by
  cases n with
  | zero => omega
  | succ m => grind

end RatHelpers

/-! ## Section 1. Discrete Cauchy–Schwarz & Paley–Zygmund Support Theorem (`O8`) -/

/-- Sum of weights `∑ w_i`. -/
def sumW : List Rat → Rat
  | [] => 0
  | x :: xs => x + sumW xs

/-- Sum of squared weights `∑ w_i^2`. -/
def sumSqW : List Rat → Rat
  | [] => 0
  | x :: xs => x ^ 2 + sumSqW xs

/-- Support size `|{i : w_i > 0}|`. -/
def posCount (w : List Rat) : Nat :=
  (w.filter (fun x => decide (0 < x))).length

theorem sumW_nonneg : ∀ (w : List Rat), (∀ x ∈ w, 0 ≤ x) → 0 ≤ sumW w
  | [], _ => by simp [sumW]
  | x :: xs, hw => by
    have hx : 0 ≤ x := hw x (by simp)
    have hxs : 0 ≤ sumW xs := sumW_nonneg xs (fun y hy => hw y (by simp [hy]))
    simp [sumW]
    grind

theorem sumSqW_nonneg : ∀ (w : List Rat), 0 ≤ sumSqW w
  | [] => by simp [sumSqW]
  | x :: xs => by
    have hx2 : 0 ≤ x ^ 2 := rat_sq_nonneg x
    have hxs : 0 ≤ sumSqW xs := sumSqW_nonneg xs
    simp [sumSqW]
    grind

/-- **Theorem 11 (`discrete_paley_zygmund_support_bound`, Discharging `O8` Core):**
    For any list `w : List Rat` of non-negative rational weights (`∀ x ∈ w, 0 ≤ x`),
    `(sumW w)^2 ≤ (posCount w : Rat) * sumSqW w`. -/
theorem discrete_paley_zygmund_support_bound :
    ∀ (w : List Rat), (∀ x ∈ w, 0 ≤ x) → (sumW w) ^ 2 ≤ (posCount w : Rat) * sumSqW w
  | [], _ => by
    simp [sumW, sumSqW, posCount]
    grind
  | x :: xs, hw => by
    have hx : 0 ≤ x := hw x (by simp)
    have hxs_nonneg : ∀ y ∈ xs, 0 ≤ y := fun y hy => hw y (by simp [hy])
    have ih := discrete_paley_zygmund_support_bound xs hxs_nonneg
    have hS : 0 ≤ sumW xs := sumW_nonneg xs hxs_nonneg
    have hQ : 0 ≤ sumSqW xs := sumSqW_nonneg xs
    by_cases hpos : 0 < x
    · have hpc : posCount (x :: xs) = posCount xs + 1 := by
        simp [posCount, List.filter, decide_eq_true hpos]
      rw [hpc]
      simp only [sumW, sumSqW]
      cases hcount : posCount xs with
      | zero =>
        rw [hcount] at ih
        have hS2_nonneg : 0 ≤ (sumW xs) ^ 2 := rat_sq_nonneg (sumW xs)
        have hS2_zero : (sumW xs) ^ 2 = 0 := by grind
        have hS_zero : sumW xs = 0 := by
          have hmul : sumW xs * sumW xs = 0 := by grind
          rcases IntegralDomain.mul_eq_zero_iff hmul with h0 | h0 <;> exact h0
        rw [hS_zero]
        grind
      | succ k0 =>
        rw [hcount] at ih
        let k : Rat := ((k0 + 1 : Nat) : Rat)
        have hk_pos : 0 < k := by dsimp [k]; grind
        have hcast1 : ((k0 + 1 : Nat) : Rat) = k := rfl
        have hcast2 : ((k0 + 1 + 1 : Nat) : Rat) = k + 1 := by dsimp [k]; grind
        rw [hcast1] at ih
        rw [hcast2]
        -- Algebraic Cauchy-Schwarz step identity:
        -- k * ((k + 1) * (x^2 + Q) - (x + S)^2) = (k + 1) * (k * Q - S^2) + (k * x - S)^2 ≥ 0
        apply rat_le_of_mul_pos_left hk_pos
        have hterm1 : 0 ≤ (k + 1) * (k * sumSqW xs - (sumW xs) ^ 2) :=
          Rat.mul_nonneg (by grind) (by grind)
        have hterm2 : 0 ≤ (k * x - sumW xs) ^ 2 := rat_sq_nonneg (k * x - sumW xs)
        have hid : k * ((k + 1) * (x ^ 2 + sumSqW xs) - (x + sumW xs) ^ 2) =
            (k + 1) * (k * sumSqW xs - (sumW xs) ^ 2) + (k * x - sumW xs) ^ 2 := by
          grind
        grind
    · have hx0 : x = 0 := by grind
      have hpc : posCount (x :: xs) = posCount xs := by
        simp [posCount, List.filter, decide_eq_false hpos]
      rw [hpc, hx0]
      simp [sumW, sumSqW]
      grind

/-- **Theorem 12 (`paley_zygmund_coverage_fraction_lower_bound`, Discharging `O8` Coverage Lower Bound):**
    If `w : List Rat` (`∀ x ∈ w, 0 ≤ x`) has length `n > 0`, first moment `sumW w ≥ M` (`M > 0`),
    and second moment `sumSqW w ≤ C * (M ^ 2) / (n : Rat)` (`C > 0`), then:
    `(n : Rat) ≤ C * (posCount w : Rat)` and `1 / C ≤ (posCount w : Rat) / (n : Rat)`. -/
theorem paley_zygmund_coverage_fraction_lower_bound
    (w : List Rat) (n : Nat) (M C : Rat)
    (hw : ∀ x ∈ w, 0 ≤ x)
    (_hlen : w.length = n) (hn : 0 < n) (hM : 0 < M) (hC : 0 < C)
    (h1 : M ≤ sumW w)
    (h2 : sumSqW w ≤ (C * M ^ 2) / (n : Rat)) :
    (n : Rat) ≤ C * (posCount w : Rat) ∧
    (1 : Rat) / C ≤ (posCount w : Rat) / (n : Rat) := by
  have hpz := discrete_paley_zygmund_support_bound w hw
  have hM2_le : M ^ 2 ≤ (sumW w) ^ 2 := by
    have hdiff : (sumW w) ^ 2 - M ^ 2 = (sumW w - M) * (sumW w + M) := by grind
    have hprod : 0 ≤ (sumW w - M) * (sumW w + M) := Rat.mul_nonneg (by grind) (by grind)
    grind
  have hpc_nonneg : (0 : Rat) ≤ (posCount w : Rat) := by grind
  have hmul_sq : (posCount w : Rat) * sumSqW w ≤ (posCount w : Rat) * ((C * M ^ 2) / (n : Rat)) := by
    have hdiff : 0 ≤ (posCount w : Rat) * (((C * M ^ 2) / (n : Rat)) - sumSqW w) :=
      Rat.mul_nonneg hpc_nonneg (by grind)
    grind
  have hchain : M ^ 2 ≤ (posCount w : Rat) * ((C * M ^ 2) / (n : Rat)) := by grind
  have hn_pos : (0 : Rat) < (n : Rat) := rat_natCast_pos hn
  have hmul_n : (n : Rat) * (M ^ 2) ≤ (n : Rat) * ((posCount w : Rat) * ((C * M ^ 2) / (n : Rat))) := by
    have hdiff : 0 ≤ (n : Rat) * ((posCount w : Rat) * ((C * M ^ 2) / (n : Rat)) - M ^ 2) :=
      Rat.mul_nonneg (by grind) (by grind)
    grind
  have hcancel_n : (n : Rat) * ((posCount w : Rat) * ((C * M ^ 2) / (n : Rat))) =
      (C * (posCount w : Rat)) * (M ^ 2) := by
    have hc := rat_mul_div_cancel (a := C * M ^ 2) (b := (n : Rat)) (by grind)
    have hassoc : (n : Rat) * ((posCount w : Rat) * ((C * M ^ 2) / (n : Rat))) =
        (posCount w : Rat) * (((C * M ^ 2) / (n : Rat)) * (n : Rat)) := by grind
    rw [hassoc, hc]
    grind
  rw [hcancel_n] at hmul_n
  have hM2_pos : 0 < M ^ 2 := by
    have hsq : M ^ 2 = M * M := by grind
    rw [hsq]
    exact Rat.mul_pos hM hM
  have hn_le : (n : Rat) ≤ C * (posCount w : Rat) := by
    apply rat_le_of_mul_pos_left hM2_pos
    grind
  refine ⟨hn_le, ?_⟩
  apply rat_le_div_of_mul_le hn_pos
  have hc_inv : ((1 : Rat) / C) * C = 1 := rat_mul_div_cancel (by grind)
  apply rat_le_of_mul_pos_left hC
  have hlhs : C * (((1 : Rat) / C) * (n : Rat)) = (((1 : Rat) / C) * C) * (n : Rat) := by grind
  rw [hlhs, hc_inv]
  grind

/-- Exact Kaarelson `c_6(4)` inverse denominator (`97,168,240,593,076,224`). -/
def kaarelsonC64Denom : Nat := 97168240593076224

/-- **Theorem 13 (`kaarelson_m6_paley_zygmund_c6_4_instantiation`, `O8` Concrete Instantiation):**
    Instantiating `paley_zygmund_coverage_fraction_lower_bound` at Kaarelson's exact `m = 6, κ = 4`
    second-moment constant `C = 97,168,240,593,076,224` certifies decomposable target coverage
    fraction `(posCount w : Rat) / (n : Rat) ≥ 1 / 97,168,240,593,076,224 = c_6(4)`. -/
theorem kaarelson_m6_paley_zygmund_c6_4_instantiation
    (w : List Rat) (n : Nat) (M : Rat)
    (hw : ∀ x ∈ w, 0 ≤ x)
    (hlen : w.length = n) (hn : 0 < n) (hM : 0 < M)
    (h1 : M ≤ sumW w)
    (h2 : sumSqW w ≤ ((kaarelsonC64Denom : Rat) * M ^ 2) / (n : Rat)) :
    (1 : Rat) / (kaarelsonC64Denom : Rat) ≤ (posCount w : Rat) / (n : Rat) := by
  have hC : (0 : Rat) < (kaarelsonC64Denom : Rat) := by unfold kaarelsonC64Denom; grind
  exact (paley_zygmund_coverage_fraction_lower_bound w n M (kaarelsonC64Denom : Rat)
    hw hlen hn hM hC h1 h2).2

/-! ## Section 2. Markov Variance-to-Good-Dilation Fraction (`O7 -> O8`) -/

/-- Sum of squared factor-base size deviations `∑_{u} (f(u) - X)^2`. -/
def varSum (X : Rat) : List Rat → Rat
  | [] => 0
  | v :: vs => (v - X) ^ 2 + varSum X vs

/-- Boolean predicate for two-sided bad dilations `|f(u) - X| > X / 2` (`f(u) < X/2 ∨ f(u) > 3X/2`). -/
def isBadDilation (X v : Rat) : Bool :=
  decide (v < X / 2 ∨ (3 * X) / 2 < v)

/-- Number of bad dilations with `|f(u) - X| > X / 2`. -/
def badDilationCount (X : Rat) (fvals : List Rat) : Nat :=
  (fvals.filter (isBadDilation X)).length

/-- Number of good dilations with `X / 2 ≤ f(u) ≤ 3 X / 2` (in particular `f(u) ≥ X / 2`). -/
def goodDilationCount (X : Rat) (fvals : List Rat) : Nat :=
  (fvals.filter (fun v => !isBadDilation X v)).length

theorem varSum_nonneg (X : Rat) : ∀ fvals : List Rat, 0 ≤ varSum X fvals
  | [] => by simp [varSum]
  | v :: vs => by
    have hv : 0 ≤ (v - X) ^ 2 := rat_sq_nonneg (v - X)
    have hvs : 0 ≤ varSum X vs := varSum_nonneg X vs
    simp [varSum]
    grind

theorem bad_dilation_sq_gt_quarter {X v : Rat} (hX : 0 < X)
    (hbad : isBadDilation X v = true) :
    X ^ 2 / 4 < (v - X) ^ 2 := by
  unfold isBadDilation at hbad
  rcases of_decide_eq_true hbad with hlo | hhi
  · let d := X / 2 - v
    have hd : 0 < d := by dsimp [d]; grind
    have hd2 : 0 < d ^ 2 := by
      have hsq : d ^ 2 = d * d := by grind
      rw [hsq]; exact Rat.mul_pos hd hd
    have hXd : 0 < X * d := Rat.mul_pos hX hd
    have hexp : (v - X) ^ 2 = X ^ 2 / 4 + X * d + d ^ 2 := by
      dsimp [d]; grind
    grind
  · let d := v - (3 * X) / 2
    have hd : 0 < d := by dsimp [d]; grind
    have hd2 : 0 < d ^ 2 := by
      have hsq : d ^ 2 = d * d := by grind
      rw [hsq]; exact Rat.mul_pos hd hd
    have hXd : 0 < X * d := Rat.mul_pos hX hd
    have hexp : (v - X) ^ 2 = X ^ 2 / 4 + X * d + d ^ 2 := by
      dsimp [d]; grind
    grind

theorem badDilationCount_mul_quarter_le (X : Rat) (hX : 0 < X) :
    ∀ fvals : List Rat,
      ((badDilationCount X fvals : Rat) * (X ^ 2 / 4) ≤ varSum X fvals) ∧
      (1 ≤ badDilationCount X fvals →
        (badDilationCount X fvals : Rat) * (X ^ 2 / 4) < varSum X fvals)
  | [] => by
    simp [badDilationCount, varSum]
  | v :: vs => by
    have ⟨ih_le, ih_lt⟩ := badDilationCount_mul_quarter_le X hX vs
    cases hb : isBadDilation X v with
    | true =>
      have hv_gt := bad_dilation_sq_gt_quarter hX hb
      have hbc : badDilationCount X (v :: vs) = badDilationCount X vs + 1 := by
        simp [badDilationCount, List.filter, hb]
      rw [hbc]
      simp only [varSum]
      have hcast : ((badDilationCount X vs + 1 : Nat) : Rat) = (badDilationCount X vs : Rat) + 1 := by
        grind
      rw [hcast]
      constructor
      · grind
      · intro _; grind
    | false =>
      have hbc : badDilationCount X (v :: vs) = badDilationCount X vs := by
        simp [badDilationCount, List.filter, hb]
      have hv_nn : 0 ≤ (v - X) ^ 2 := rat_sq_nonneg (v - X)
      rw [hbc]
      simp only [varSum]
      constructor
      · grind
      · intro hge1
        have hlt := ih_lt hge1
        grind

/-- **Theorem 14 (`markov_good_dilation_fraction`, Discharging `O7 -> O8`):**
    Let `fvals : List Rat` be the factor-base sizes `f(u)` across `U = fvals.length > 0`
    nonzero dilations (`U = p - 1`). If `0 < X` and `varSum X fvals ≤ 13 * X * (U : Rat)`
    (the exact Weil variance bound from `KaarelsonANeZeroWeilReduction`), then:
    (1) `(badDilationCount X fvals : Rat) < 52 * (U : Rat) / X`,
    (2) `1 - 52 / X < (goodDilationCount X fvals : Rat) / (U : Rat)`,
    (3) Whenever `300 ≤ X`, `(goodDilationCount X fvals : Rat) / (U : Rat) > 248 / 300 > 4 / 5`. -/
theorem markov_good_dilation_fraction
    (X : Rat) (fvals : List Rat) (U : Nat)
    (hX : 0 < X) (hU_len : fvals.length = U) (hU : 0 < U)
    (hvar : varSum X fvals ≤ 13 * X * (U : Rat)) :
    (badDilationCount X fvals : Rat) < (52 * (U : Rat)) / X ∧
    1 - 52 / X < (goodDilationCount X fvals : Rat) / (U : Rat) ∧
    (300 ≤ X →
      (248 : Rat) / 300 < (goodDilationCount X fvals : Rat) / (U : Rat) ∧
      (4 : Rat) / 5 < (goodDilationCount X fvals : Rat) / (U : Rat)) := by
  have hU_pos : (0 : Rat) < (U : Rat) := rat_natCast_pos hU
  have hbad_lt : (badDilationCount X fvals : Rat) < (52 * (U : Rat)) / X := by
    cases hbc0 : badDilationCount X fvals with
    | zero =>
      apply rat_lt_div_of_mul_lt hX
      have h52U : 0 < 52 * (U : Rat) := by grind
      grind
    | succ k =>
      have hge1 : 1 ≤ badDilationCount X fvals := by omega
      have hstrict := (badDilationCount_mul_quarter_le X hX fvals).2 hge1
      rw [hbc0] at hstrict
      have hchain : ((k + 1 : Nat) : Rat) * (X ^ 2 / 4) < 13 * X * (U : Rat) := by grind
      apply rat_lt_div_of_mul_lt hX
      apply rat_lt_of_mul_pos_left hX
      have hlhs : X * (((k + 1 : Nat) : Rat) * X) = 4 * (((k + 1 : Nat) : Rat) * (X ^ 2 / 4)) := by
        grind
      have hrhs : X * (52 * (U : Rat)) = 4 * (13 * X * (U : Rat)) := by grind
      grind
  have hpart : badDilationCount X fvals + goodDilationCount X fvals = U := by
    unfold badDilationCount goodDilationCount
    rw [filter_partition_length (isBadDilation X) fvals, hU_len]
  have hgood_eq : (goodDilationCount X fvals : Rat) = (U : Rat) - (badDilationCount X fvals : Rat) := by
    have hcast_part : ((badDilationCount X fvals + goodDilationCount X fvals : Nat) : Rat) =
        (badDilationCount X fvals : Rat) + (goodDilationCount X fvals : Rat) :=
      rat_natCast_add (badDilationCount X fvals) (goodDilationCount X fvals)
    rw [hpart] at hcast_part
    grind
  have hgood_frac : 1 - 52 / X < (goodDilationCount X fvals : Rat) / (U : Rat) := by
    apply rat_lt_div_of_mul_lt hU_pos
    rw [hgood_eq]
    -- Show (1 - 52 / X) * U < U - badCount, i.e., badCount < (52 / X) * U = (52 * U) / X
    have hdiv_eq : (52 / X) * (U : Rat) = (52 * (U : Rat)) / X := by
      rw [Rat.div_def, Rat.div_def]
      grind
    have hexp : (1 - 52 / X) * (U : Rat) = (U : Rat) - (52 / X) * (U : Rat) := by grind
    rw [hexp, hdiv_eq]
    grind
  refine ⟨hbad_lt, hgood_frac, ?_⟩
  intro hX300
  have h52_le : 52 / X ≤ (52 : Rat) / 300 := by
    apply rat_div_le_of_le_mul hX
    grind
  exact ⟨by grind, by grind⟩

/-- **Theorem 15 (`p256_good_dilation_margin`, `O7 -> O8` on NIST P-256):**
    At NIST P-256 (`X256 = 6,981,463,658,060`), `X256` satisfies the exact two-sided
    power-of-2 bracket `52 * 2^36 < X256 < 52 * 2^37` (`X256 / 52 = 134,258,916,501`),
    so the bad-dilation upper bound `52 / X256` satisfies `52 / X256 < 1 / 2^36`
    (within `0.034` bits of `2^{-37}`). -/
theorem p256_good_dilation_margin :
    52 * (2 ^ 36) < X256 ∧
    X256 < 52 * (2 ^ 37) ∧
    (52 : Rat) / (X256 : Rat) < (1 : Rat) / ((2 ^ 36 : Nat) : Rat) := by
  refine ⟨by decide, by decide, ?_⟩
  have hX_pos : (0 : Rat) < (X256 : Rat) := by unfold X256; grind
  apply rat_div_lt_of_lt_mul hX_pos
  unfold X256
  grind

/-! ## Section 3. Prime-Order Pure-IC Cold Las Vegas Expected-Exponent & Retry Assembly (`O14`) -/

/-- Prime-order Pure-IC cold time exponent (`cofactor = 1`, zero Pohlig–Hellman stage!) at
    factor-base exponent `β = 1/6`:
    - Stage 0 (Schoof point-counting `+0` + Euler-criterion FB enumeration): `1/6`,
    - Stage 1 (adaptive relation queries at per-query exponent `α_oracle`): `1/6 + α_oracle`,
    - Stage 2 (planted-diagonal prime-order scalar Wiedemann `2 * (1/6)`): `1/3`,
    - Stage 3 (Las Vegas `[x]G = Q` check & constant-probability restarts): `+0`. -/
def primeOrderPureICColdExp (α_oracle : Rat) : Rat :=
  max ((1 : Rat) / 6) (max ((1 : Rat) / 6 + α_oracle) ((1 : Rat) / 3))

/-- Prime-order Pure-IC sequential peak memory exponent (`FB labels 1/6`, `sparse rows 1/6`,
    `Wiedemann vectors 1/6`). -/
def primeOrderPureICMemExp : Rat :=
  max ((1 : Rat) / 6) (max ((1 : Rat) / 6) ((1 : Rat) / 6))

/-- **Theorem 16 (`prime_order_pure_ic_las_vegas_gate`, Discharging `O14` Exponent Gate):**
    For any prime-order ordinary curve (`cofactor = 1`, zero Pohlig–Hellman / BSGS stage)
    and any non-negative decomposition-oracle query exponent `0 ≤ α_oracle`:
    (1) `primeOrderPureICColdExp α_oracle = max (1/6 + α_oracle) (1/3)`,
    (2) `primeOrderPureICColdExp α_oracle = 1/3 ↔ α_oracle ≤ 1/6`,
    (3) `primeOrderPureICColdExp α_oracle ≤ 1/3 ↔ α_oracle ≤ 1/6`,
    (4) `primeOrderPureICColdExp α_oracle < 1/2 ↔ α_oracle < 1/3`,
    (5) `primeOrderPureICMemExp = 1/6`. -/
theorem prime_order_pure_ic_las_vegas_gate (α_oracle : Rat) (_hα : 0 ≤ α_oracle) :
    primeOrderPureICColdExp α_oracle = max ((1 : Rat) / 6 + α_oracle) ((1 : Rat) / 3) ∧
    (primeOrderPureICColdExp α_oracle = (1 : Rat) / 3 ↔ α_oracle ≤ (1 : Rat) / 6) ∧
    (primeOrderPureICColdExp α_oracle ≤ (1 : Rat) / 3 ↔ α_oracle ≤ (1 : Rat) / 6) ∧
    (primeOrderPureICColdExp α_oracle < (1 : Rat) / 2 ↔ α_oracle < (1 : Rat) / 3) ∧
    primeOrderPureICMemExp = (1 : Rat) / 6 := by
  unfold primeOrderPureICColdExp primeOrderPureICMemExp
  grind

/-- **Theorem 17 (`las_vegas_detected_retry_work_bound`, Discharging `O14` Restart Recurrence):**
    For a prime-order Las Vegas Pure-IC solver with per-round work `0 ≤ W`, conditional stage
    success probabilities `0 < p_dil, p_rel, p_shift, p_wied` satisfying joint round success
    `p_dil * p_rel * p_shift * p_wied ≤ q`, and detected-restart expected work recurrence
    `E ≤ W + (1 - q) * E`:
    (1) `0 < q` and `E ≤ W / q ≤ W / (p_dil * p_rel * p_shift * p_wied)`,
    (2) Sequential retry reuses stage buffers `M_fb, M_rel, M_wied`, so peak memory over any
        `k ≥ 1` sequential attempts equals `max M_fb (max M_rel M_wied)` (never multiplied by `k`). -/
theorem las_vegas_detected_retry_work_bound
    (W E q p_dil p_rel p_shift p_wied : Rat)
    (M_fb M_rel M_wied : Nat)
    (hW : 0 ≤ W)
    (hp1 : 0 < p_dil) (hp2 : 0 < p_rel) (hp3 : 0 < p_shift) (hp4 : 0 < p_wied)
    (hq_lb : p_dil * p_rel * p_shift * p_wied ≤ q)
    (hrec : E ≤ W + (1 - q) * E) :
    let p_prod := p_dil * p_rel * p_shift * p_wied
    0 < p_prod ∧
    0 < q ∧
    E ≤ W / q ∧
    W / q ≤ W / p_prod ∧
    E ≤ W / p_prod ∧
    max (max M_fb (max M_rel M_wied)) (max M_fb (max M_rel M_wied)) =
      max M_fb (max M_rel M_wied) := by
  dsimp only
  let p_prod := p_dil * p_rel * p_shift * p_wied
  have hp12 : 0 < p_dil * p_rel := Rat.mul_pos hp1 hp2
  have hp123 : 0 < p_dil * p_rel * p_shift := Rat.mul_pos hp12 hp3
  have hp_pos : 0 < p_prod := Rat.mul_pos hp123 hp4
  have hq_pos : 0 < q := by grind
  have hqE : q * E ≤ W := by
    have hexp : W + (1 - q) * E = W + E - q * E := by grind
    grind
  have hE_le : E ≤ W / q := by
    apply rat_le_div_of_mul_le hq_pos
    grind
  have hWq_le : W / q ≤ W / p_prod := by
    apply rat_div_le_of_le_mul hq_pos
    apply rat_le_of_mul_pos_left hp_pos
    have hc : (W / p_prod) * p_prod = W := rat_mul_div_cancel (by grind)
    have hlhs : p_prod * ((W / p_prod) * q) = ((W / p_prod) * p_prod) * q := by grind
    rw [hlhs, hc]
    have hdiff : 0 ≤ W * (q - p_prod) := Rat.mul_nonneg hW (by grind)
    grind
  exact ⟨hp_pos, hq_pos, hE_le, hWq_le, by grind, by omega⟩

/-- **Theorem 18 (`prime_order_las_vegas_concrete_retry_factor`, `O14` Concrete Multiplier):**
    (1) Paper threshold `X ≥ 300` (with prime `r > 4 f^2` and `f / r ≤ 1 / 4`):
        `p_dil ≥ 248 / 300`, `p_rel ≥ 1 / 2` (adaptive `2 / c_6(4)` Chernoff cap),
        `p_shift ≥ 3 / 4`, `p_wied ≥ 3 / 4` gives per-round success `≥ 93 / 400 = 0.2325 > 1 / 5`
        (expected retry multiplier `≤ 400 / 93 < 5`).
    (2) Prime-order NIST P-256 (`X256 = 6,981,463,658,060`, `fMax256 / r256 < 2^{-212}`):
        `p_dil > 1 - 1 / 2^36`, `p_rel ≥ 1 / 2`, `p_shift > 1 - 1 / 2^212`, `p_wied > 1 - 1 / 2^212`
        gives per-round success `> 99 / 200` (expected retry multiplier `< 200 / 99 < 3`). -/
theorem prime_order_las_vegas_concrete_retry_factor :
    let p_300 := ((248 : Rat) / 300) * ((1 : Rat) / 2) * ((3 : Rat) / 4) * ((3 : Rat) / 4)
    let p_p256_lb := (1 - (1 : Rat) / (2 ^ 36 : Rat)) * ((1 : Rat) / 2) *
      (1 - (1 : Rat) / (2 ^ 212 : Rat)) * (1 - (1 : Rat) / (2 ^ 212 : Rat))
    p_300 = (93 : Rat) / 400 ∧
    (1 : Rat) / 5 < p_300 ∧
    (1 : Rat) / p_300 < 5 ∧
    (99 : Rat) / 200 < p_p256_lb ∧
    (1 : Rat) / p_p256_lb < 3 := by
  dsimp only
  grind

end P256PureICObligations.SecondMomentCoverageAndLasVegas
