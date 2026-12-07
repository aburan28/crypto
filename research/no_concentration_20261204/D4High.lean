/-
  D4High.lean — the D4 high-bit fibre is small: the quadratic expands.

  D4 on the no-wrap cube is `z = 2^(b−2) + t² + t` (section 28).  A *high*
  pattern — the top `l` bits of `z` — is an interval of `z` of length
  `2^(b−l)`, hence a condition

      A ≤ t² + t < A + H,        H = 2^(b−l),

  on the quadratic.  Unlike the low bits (where a frozen block concentrates,
  section 35), the high bits are harmless: `t ↦ t² + t` is strictly
  increasing, so the fibre is an interval of `t`'s whose span `d` satisfies
  `d(d+1) < H`; there are at most `√H + 1` of them.

  Proved here:

    * `quad_strictMono` — `t ↦ t² + t` is strictly increasing on `ℕ`.
    * `d4_interval_fibre` — `#{ t < M : A ≤ t² + t < A + H } ≤ √H + 1`
      (for `H > 0`, any `A`, `M`).
    * `d4_interval_fibre_pow` — with `H = 2^(2k)`: at most `2^k + 1`.
    * Toys: `A = 0`, `H = 128`, `M = 16`: the fibre is `t = 0..10`, eleven
      points against the uniform `4` — 1.46 bits, sublinear in `l`.

  What this gives.  For the D4 no-wrap cube, a top-`l` class costs at most
  `√(2^(b−l)) + 1 = 2^((b−l)/2) + 1` points; against the uniform
  `2^(m−l)` this is `l/2` bits, so the D4 *high* patterns are inside the
  chain's budget for `l ≤ b/2` — the D4 danger is the low bits only.  What
  it does not do: the wrap case (where the class is not one interval), and
  the fact that the class may be split by the `z < p` bound.

  Audit: see d4_high_audit.log (standard axioms, no sorryAx).
-/

import Mathlib

open Classical

namespace D4High

/-- `t ↦ t² + t` is strictly increasing on `ℕ`. -/
theorem quad_strictMono {t₁ t₂ : ℕ} (h : t₁ < t₂) : t₁ * t₁ + t₁ < t₂ * t₂ + t₂ := by
  have h1 : t₁ * t₁ + t₁ < t₂ * t₂ + t₁ := by
    have hpos : 0 < t₂ := by omega
    have hstep : t₁ * t₂ < t₂ * t₂ := Nat.mul_lt_mul_of_pos_right h hpos
    have hle : t₁ * t₁ ≤ t₁ * t₂ := Nat.mul_le_mul_left t₁ (le_of_lt h)
    have hm : t₁ * t₁ < t₂ * t₂ := lt_of_le_of_lt hle hstep
    omega
  have h2 : t₂ * t₂ + t₁ < t₂ * t₂ + t₂ := by omega
  omega

/-- **The interval fibre.**  At most `√H + 1` values of `t` lie in any
interval `[A, A+H)` of `t² + t`. -/
theorem d4_interval_fibre {A H M : ℕ} (hH : 0 < H) :
    ((Finset.range M).filter (fun t => A ≤ t * t + t ∧ t * t + t < A + H)).card
      ≤ Nat.sqrt H + 1 := by
  classical
  set F := (Finset.range M).filter (fun t => A ≤ t * t + t ∧ t * t + t < A + H) with hF
  rcases Finset.eq_empty_or_nonempty F with hemp | hne
  · rw [hemp, Finset.card_empty]
    exact Nat.zero_le _
  · set tmin := F.min' hne with hmin
    set tmax := F.max' hne with hmax
    have hminmem : tmin ∈ F := Finset.min'_mem F hne
    have hmaxmem : tmax ∈ F := Finset.max'_mem F hne
    have hminprop : A ≤ tmin * tmin + tmin := (Finset.mem_filter.mp hminmem).2.1
    have hmaxprop : tmax * tmax + tmax < A + H := (Finset.mem_filter.mp hmaxmem).2.2
    have hsub : F ⊆ Finset.Icc tmin tmax := by
      intro t ht
      exact Finset.mem_Icc.mpr ⟨Finset.min'_le F t ht, Finset.le_max' F t ht⟩
    have hcard : F.card ≤ tmax + 1 - tmin := by
      have := Finset.card_le_card hsub
      rwa [Nat.card_Icc] at this
    have hle : tmin ≤ tmax := Finset.min'_le F tmax hmaxmem
    set d := tmax - tmin with hd
    have htm : tmax = tmin + d := by omega
    have hident : tmax * tmax + tmax
        = (tmin * tmin + tmin) + (d * d + d) + 2 * (tmin * d) := by
      rw [htm]
      ring
    have hsubval : tmax * tmax + tmax - (tmin * tmin + tmin) < H := by omega
    have hdle : d * d + d ≤ tmax * tmax + tmax - (tmin * tmin + tmin) := by
      rw [hident]
      omega
    have hdH : d * d + d < H := lt_of_le_of_lt hdle hsubval
    have hd2 : d * d < H := by omega
    have hdsqrt : d ≤ Nat.sqrt H := by
      rw [Nat.le_sqrt]
      exact le_of_lt hd2
    have hcount : F.card ≤ d + 1 := by
      have : tmax + 1 - tmin = d + 1 := by omega
      omega
    omega

/-- **The interval fibre at a power of two:** `H = 2^(2k)` gives `2^k + 1`. -/
theorem d4_interval_fibre_pow {A k M : ℕ} :
    ((Finset.range M).filter
        (fun t => A ≤ t * t + t ∧ t * t + t < A + 2 ^ (2 * k))).card
      ≤ 2 ^ k + 1 := by
  have hH : 0 < 2 ^ (2 * k) := Nat.two_pow_pos _
  have h := d4_interval_fibre (A := A) (H := 2 ^ (2 * k)) (M := M) hH
  have hsqrt : Nat.sqrt (2 ^ (2 * k)) = 2 ^ k := by
    rw [show 2 ^ (2 * k) = (2 ^ k) ^ 2 by ring]
    exact Nat.sqrt_eq' _
  rwa [hsqrt] at h

/-! ## Toys -/

/-- `A = 0`, `H = 128`, `M = 16`: the fibre is `t = 0..10`, eleven points. -/
theorem toy_count :
    ((Finset.range 16).filter (fun t => 0 ≤ t * t + t ∧ t * t + t < 0 + 128)).card = 11 := by
  decide

/-- The same against the bound `√128 + 1 = 12`. -/
theorem toy_bound :
    ((Finset.range 16).filter (fun t => 0 ≤ t * t + t ∧ t * t + t < 0 + 128)).card
      ≤ Nat.sqrt 128 + 1 :=
  d4_interval_fibre (A := 0) (H := 128) (M := 16) (by norm_num)

end D4High
