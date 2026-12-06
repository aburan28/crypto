/-
  DispatchPrice.lean — what the two low-bit fibre counts cost the chain.

  `D2Fibre.lean` and `D4Fibre.lean` give the exact low-bit fibres of the two
  non-few-row families:

      D2 (integer product):  N_l(c) ≤ (l+2) · 2^(l-1)     — factor (l+2)/2
      D4 (carry-free):       Q_l(c) = 2  (c even), 0      — factor 2

  Per side of a balanced rectangle (`d - l = b/2`) this reads
  `2 · fibre ≤ (l+2) · 2^(d-l)` and `fibre ≤ 2 · 2^(d-l)`.  This file turns
  those into the rectangle bounds the chain of `Door4TwoExcess` consumes,
  and records the resulting excesses:

    * `d2_low_rectangle` — `4 · (A C) ≤ (l+2)^2 · 2^b` from the two per-side
      `2 A, 2 C ≤ (l+2) · 2^(d-l)`;
    * `d2_price` — if `(l+2)^2 ≤ 4 · 2^(2 eps)` then `A C ≤ 2^(b + 2 eps)`,
      i.e. the D2-low rectangle fits the chain at excess `eps`;
    * `d4_low_rectangle` — `A C ≤ 4 · 2^b = 2^(b+2)` from `A, C ≤ 2 · 2^(d-l)`;
    * `d4_price` — `A C ≤ 2^(b + 2)` (excess `1` per side, `2 eps = 2`);
    * `d4_chain`, `d2_chain` — the cover/treewidth chain at `E = 2` and
      `E = 2 eps`: `cover ≥ 2^(b-E)`, `w + 1 ≥ b - E`, and (`4 eps ≤ b`,
      `b ≥ 8`) `w > b/3`.

  The point: both excesses are `o(b)` — D4 is exactly one bit, D2 is
  `log₂(l+2) - 1` — so for every fixed pattern size `l` the chain's budget
  `4 eps ≤ b` is met once `b` is large enough.  The step this file does NOT
  take is the model link (fibre of the cube → completions of a side in the
  split model); it is stated as the per-side hypotheses, exactly as in
  `RectangleFibre.rectangle_bound`.

  Toys: at `b = 16`, `l = 4` (`(l+2)/2 = 3`) the D2 price needs `eps = 2`
  (`4·2^4 = 64 ≥ 36`) and the chain runs (`4 eps = 8 ≤ 16`); D4 needs
  `eps = 1` from `b = 4` up.  Numeric instances at `(b, l, eps)` fixed.

  Audit: see dispatch_price_audit.log (standard axioms, no sorryAx).
-/

import Mathlib
import Door4TwoExcess

open Classical

namespace DispatchPrice

open Door4TwoExcess

/-! ## 1. The D2-low rectangle and its price -/

/-- **The D2-low rectangle.**  Two sides each carrying the D2-low fibre
bound `2 · fibre ≤ (l+2) · 2^(d-l)`: the rectangle has
`4 · (A · C) ≤ (l+2)^2 · 2^b`. -/
theorem d2_low_rectangle {A C b d l : ℕ} (hl : d - l = b / 2)
    (hA : 2 * A ≤ (l + 2) * 2 ^ (d - l)) (hC : 2 * C ≤ (l + 2) * 2 ^ (d - l)) :
    4 * (A * C) ≤ (l + 2) * (l + 2) * 2 ^ b := by
  have h1 : (2 * A) * (2 * C) ≤ ((l + 2) * 2 ^ (d - l)) * ((l + 2) * 2 ^ (d - l)) :=
    Nat.mul_le_mul hA hC
  have h4 : (2 * A) * (2 * C) = 4 * (A * C) := by ring
  have hsq : ((l + 2) * 2 ^ (d - l)) * ((l + 2) * 2 ^ (d - l))
      = (l + 2) * (l + 2) * 2 ^ (2 * (d - l)) := by
    calc (l + 2) * 2 ^ (d - l) * ((l + 2) * 2 ^ (d - l))
        = (l + 2) * (l + 2) * (2 ^ (d - l) * 2 ^ (d - l)) := by ring
      _ = (l + 2) * (l + 2) * 2 ^ (d - l + (d - l)) := by rw [← Nat.pow_add]
      _ = (l + 2) * (l + 2) * 2 ^ (2 * (d - l)) := by
            congr 2
            omega
  rw [h4, hsq] at h1
  have h2d : 2 * (d - l) ≤ b := by omega
  exact h1.trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by norm_num) h2d))

/-- **The D2 price.**  If `(l+2)^2 ≤ 4 · 2^(2 eps)`, the D2-low rectangle
fits the chain's `2^(b + 2 eps)`. -/
theorem d2_price {A C b d l eps : ℕ} (hl : d - l = b / 2)
    (hA : 2 * A ≤ (l + 2) * 2 ^ (d - l)) (hC : 2 * C ≤ (l + 2) * 2 ^ (d - l))
    (hprice : (l + 2) * (l + 2) ≤ 4 * 2 ^ (2 * eps)) :
    A * C ≤ 2 ^ (b + 2 * eps) := by
  have h := d2_low_rectangle hl hA hC
  have h1 : (l + 2) * (l + 2) * 2 ^ b ≤ (4 * 2 ^ (2 * eps)) * 2 ^ b :=
    Nat.mul_le_mul_right _ hprice
  have h2 : (4 * 2 ^ (2 * eps)) * 2 ^ b = 4 * 2 ^ (b + 2 * eps) := by
    rw [mul_assoc, ← pow_add]
    congr 2
    omega
  have h3 : 4 * (A * C) ≤ 4 * 2 ^ (b + 2 * eps) := h.trans (by rw [← h2]; exact h1)
  exact Nat.le_of_mul_le_mul_left h3 (by norm_num)

/-! ## 2. The D4-low rectangle and its price -/

/-- **The D4-low rectangle.**  Two sides each carrying `A ≤ 2 · 2^(d-l)`:
`A · C ≤ 4 · 2^b = 2^(b+2)`. -/
theorem d4_low_rectangle {A C b d l : ℕ} (hl : d - l = b / 2)
    (hA : A ≤ 2 * 2 ^ (d - l)) (hC : C ≤ 2 * 2 ^ (d - l)) :
    A * C ≤ 4 * 2 ^ b := by
  have h1 : A * C ≤ (2 * 2 ^ (d - l)) * (2 * 2 ^ (d - l)) := Nat.mul_le_mul hA hC
  have hsq : (2 * 2 ^ (d - l)) * (2 * 2 ^ (d - l)) = 4 * 2 ^ (2 * (d - l)) := by
    calc (2 * 2 ^ (d - l)) * (2 * 2 ^ (d - l))
        = 4 * (2 ^ (d - l) * 2 ^ (d - l)) := by ring
      _ = 4 * 2 ^ (d - l + (d - l)) := by rw [← Nat.pow_add]
      _ = 4 * 2 ^ (2 * (d - l)) := by
            congr 2
            omega
  rw [hsq] at h1
  have h2d : 2 * (d - l) ≤ b := by omega
  exact h1.trans (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by norm_num) h2d))

/-- **The D4 price.**  `A · C ≤ 2^(b + 2)`: excess one per side. -/
theorem d4_price {A C b d l : ℕ} (hl : d - l = b / 2)
    (hA : A ≤ 2 * 2 ^ (d - l)) (hC : C ≤ 2 * 2 ^ (d - l)) :
    A * C ≤ 2 ^ (b + 2) := by
  have h := d4_low_rectangle hl hA hC
  have h4 : (4 : ℕ) * 2 ^ b = 2 ^ (b + 2) := by
    rw [show b + 2 = 2 + b by omega, Nat.pow_add, Nat.pow_two]
  rw [h4] at h
  exact h

/-! ## 3. The chain at the two prices -/

/-- **The D4 chain.**  Rectangles of at most `4 · 2^b = 2^(b+2)` edges: the
cover has at least `2^(b-2)` members, `w + 1 ≥ b - 2`, and for `b ≥ 8` the
`b/3` budget is unreachable. -/
theorem d4_chain {b w cover maxRect : ℕ} (hb : 8 ≤ b)
    (hcover : cover * maxRect ≥ 2 ^ (2 * b)) (hmax : maxRect ≤ 4 * 2 ^ b)
    (hbridge : cover ≤ 2 ^ (w + 1)) : ¬ (w ≤ b / 3) := by
  have hpow4 : (4 : ℕ) * 2 ^ b = 2 ^ (b + 2) := by
    rw [show b + 2 = 2 + b by omega, Nat.pow_add, Nat.pow_two]
  have hmax' : maxRect ≤ 2 ^ (b + 2) := hmax.trans_eq hpow4
  have hNC : cover ≥ 2 ^ (b - 2) :=
    cover_lower_excess b 2 cover maxRect (by omega) hcover hmax'
  have hw : w + 1 ≥ b - 2 := tw_lower_excess b 2 w cover hbridge hNC
  exact door1_closed_of_excess b 2 1 w (by norm_num) (by omega) hb hw

/-- **The D2 chain.**  Rectangles of at most `2^(b + 2 eps)` edges. -/
theorem d2_chain {b eps w cover maxRect : ℕ} (heps : 4 * eps ≤ b) (hb : 8 ≤ b)
    (hcover : cover * maxRect ≥ 2 ^ (2 * b)) (hmax : maxRect ≤ 2 ^ (b + 2 * eps))
    (hbridge : cover ≤ 2 ^ (w + 1)) : ¬ (w ≤ b / 3) := by
  have hNC : cover ≥ 2 ^ (b - 2 * eps) :=
    cover_lower_excess b (2 * eps) cover maxRect (by omega) hcover hmax
  have hw : w + 1 ≥ b - 2 * eps := tw_lower_excess b (2 * eps) w cover hbridge hNC
  exact door1_closed_of_excess b (2 * eps) eps w (by omega) heps hb hw

/-! ## 4. Instances -/

/-- At `b = 16` the D4 chain runs. -/
theorem toy_d4_b16 {w cover maxRect : ℕ}
    (hcover : cover * maxRect ≥ 2 ^ (2 * 16)) (hmax : maxRect ≤ 4 * 2 ^ 16)
    (hbridge : cover ≤ 2 ^ (w + 1)) : ¬ (w ≤ 16 / 3) :=
  d4_chain (by norm_num) hcover hmax hbridge

/-- At `b = 16`, `l = 4` the D2 price is met at `eps = 2`: `(4+2)^2 = 36 ≤
4 · 2^4 = 64`, and `4 · 2 = 8 ≤ 16`. -/
theorem toy_d2_b16_l4 {A C : ℕ} (hA : 2 * A ≤ 6 * 2 ^ 8) (hC : 2 * C ≤ 6 * 2 ^ 8) :
    A * C ≤ 2 ^ (16 + 4) := by
  refine d2_price (b := 16) (d := 12) (l := 4) (eps := 2) (by norm_num) ?_ ?_ (by norm_num)
  · exact hA.trans_eq (by norm_num)
  · exact hC.trans_eq (by norm_num)

/-- The concrete product at the same price: `A = C = 3 · 2^8 = 768`. -/
theorem toy_d2_b16_l4_value : 768 * 768 ≤ 2 ^ (16 + 4) := by norm_num

/-- At `b = 16`, `l = 4`, `eps = 1` would need `36 ≤ 16`, so the price is
exactly the binding condition: `(l+2)^2 ≤ 4 · 2^(2 eps)`. -/
theorem toy_d2_price_binding : ¬ ((4 + 2) * (4 + 2) ≤ 4 * 2 ^ (2 * 1)) := by norm_num

/-- The D4 product at `b = 16`: `A = C = 2 · 2^8 = 512`, and
`512 · 512 = 2^18 = 2^(16+2)`. -/
theorem toy_d4_value : 512 * 512 ≤ 2 ^ (16 + 2) := by norm_num

end DispatchPrice
