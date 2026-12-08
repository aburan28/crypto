/-
  SmallProd.lean — the fibre excess is at least logarithmic.

  The wrap case of `hScale` asks for a fibre bound `2^(d-l+eps)` on a cube
  whose quotient may vary.  The D2/D2'/D4 sections bound the `eps = 0`
  part on the constant-quotient strips; this file gives a lower bound on
  `eps` for one wrap-free family, so no statement with a bounded `eps` can
  be true.

  The family.  Take the cube `x, y < 2^k` (all `2k` low input bits free)
  and the row "the top `k` bits of `z` are zero" (with `b = 2k`, so
  `l = k` and `d - l = 2k - k = k = b/2`).  Every pair with `x·y < 2^k`
  has `z = x·y mod p = x·y` (since `x·y < 2^k < p`), so it lies in the
  fibre.  The number of such pairs is the hyperbola sum

      #{(x,y) : x,y < 2^k, x·y < 2^k} = 2·2^k - 1 + Σ_{x<2^k} ⌊(2^k-1)/x⌋,

  and the divisor sum is `≥ (2^k-1)·log(2^k-1)/2` by the harmonic bound
  `log(n+1) ≤ H_n`.  So the fibre is `≥ 2^(k-2)·(k-1)·log 2`, i.e. at
  least `(k-1)·log 2 / 4` times the chain's `2^(d-l) = 2^k`.

  Proved here:

    * `card_smallPairs` — the hyperbola count `Σ ⌊(2^k-1)/x⌋`.
    * `divSum_lower` — `M·log M / 2 ≤ Σ_{x≤M} M/x` for `M ≥ 8`.
    * `fibre_lower` — `2^k·(k-1)·log 2 / 4 ≤ fibre k` for `k ≥ 4`.
    * `excess_lower` — if `fibre k ≤ 2^k·2^eps` then
      `(k-1)·log 2 / 4 ≤ 2^eps`: the excess is at least `log₂(k-1) - 2`
      bits, so `eps` cannot be bounded.
    * Toys: `fibre 4 = 76` by decision; the bound at `k = 4`.

  What this gives.  A lower bound on the required excess: `hScale` must be
  stated with `eps` growing like `log b`, which is consistent with the
  measured `~2.4` bits at `b = 16` (`log₂ 7 + log₂ log 2 ≈ 2.28`).  What it
  does not do: prove the matching upper bound, i.e. `hScale` itself.

  Imports Mathlib only.  Audit: see small_prod_audit.log.
-/

import Mathlib

open Classical

namespace SmallProd

/-- The low-`k` cube: `x, y < 2^k`. -/
def cube (k : ℕ) : Finset (ℕ × ℕ) :=
  Finset.range (2 ^ k) ×ˢ Finset.range (2 ^ k)

/-- The fibre of the row "the top bits of `z` are zero" on the low-`k`
cube: the pairs with `x·y < 2^k` (and `z = x·y mod p = x·y`). -/
def fibre (k : ℕ) : ℕ := ((cube k).filter (fun q => q.1 * q.2 < 2 ^ k)).card

/-- The positive pairs of the hyperbola `x·y ≤ 2^k - 1`. -/
def smallPairs (k : ℕ) : Finset (ℕ × ℕ) :=
  ((Finset.Icc 1 (2 ^ k - 1)) ×ˢ (Finset.Icc 1 (2 ^ k - 1))).filter
    (fun q => q.1 * q.2 ≤ 2 ^ k - 1)

/-- Every small positive pair is a point of the fibre. -/
theorem smallPairs_subset (k : ℕ) :
    smallPairs k ⊆ (cube k).filter (fun q => q.1 * q.2 < 2 ^ k) := by
  classical
  intro q hq
  simp only [smallPairs, Finset.mem_filter, Finset.mem_product, Finset.mem_Icc] at hq
  obtain ⟨⟨⟨hx1, hx2⟩, ⟨hy1, hy2⟩⟩, hxy⟩ := hq
  have hN : 0 < 2 ^ k := pow_pos (by norm_num) k
  refine Finset.mem_filter.mpr ⟨?_, by omega⟩
  simp only [cube, Finset.mem_product, Finset.mem_range]
  exact ⟨by omega, by omega⟩

/-- **The hyperbola count.**  The number of pairs `1 ≤ x, y`, `x·y ≤ M`
is `Σ_{x≤M} ⌊M/x⌋`. -/
theorem card_smallPairs (k : ℕ) :
    (smallPairs k).card = ∑ x ∈ Finset.Icc 1 (2 ^ k - 1), (2 ^ k - 1) / x := by
  classical
  rw [smallPairs, Finset.card_filter, Finset.sum_product]
  refine Finset.sum_congr rfl (fun x hx => ?_)
  rw [Finset.sum_boole]
  rw [Finset.mem_Icc] at hx
  have hx0 : 0 < x := by omega
  have hset : (Finset.Icc 1 (2 ^ k - 1)).filter (fun y => x * y ≤ 2 ^ k - 1)
      = Finset.Icc 1 ((2 ^ k - 1) / x) := by
    ext y
    rw [Finset.mem_filter, Finset.mem_Icc, Finset.mem_Icc]
    constructor
    · rintro ⟨⟨hy1, -⟩, hxy⟩
      exact ⟨hy1, (Nat.le_div_iff_mul_le hx0).mpr (by simpa [Nat.mul_comm] using hxy)⟩
    · rintro ⟨hy1, hyN⟩
      refine ⟨⟨hy1, ?_⟩, (by simpa [Nat.mul_comm] using (Nat.le_div_iff_mul_le hx0).mp hyN)⟩
      have hle := Nat.div_le_self (2 ^ k - 1) x
      omega
  rw [hset]
  simp

/-- The small pairs sit in the fibre. -/
theorem card_smallPairs_le_fibre (k : ℕ) : (smallPairs k).card ≤ fibre k :=
  Finset.card_le_card (smallPairs_subset k)

/-- **The divisor sum.**  For `M ≥ 8`, `M·log M / 2 ≤ Σ_{x≤M} ⌊M/x⌋`. -/
theorem divSum_lower (M : ℕ) (hM : 8 ≤ M) :
    (M : ℝ) * Real.log M / 2
      ≤ ∑ x ∈ Finset.Icc 1 M, (((M / x : ℕ)) : ℝ) := by
  classical
  have hterm : ∀ x ∈ Finset.Icc 1 M,
      (M : ℝ) * (x : ℝ)⁻¹ - 1 ≤ (((M / x : ℕ)) : ℝ) := by
    intro x hx
    rw [Finset.mem_Icc] at hx
    have hx0 : (0 : ℝ) < x := by exact_mod_cast hx.1
    have hlt : (M : ℝ) < x * (((M / x : ℕ)) : ℝ) + x := by
      have h1 : M < x * (M / x) + x := by
        have h2 := Nat.div_add_mod M x
        have h3 := Nat.mod_lt M (by omega : 0 < x)
        omega
      exact_mod_cast h1
    have hxne : (x : ℝ) ≠ 0 := hx0.ne'
    rw [show (M : ℝ) * (x : ℝ)⁻¹ - 1 = ((M : ℝ) - x) / x by
      rw [div_eq_mul_inv]
      field_simp]
    rw [div_le_iff₀ hx0]
    nlinarith
  have hsum : ∑ x ∈ Finset.Icc 1 M, (((M / x : ℕ)) : ℝ)
      ≥ ∑ x ∈ Finset.Icc 1 M, ((M : ℝ) * (x : ℝ)⁻¹ - 1) :=
    Finset.sum_le_sum hterm
  have hharm : (harmonic M : ℝ) = ∑ x ∈ Finset.Icc 1 M, ((x : ℝ))⁻¹ := by
    rw [harmonic_eq_sum_Icc]
    push_cast
    rfl
  have hlog : Real.log ((M : ℝ) + 1) ≤ (harmonic M : ℝ) := by
    simpa [Nat.cast_add, Nat.cast_one] using log_add_one_le_harmonic M
  have hlogM : (2 : ℝ) ≤ Real.log M := by
    have h8 : (2 : ℝ) ≤ Real.log 8 := by
      have h2 : Real.log 8 = 3 * Real.log 2 := by
        rw [show (8 : ℝ) = 2 ^ 3 by norm_num, Real.log_pow]
        norm_num
      rw [h2]
      nlinarith [Real.log_two_gt_d9]
    exact h8.trans (Real.log_le_log (by norm_num) (by exact_mod_cast hM))
  have hM0 : (0 : ℝ) ≤ M := Nat.cast_nonneg M
  have hlogM1 : Real.log (M : ℝ) ≤ Real.log ((M : ℝ) + 1) :=
    Real.log_le_log (by positivity) (by linarith)
  have hMharm : (M : ℝ) * Real.log M ≤ (M : ℝ) * (harmonic M : ℝ) :=
    mul_le_mul_of_nonneg_left (hlogM1.trans hlog) hM0
  calc (M : ℝ) * Real.log M / 2
      ≤ (M : ℝ) * (harmonic M : ℝ) - M := by
        nlinarith
    _ = ∑ x ∈ Finset.Icc 1 M, ((M : ℝ) * (x : ℝ)⁻¹ - 1) := by
        rw [hharm, Finset.mul_sum, Finset.sum_sub_distrib]
        simp
    _ ≤ ∑ x ∈ Finset.Icc 1 M, (((M / x : ℕ)) : ℝ) := hsum

/-- **The fibre lower bound** at `b = 2k`, `d = 2k`, `l = k`:
`2^k·(k-1)·log 2 / 4 ≤ fibre k`. -/
theorem fibre_lower (k : ℕ) (hk : 4 ≤ k) :
    (2 : ℝ) ^ k * ((k : ℝ) - 1) * Real.log 2 / 4 ≤ (fibre k : ℝ) := by
  have hM : 8 ≤ 2 ^ k - 1 := by
    have : 16 ≤ 2 ^ k := by
      calc 16 = 2 ^ 4 := by norm_num
        _ ≤ 2 ^ k := Nat.pow_le_pow_right (by norm_num) hk
    omega
  have hD := divSum_lower (2 ^ k - 1) hM
  have hcard := card_smallPairs k
  have hle := card_smallPairs_le_fibre k
  have h1 : (∑ x ∈ Finset.Icc 1 (2 ^ k - 1), (((2 ^ k - 1) / x : ℕ) : ℝ))
      ≤ (fibre k : ℝ) := by
    have hcast : (((smallPairs k).card : ℕ) : ℝ) ≤ (fibre k : ℝ) := by exact_mod_cast hle
    rwa [hcard, Nat.cast_sum] at hcast
  have hNpos : (0 : ℝ) < ((2 ^ k - 1 : ℕ) : ℝ) := by
    have : 0 < 2 ^ k - 1 := by omega
    exact_mod_cast this
  have hsize : (2 : ℝ) ^ (k - 1) ≤ ((2 ^ k - 1 : ℕ) : ℝ) := by
    have hnat : 2 ^ (k - 1) ≤ 2 ^ k - 1 := by
      have hk1 : 1 ≤ k := by omega
      have h2 : 2 ^ k = 2 * 2 ^ (k - 1) := by
        rw [← pow_succ', Nat.sub_add_cancel hk1]
      have hpos : 0 < 2 ^ (k - 1) := pow_pos (by norm_num) (k - 1)
      omega
    exact_mod_cast hnat
  have hlog : ((k : ℝ) - 1) * Real.log 2 ≤ Real.log ((2 ^ k - 1 : ℕ) : ℝ) := by
    have hmono := Real.log_le_log (by positivity : (0 : ℝ) < (2 : ℝ) ^ (k - 1)) hsize
    rw [Real.log_pow] at hmono
    have hk1 : 1 ≤ k := by omega
    rw [Nat.cast_sub hk1] at hmono
    simpa using hmono
  have hprod : (2 : ℝ) ^ (k - 1) * (((k : ℝ) - 1) * Real.log 2)
      ≤ ((2 ^ k - 1 : ℕ) : ℝ) * Real.log ((2 ^ k - 1 : ℕ) : ℝ) := by
    refine mul_le_mul hsize hlog ?_ hNpos.le
    have hk1 : 1 ≤ k := by omega
    have : (0 : ℝ) ≤ (k : ℝ) - 1 := by
      have : (1 : ℝ) ≤ k := by exact_mod_cast hk1
      linarith
    positivity
  have hstep : (2 : ℝ) ^ k * ((k : ℝ) - 1) * Real.log 2 / 4
      ≤ ((2 ^ k - 1 : ℕ) : ℝ) * Real.log ((2 ^ k - 1 : ℕ) : ℝ) / 2 := by
    have hk1 : 1 ≤ k := by omega
    have hpowk : (2 : ℝ) ^ k = (2 : ℝ) ^ (k - 1) * 2 := by
      rw [← pow_succ, Nat.sub_add_cancel hk1]
    have hprod2 := hprod
    rw [hpowk]
    nlinarith [hprod2]
  linarith [hstep, hD, h1]

/-- **The excess is at least logarithmic.**  If the fibre obeys the
chain's `2^(d-l+eps)` form at `b = 2k`, `d-l = k`, then
`2^eps ≥ (k-1)·log 2 / 4`: `eps` cannot be bounded. -/
theorem excess_lower {k : ℕ} (hk : 4 ≤ k) {eps : ℝ}
    (h : (fibre k : ℝ) ≤ (2 : ℝ) ^ k * 2 ^ eps) :
    ((k : ℝ) - 1) * Real.log 2 / 4 ≤ 2 ^ eps := by
  have hf := fibre_lower k hk
  have hkpos : (0 : ℝ) < (2 : ℝ) ^ k := by positivity
  have hf' : (2 : ℝ) ^ k * (((k : ℝ) - 1) * Real.log 2 / 4) ≤ (fibre k : ℝ) := by
    nlinarith [hf]
  exact (mul_le_mul_iff_of_pos_left hkpos).mp (hf'.trans h)

/-! ## Toys -/

/-- At `k = 4` the cube is `16 × 16` and the fibre is `76`. -/
theorem fibre_four : fibre 4 = 76 := by decide

/-- The bound at `k = 4`. -/
theorem fibre_four_bound :
    (2 : ℝ) ^ 4 * ((4 : ℝ) - 1) * Real.log 2 / 4 ≤ (fibre 4 : ℝ) :=
  fibre_lower 4 (by norm_num)

end SmallProd
