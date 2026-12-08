/-
  MFold.lean — the `m`-fold subsequence form of the per-row bound.

  A row of a fibre count is the progression `v ↦ (τ + v s) mod N` of length
  `M` (`APInterval.lean`).  The `m`-fold mechanism of
  `research/fibre_bilinear_20261206/` (section 6) is the observation that
  the row splits into the `m` subsequences `v ≡ r (mod m)`, and each is an
  arithmetic progression of step `ρ = (m s) mod N` and length about
  `M / m`.  When `ρ` is small the subsequence moves slowly: one class can
  fill an interval of length `L` completely, and the fibre of the row can be
  as large as `M / m` — the excess family that the one-step bound does not
  see (the `3 · 21824 = p − 49` and `3 s_u − p = 416` rows of the campaign).

  Proved here:

    * `sub_val` — the class-`r` value identity: for `v = r + m k`,
      `(τ + v s) mod N = ((τ + r s) mod N + k ρ) mod N` with
      `ρ = (m s) mod N`.
    * `class_card_le` — the steps `v < M` with `v ≡ r (mod m)` that hit the
      interval number at most the `ρ`-progression bound of length
      `M / m + 1` (the map `v ↦ v / m` is injective on the class and lands
      in that progression).
    * `hits_card_le_mfold` — the `m`-fold per-row bound:
      `|hits| ≤ m ((M / m + 1) ρ / N + 2) (L / ρ + 1)` for `ρ > 0`.
    * `hits_card_le_mfold_min` — at most the smaller of the one-step bound
      and the `m`-fold bound; this is the form the row analysis should use,
      since the one-step bound is better for small steps and the `m`-fold
      bound for steps near a rational with small denominator.
    * Toys: at `N = 61`, `s = 20` (`3 s = N − 1`), the row of length 27 from
      `τ = 8` has nine hits in `[0, 9)`, all in one class mod 3 and the
      other two classes empty — the mechanism at `M / 3`; the one-step bound
      is 10 and the `m`-fold bound at `m = 3` is 33.  At `N = 101`,
      `s = 51` (`2 s = N + 1`), the row of length 100 in an interval of
      length 3 has at most 3 hits, the one-step bound is 52 and the
      `m`-fold bound at `m = 2` is 16.

  What this does not give: a bound that excludes the mechanism.  When `ρ` is
  small the `m`-fold bound is `≈ 2 m (L / ρ + 1)`, which is at least the
  class length `M / m` whenever the class fits inside the interval — the
  rows that produce the excess are not an artifact of a loose estimate but
  a real limit of interval counting.  The row analysis must dispatch them
  structurally (the families of `research/fibre_bilinear_20261206/`
  section 6), not sharpen this bound.  Minimising over several `m` is what
  the bound is for.

  Audit: see mfold_audit.log (standard axioms, no sorryAx).
-/

import APInterval

open Classical

namespace MFold

open APInterval

/-- **The class-`r` value identity.** With `v = r + m k`, the progression
value is the value of the step-`ρ` progression from `(τ + r s) mod N`, where
`ρ = (m s) mod N`. -/
theorem sub_val (N m s τ r k : ℕ) :
    (τ + (r + m * k) * s) % N
      = (((τ + r * s) % N + k * ((m * s) % N)) % N) := by
  have h1 : τ + (r + m * k) * s = τ + r * s + k * (m * s) := by ring
  rw [h1]
  exact Nat.ModEq.add (Nat.mod_modEq (τ + r * s) N).symm
    (Nat.ModEq.mul_left k (Nat.mod_modEq (m * s) N)).symm

/-- **The class bound.** For `ρ = (m s) mod N > 0`, the steps `v < M` with
`v ≡ r (mod m)` that hit the interval number at most the `ρ`-progression
bound of length `M / m + 1`: the map `v ↦ v / m` is injective on the class
and lands in that progression. -/
theorem class_card_le {N M L s τ a m r : ℕ} :
    ((hits N M L s τ a).filter (fun v => v % m = r)).card
      ≤ (hits N (M / m + 1) L ((m * s) % N) ((τ + r * s) % N) a).card := by
  classical
  refine Finset.card_le_card_of_injOn (fun v => v / m) ?_ ?_
  · -- the image lies in the target progression
    intro v hv
    simp only [Finset.mem_coe, Finset.mem_filter] at hv
    obtain ⟨hvh, hvr⟩ := hv
    rw [hits, Finset.mem_filter, Finset.mem_range] at hvh
    obtain ⟨hvM, hvI⟩ := hvh
    show v / m ∈ hits N (M / m + 1) L ((m * s) % N) ((τ + r * s) % N) a
    rw [hits, Finset.mem_filter, Finset.mem_range]
    constructor
    · have hle : v / m ≤ M / m := Nat.div_le_div_right (le_of_lt hvM)
      omega
    · have hvv : v = r + m * (v / m) := by
        have h := Nat.div_add_mod v m
        rw [hvr] at h
        omega
      have hv' : (τ + v * s) % N
          = ((τ + r * s) % N + (v / m) * ((m * s) % N)) % N := by
        conv_lhs => rw [hvv]
        exact sub_val N m s τ r (v / m)
      rw [← hv']
      exact hvI
  · -- injectivity on the class
    intro v₁ hv₁ v₂ hv₂ heq
    simp only [Finset.mem_coe, Finset.mem_filter] at hv₁ hv₂
    obtain ⟨-, h₁⟩ := hv₁
    obtain ⟨-, h₂⟩ := hv₂
    have hd : v₁ / m = v₂ / m := heq
    have e₁ := Nat.div_add_mod v₁ m
    have e₂ := Nat.div_add_mod v₂ m
    rw [h₁] at e₁
    rw [h₂] at e₂
    rw [hd] at e₁
    omega

/-- **The `m`-fold per-row bound.** A progression of step `s` and length `M`
meets an interval of length `L` in at most
`m ((M / m + 1) ρ / N + 2) (L / ρ + 1)` terms, where `ρ = (m s) mod N > 0`:
split into the `m` residue classes mod `m`, bound each by the per-row bound
with step `ρ` and length `M / m + 1`. -/
theorem hits_card_le_mfold {N M L s τ a m : ℕ} (hN : 0 < N) (hm : 0 < m)
    (hρ : 0 < (m * s) % N) :
    (hits N M L s τ a).card
      ≤ m * (((M / m + 1) * ((m * s) % N) / N + 2) * (L / ((m * s) % N) + 1)) := by
  classical
  rw [Finset.card_eq_sum_card_fiberwise (f := fun v => v % m) (t := Finset.range m)
    (fun v _ => Finset.mem_range.mpr (Nat.mod_lt v hm))]
  calc ∑ r ∈ Finset.range m, ((hits N M L s τ a).filter (fun v => v % m = r)).card
      ≤ ∑ _r ∈ Finset.range m,
          (((M / m + 1) * ((m * s) % N) / N + 2) * (L / ((m * s) % N) + 1)) := by
        refine Finset.sum_le_sum (fun r _ => ?_)
        exact le_trans (class_card_le (r := r))
          (hits_card_le hN hρ (Nat.mod_lt _ hN))
    _ = m * (((M / m + 1) * ((m * s) % N) / N + 2) * (L / ((m * s) % N) + 1)) := by
        simp

/-- **The better of the two bounds.** The one-step bound and the `m`-fold
bound together: the row analysis takes the smaller.  (The one-step bound is
better for small steps, the `m`-fold bound for steps whose multiple is
small — the two regimes are disjoint in the interesting cases.) -/
theorem hits_card_le_mfold_min {N M L s τ a m : ℕ} (hN : 0 < N) (hs : 0 < s)
    (hτ : τ < N) (hm : 0 < m) (hρ : 0 < (m * s) % N) :
    (hits N M L s τ a).card ≤ min ((M * s / N + 2) * (L / s + 1))
      (m * (((M / m + 1) * ((m * s) % N) / N + 2) * (L / ((m * s) % N) + 1))) :=
  le_min (hits_card_le hN hs hτ) (hits_card_le_mfold hN hm hρ)

/-! ## Toys -/

/-- **The mechanism.** `N = 61`, `s = 20`, so `3 s = N − 1`: the row of
length 27 from `τ = 8` has its nine hits in `[0, 9)` — all of the class
`v ≡ 0 (mod 3)`, which is `M / 3` points. -/
theorem toy_mechanism : (hits 61 27 9 20 8 0).card = 9 := by decide

/-- The nine hits are exactly the class `v ≡ 0 (mod 3)`: the other two
classes are empty. -/
theorem toy_mechanism_class0 :
    ((hits 61 27 9 20 8 0).filter (fun v => v % 3 = 0)).card = 9 := by decide

theorem toy_mechanism_class1 :
    ((hits 61 27 9 20 8 0).filter (fun v => v % 3 = 1)).card = 0 := by decide

theorem toy_mechanism_class2 :
    ((hits 61 27 9 20 8 0).filter (fun v => v % 3 = 2)).card = 0 := by decide

/-- The one-step bound leaves room: nine hits against ten. -/
theorem toy_mechanism_ap : (hits 61 27 9 20 8 0).card ≤ 10 := by
  rw [toy_mechanism]; norm_num

/-- The `m`-fold bound at `m = 3` is 33 here — worse than the one-step
bound, which is why the analysis takes the minimum. -/
theorem toy_mechanism_mfold :
    (hits 61 27 9 20 8 0).card
      ≤ 3 * (((27 / 3 + 1) * ((3 * 20) % 61) / 61 + 2) * (9 / ((3 * 20) % 61) + 1)) :=
  hits_card_le_mfold (N := 61) (M := 27) (L := 9) (s := 20) (τ := 8) (a := 0) (m := 3)
    (by norm_num) (by norm_num) (by norm_num)

/-- **The `m`-fold bound beats the one-step bound.** `N = 101`, `s = 51`,
`2 s = N + 1`: the row of length 100 has at most 3 hits in `[0, 3)`, the
one-step bound is 52, and the `m`-fold bound at `m = 2` is 16. -/
theorem toy_gain : (hits 101 100 3 51 0 0).card ≤ 16 :=
  hits_card_le_mfold (N := 101) (M := 100) (L := 3) (s := 51) (τ := 0) (a := 0) (m := 2)
    (by norm_num) (by norm_num) (by norm_num)

/-- The `m = 1` bound on the same row is 52. -/
theorem toy_gain_ap : (100 * 51 / 101 + 2) * (3 / 51 + 1) = 52 := by norm_num

/-- The minimum at `m = 2` is 16. -/
theorem toy_gain_min :
    (hits 101 100 3 51 0 0).card
      ≤ min ((100 * 51 / 101 + 2) * (3 / 51 + 1))
        (2 * (((100 / 2 + 1) * ((2 * 51) % 101) / 101 + 2) * (3 / ((2 * 51) % 101) + 1))) :=
  hits_card_le_mfold_min (N := 101) (M := 100) (L := 3) (s := 51) (τ := 0) (a := 0) (m := 2)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- The value of that minimum: `min 52 16 = 16`. -/
theorem toy_gain_min_value : min ((100 * 51 / 101 + 2) * (3 / 51 + 1))
    (2 * (((100 / 2 + 1) * ((2 * 51) % 101) / 101 + 2) * (3 / ((2 * 51) % 101) + 1))) = 16 := by
  norm_num

end MFold
