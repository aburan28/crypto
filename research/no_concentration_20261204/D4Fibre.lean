/-
  D4Fibre.lean — the D4 (carry-free) fibre of a low-bit pattern, exactly.

  The D4 degenerate family of the no-concentration lemma
  (`research/no_concentration_20261204/`, `D4Dispatch.lean`): `p = 2^b − 1`,
  the cube `x = y = 2^(b−1) + t`, `t` the free variable.  Then

      x² = 2^(2b−2) + 2^b t + t² ≡ 2^(b−2) + t + t²  (mod p),

  the reduction acting carry-free, and `t² + t` is always even — the l = 1
  concentration.  This file computes the low-bit fibre for every `l`, exactly.

  The reduction.  On the cube `t < 2^l` with `2^(b−2) + (2^l−1)(2^l) < p` (no
  wrap), `z = x² mod p = 2^(b−2) + t + t²`, and for `l ≤ b−2` the low-`l`
  pattern of `z` is `(t²+t) mod 2^l`.  So the fibre of pattern `c` is

      Q_l(c) = #{ t < 2^l : t² + t ≡ c (mod 2^l) }.

  Proved here:

    * `phi_lift` — the Hensel step: `(t+D)² + (t+D) ≡ t² + t + D (mod 2^l)`
      for `D = 2^(l−1)`, `l ≥ 2`.
    * `Q_succ` — `Q_l(c) = Q_(l−1)(c mod 2^(l−1))` for `c < 2^l`: the map
      `t ↦ t mod 2^(l−1)` is a bijection from the `l`-bit solutions to the
      `l−1`-bit ones (exactly one of the two lifts of a solution solves).
    * `Q_count` — `Q_l(c) = 2` for even `c < 2^l`, `0` for odd `c`: the map
      `t ↦ t² + t` is 2-to-1 onto the even residues, for every `l ≥ 1`.
    * `d4_collapse`, `d4_z` — the carry-free reduction, and `z` explicitly.
    * `d4_fibre`, `d4_count` — the model statement: on the D4 cube the fibre
      of a low-`l` pattern is `Q_l(c)`, i.e. `2` for even `c`, `0` for odd.
    * Toys: `Q 4 0 = 2`, `Q 4 1 = 0`, `Q 4 2 = 2` (kernel computation); the
      campaign-shaped cubes `p = 63 = 2^6 − 1` at `l = 2` and `p = 127` at
      `l = 3`, with the fibre counts checked against the theorem.

  What this gives the dispatch: D4 rows with a *low* pattern are `Good` with
  excess exactly one bit — `2` against the uniform `1` — for every `l`, so
  the family is *not* Θ(b) at the low bits.  The Θ(b) danger of D4 must come
  from patterns that include high bits, where the carry-free polynomial
  acts; that part is not treated here.  What the file does not cover: D2
  with a high pattern (`D2Fibre.lean` covers the low bits), and rectangles.

  Audit: see d4_fibre_audit.log (standard axioms, no sorryAx).
-/

import Mathlib

open Classical

namespace D4Fibre

/-! ## 1. The quadratic low-bit count -/

/-- The number of `t < 2^l` with `t² + t ≡ c (mod 2^l)`. -/
def Q (l c : ℕ) : ℕ :=
  ((Finset.range (2 ^ l)).filter (fun t => (t * t + t) % 2 ^ l = c)).card

/-- The Hensel step: adding `D = 2^(l−1)` adds `D` to `t² + t` modulo `2^l`
(for `l ≥ 2`). -/
theorem phi_lift {l u : ℕ} (hl : 2 ≤ l) :
    ((u + 2 ^ (l - 1)) * (u + 2 ^ (l - 1)) + (u + 2 ^ (l - 1))) % 2 ^ l
      = (u * u + u + 2 ^ (l - 1)) % 2 ^ l := by
  have hD : 2 ^ (l - 1) = 2 * 2 ^ (l - 2) := by
    rw [show l - 1 = l - 2 + 1 by omega, Nat.pow_succ']
  have hD2 : 2 ^ (l - 1) * 2 ^ (l - 1) = 2 ^ l * 2 ^ (l - 2) := by
    have h : l - 1 + (l - 1) = l + (l - 2) := by omega
    calc 2 ^ (l - 1) * 2 ^ (l - 1) = 2 ^ (l - 1 + (l - 1)) := (Nat.pow_add _ _ _).symm
      _ = 2 ^ (l + (l - 2)) := by rw [h]
      _ = 2 ^ l * 2 ^ (l - 2) := Nat.pow_add _ _ _
  have h2u : 2 ^ (l - 1) * (2 * u + 1) = 2 ^ (l - 1) + u * 2 ^ l := by
    have h2 : 2 ^ (l - 1) * 2 = 2 ^ l := by
      rw [mul_comm, ← Nat.pow_succ']
      congr 1
      omega
    calc 2 ^ (l - 1) * (2 * u + 1) = 2 ^ (l - 1) * (2 * u) + 2 ^ (l - 1) := by ring
      _ = (2 ^ (l - 1) * 2) * u + 2 ^ (l - 1) := by ring
      _ = 2 ^ l * u + 2 ^ (l - 1) := by rw [h2]
      _ = 2 ^ (l - 1) + u * 2 ^ l := by ring
  have hexp : (u + 2 ^ (l - 1)) * (u + 2 ^ (l - 1)) + (u + 2 ^ (l - 1))
      = (u * u + u + 2 ^ (l - 1)) + (u + 2 ^ (l - 2)) * 2 ^ l := by
    have hsq : (u + 2 ^ (l - 1)) * (u + 2 ^ (l - 1)) + (u + 2 ^ (l - 1))
        = u * u + u + (2 ^ (l - 1) * (2 * u + 1) + 2 ^ (l - 1) * 2 ^ (l - 1)) := by
      ring
    rw [hsq, h2u, hD2]
    ring
  rw [hexp, Nat.add_mul_mod_self_right]

/-- Adding `2^(l−1)` always changes `t² + t` modulo `2^l` (for `l ≥ 2`): the
two lifts of a solution never both solve. -/
theorem phi_move_ne {l T : ℕ} (hl : 2 ≤ l) :
    (T + 2 ^ (l - 1)) % 2 ^ l ≠ T % 2 ^ l := by
  intro h
  have hDlt : 2 ^ (l - 1) < 2 ^ l :=
    Nat.pow_lt_pow_right (by norm_num) (by omega)
  have hDpos : 0 < 2 ^ (l - 1) := Nat.two_pow_pos _
  have hrlt : T % 2 ^ l < 2 ^ l := Nat.mod_lt _ (Nat.two_pow_pos l)
  have h1 : (T + 2 ^ (l - 1)) % 2 ^ l = (T % 2 ^ l + 2 ^ (l - 1)) % 2 ^ l := by
    rw [Nat.add_mod, Nat.mod_eq_of_lt hDlt]
  rw [h1] at h
  rcases Nat.lt_or_ge (T % 2 ^ l + 2 ^ (l - 1)) (2 ^ l) with hlt | hge
  · rw [Nat.mod_eq_of_lt hlt] at h
    omega
  · have hm : (T % 2 ^ l + 2 ^ (l - 1)) % 2 ^ l
        = (T % 2 ^ l + 2 ^ (l - 1) - 2 ^ l) % 2 ^ l := Nat.mod_eq_sub_mod hge
    have hlt2 : T % 2 ^ l + 2 ^ (l - 1) - 2 ^ l < 2 ^ l := by omega
    rw [hm, Nat.mod_eq_of_lt hlt2] at h
    omega

/-- **Reduction of the count.** `Q_l(c)` equals `Q_(l−1)(c mod 2^(l−1))`: the
map `t ↦ t mod 2^(l−1)` is a bijection from the `l`-bit solutions to the
`l−1`-bit ones. -/
theorem Q_succ {l c : ℕ} (hl : 2 ≤ l) (hc : c < 2 ^ l) :
    Q l c = Q (l - 1) (c % 2 ^ (l - 1)) := by
  classical
  set D := 2 ^ (l - 1) with hD
  have hDpos : 0 < D := by rw [hD]; exact Nat.two_pow_pos _
  have hpow : 2 * D = 2 ^ l := by
    rw [hD, ← Nat.pow_succ']
    congr 1
    omega
  have hDvd : D ∣ 2 ^ l := ⟨2, by rw [mul_comm D 2]; exact hpow.symm⟩
  set S := (Finset.range (2 ^ l)).filter (fun t => (t * t + t) % 2 ^ l = c) with hS
  set S' := (Finset.range D).filter (fun u => (u * u + u) % D = c % D) with hS'
  have hcard : S.card = S'.card := by
    refine Finset.card_bij (fun t _ => t % D) ?_ ?_ ?_
    · -- the image lies in `S'`
      intro t ht
      simp only [hS, Finset.mem_filter, Finset.mem_range] at ht
      obtain ⟨htl, htc⟩ := ht
      simp only [hS', Finset.mem_filter, Finset.mem_range]
      refine ⟨Nat.mod_lt _ hDpos, ?_⟩
      have hmod : ((t % D) * (t % D) + (t % D)) % D = (t * t + t) % D := by
        have h1 : Nat.ModEq D ((t % D) * (t % D)) (t * t) :=
          (Nat.mod_modEq t D).mul (Nat.mod_modEq t D)
        have h2 : Nat.ModEq D (t % D) t := Nat.mod_modEq t D
        exact h1.add h2
      rw [hmod]
      have h3 : (t * t + t) % 2 ^ l % D = c % D := by rw [htc]
      have h4 : (t * t + t) % 2 ^ l % D = (t * t + t) % D := by
        rw [Nat.mod_mod_of_dvd _ hDvd]
      rw [h4] at h3
      exact h3
    · -- injectivity
      intro t₁ ht₁ t₂ ht₂ heq
      simp only [hS, Finset.mem_filter, Finset.mem_range] at ht₁ ht₂
      obtain ⟨h1l, h1c⟩ := ht₁
      obtain ⟨h2l, h2c⟩ := ht₂
      set a₁ := t₁ / D with ha₁
      set a₂ := t₂ / D with ha₂
      set r₁ := t₁ % D with hr₁
      set r₂ := t₂ % D with hr₂
      have heq' : r₁ = r₂ := by
        rw [hr₁, hr₂]
        exact heq
      have hq₁ : t₁ = D * a₁ + r₁ := by
        rw [ha₁, hr₁]
        exact (Nat.div_add_mod t₁ D).symm
      have hq₂ : t₂ = D * a₂ + r₂ := by
        rw [ha₂, hr₂]
        exact (Nat.div_add_mod t₂ D).symm
      have hq1 : a₁ < 2 := by
        rw [ha₁, Nat.div_lt_iff_lt_mul hDpos]
        omega
      have hq2 : a₂ < 2 := by
        rw [ha₂, Nat.div_lt_iff_lt_mul hDpos]
        omega
      have hd₁ : a₁ = 0 ∨ a₁ = 1 := by
        have h := hq1
        rw [show 2 = 1 + 1 by norm_num, Nat.lt_succ_iff_lt_or_eq] at h
        rcases h with h | h
        · exact Or.inl (Nat.lt_one_iff.mp h)
        · exact Or.inr h
      have hd₂ : a₂ = 0 ∨ a₂ = 1 := by
        have h := hq2
        rw [show 2 = 1 + 1 by norm_num, Nat.lt_succ_iff_lt_or_eq] at h
        rcases h with h | h
        · exact Or.inl (Nat.lt_one_iff.mp h)
        · exact Or.inr h
      rcases hd₁ with h₁ | h₁ <;> rcases hd₂ with h₂ | h₂
      · rw [h₁, Nat.mul_zero, Nat.zero_add] at hq₁
        rw [h₂, Nat.mul_zero, Nat.zero_add] at hq₂
        rw [hq₁, hq₂, heq']
      · rw [h₁, Nat.mul_zero, Nat.zero_add] at hq₁
        rw [h₂, Nat.mul_one] at hq₂
        exfalso
        have ht2 : t₂ = t₁ + D := by rw [hq₁, hq₂, heq']; omega
        have hφ : (t₂ * t₂ + t₂) % 2 ^ l = (t₁ * t₁ + t₁) % 2 ^ l := by rw [h2c, h1c]
        rw [ht2, phi_lift hl] at hφ
        exact phi_move_ne hl hφ
      · rw [h₁, Nat.mul_one] at hq₁
        rw [h₂, Nat.mul_zero, Nat.zero_add] at hq₂
        exfalso
        have ht1 : t₁ = t₂ + D := by rw [hq₁, hq₂, heq']; omega
        have hφ : (t₂ * t₂ + t₂) % 2 ^ l = (t₁ * t₁ + t₁) % 2 ^ l := by rw [h2c, h1c]
        rw [ht1, phi_lift hl] at hφ
        exact phi_move_ne hl hφ.symm
      · rw [h₁, Nat.mul_one] at hq₁
        rw [h₂, Nat.mul_one] at hq₂
        rw [hq₁, hq₂, heq']
    · -- surjectivity
      intro u hu
      simp only [hS', Finset.mem_filter, Finset.mem_range] at hu
      obtain ⟨huD, huc⟩ := hu
      have hAu : (u * u + u) % D = (u * u + u) % 2 ^ l % D := by
        rw [Nat.mod_mod_of_dvd _ hDvd]
      by_cases hcu : (u * u + u) % 2 ^ l = c
      · refine ⟨u, ?_, ?_⟩
        · simp only [hS, Finset.mem_filter, Finset.mem_range]
          exact ⟨by omega, hcu⟩
        · exact Nat.mod_eq_of_lt huD
      · refine ⟨u + D, ?_, ?_⟩
        · simp only [hS, Finset.mem_filter, Finset.mem_range]
          refine ⟨by omega, ?_⟩
          rw [phi_lift hl, Nat.add_mod, Nat.mod_eq_of_lt (show D < 2 ^ l by omega)]
          set A := (u * u + u) % 2 ^ l with hA
          set r := c % D with hr
          have hrmd : A % D = r := by
            rw [hA, hr]
            exact hAu.symm.trans huc
          have hA2 : A < 2 ^ l := by rw [hA]; exact Nat.mod_lt _ (by omega)
          set qA := A / D with hqAdef
          set qc := c / D with hqcdef
          have hqA : A = D * qA + A % D := by
            rw [hqAdef]
            exact (Nat.div_add_mod A D).symm
          have hqc : c = D * qc + r := by
            rw [hqcdef, hr]
            exact (Nat.div_add_mod c D).symm
          have hqAlt : qA < 2 := by
            rw [hqAdef, Nat.div_lt_iff_lt_mul hDpos]
            omega
          have hqclt : qc < 2 := by
            rw [hqcdef, Nat.div_lt_iff_lt_mul hDpos]
            omega
          have hdA : qA = 0 ∨ qA = 1 := by
            have h := hqAlt
            rw [show 2 = 1 + 1 by norm_num, Nat.lt_succ_iff_lt_or_eq] at h
            rcases h with h | h
            · exact Or.inl (Nat.lt_one_iff.mp h)
            · exact Or.inr h
          have hdc : qc = 0 ∨ qc = 1 := by
            have h := hqclt
            rw [show 2 = 1 + 1 by norm_num, Nat.lt_succ_iff_lt_or_eq] at h
            rcases h with h | h
            · exact Or.inl (Nat.lt_one_iff.mp h)
            · exact Or.inr h
          rcases hdA with hAa | hAa <;> rcases hdc with hcc | hcc
          · exfalso
            apply hcu
            rw [hAa, Nat.mul_zero, Nat.zero_add] at hqA
            rw [hcc, Nat.mul_zero, Nat.zero_add] at hqc
            rw [hqA, hqc, hrmd]
          · rw [hAa, Nat.mul_zero, Nat.zero_add] at hqA
            rw [hcc, Nat.mul_one] at hqc
            have hval : A + D = c := by rw [hqA, hqc, hrmd]; omega
            rw [hval, Nat.mod_eq_of_lt hc]
          · rw [hAa, Nat.mul_one] at hqA
            rw [hcc, Nat.mul_zero, Nat.zero_add] at hqc
            have hval : A + D = c + 2 * D := by rw [hqA, hqc, hrmd]; ring
            rw [hval, show 2 * D = 2 ^ l from hpow]
            rw [show c + 2 ^ l = c + 2 ^ l * 1 by ring, Nat.add_mul_mod_self_left,
              Nat.mod_eq_of_lt hc]
          · exfalso
            apply hcu
            rw [hAa, Nat.mul_one] at hqA
            rw [hcc, Nat.mul_one] at hqc
            rw [hqA, hqc, hrmd]
        · show (u + D) % D = u
          rw [show u + D = u + 1 * D by ring, Nat.add_mul_mod_self_right,
            Nat.mod_eq_of_lt huD]
  rw [hS, hS'] at hcard
  unfold Q
  rw [hD] at hcard
  exact hcard

/-- **The exact low-bit count.** `Q_l(c)` is `2` for even `c < 2^l` and `0`
for odd `c`: `t ↦ t² + t` is 2-to-1 onto the even residues mod `2^l`. -/
theorem Q_count (l c : ℕ) (hl : 1 ≤ l) (hc : c < 2 ^ l) :
    Q l c = if c % 2 = 0 then 2 else 0 := by
  induction l using Nat.strong_induction_on generalizing c with
  | _ l ih =>
    rcases Nat.lt_or_ge l 2 with hlt | hge
    · have hl1 : l = 1 := by omega
      subst hl1
      have hc2 : c = 0 ∨ c = 1 := by omega
      rcases hc2 with rfl | rfl <;> decide
    · have h := Q_succ (l := l) (c := c) hge hc
      have hc' : c % 2 ^ (l - 1) < 2 ^ (l - 1) := Nat.mod_lt _ (Nat.two_pow_pos _)
      rw [h, ih (l - 1) (by omega) (c % 2 ^ (l - 1)) (by omega) hc']
      have hpar : (c % 2 ^ (l - 1)) % 2 = c % 2 := by
        rw [Nat.mod_mod_of_dvd]
        exact dvd_pow_self 2 (by omega)
      rw [hpar]

/-! ## 2. The model statement: the D4 cube -/

/-- The carry-free collapse (as in `D4Dispatch.d4_quadratic_congr`). -/
theorem d4_collapse {b t : ℕ} (hb : 2 ≤ b) :
    (2 ^ (b - 1) + t) * (2 ^ (b - 1) + t)
      ≡ t * t + t + 2 ^ (b - 2) [MOD 2 ^ b - 1] := by
  have hb1 : 1 < b := by omega
  have hsplit : (2 ^ (b - 1) + t) * (2 ^ (b - 1) + t)
      = 2 ^ (b - 1) * 2 ^ (b - 1) + t * 2 ^ b + t * t := by
    have h2 : 2 * (t * 2 ^ (b - 1)) = t * 2 ^ b := by
      have hsplit2 : 2 ^ (b - 1) * 2 ^ 1 = 2 ^ b := by
        rw [← Nat.pow_add]
        congr 1
        omega
      calc 2 * (t * 2 ^ (b - 1))
          = t * (2 ^ (b - 1) * 2 ^ 1) := by rw [Nat.pow_one 2]; ring
        _ = t * 2 ^ b := by rw [hsplit2]
    have hexpand : (2 ^ (b - 1) + t) * (2 ^ (b - 1) + t)
        = 2 ^ (b - 1) * 2 ^ (b - 1) + 2 * (t * 2 ^ (b - 1)) + t * t := by ring
    rw [hexpand, h2]
  have hpow : Nat.ModEq (2 ^ b - 1) (2 ^ b) 1 := by
    have hp1 : 1 < 2 ^ b - 1 := by
      have h4 : (4 : ℕ) ≤ 2 ^ b := by
        have h := Nat.pow_le_pow_right (show (0 : ℕ) < 2 by norm_num) (show 2 ≤ b by omega)
        have h2 : (2 : ℕ) ^ 2 = 4 := by norm_num
        omega
      omega
    rw [Nat.ModEq, Nat.mod_eq_of_lt hp1]
    have h : 2 ^ b - 1 + 1 = 2 ^ b := by omega
    calc (2 ^ b) % (2 ^ b - 1) = ((2 ^ b - 1) + 1) % (2 ^ b - 1) := by rw [h]
      _ = 1 % (2 ^ b - 1) := by rw [Nat.add_mod_left]
      _ = 1 := Nat.mod_eq_of_lt hp1
  have hterm1 : 2 ^ (b - 1) * 2 ^ (b - 1) ≡ 2 ^ (b - 2) [MOD 2 ^ b - 1] := by
    have hsplit3 : 2 ^ (b - 1) * 2 ^ (b - 1) = 2 ^ (b - 2) * 2 ^ b := by
      rw [← Nat.pow_add, ← Nat.pow_add]
      congr 1
      omega
    rw [hsplit3]
    have h := Nat.ModEq.mul_left (2 ^ (b - 2)) hpow
    rw [Nat.mul_one (2 ^ (b - 2))] at h
    exact h
  have hterm2 : t * 2 ^ b ≡ t [MOD 2 ^ b - 1] := by
    have h := Nat.ModEq.mul_left t hpow
    rw [Nat.mul_one t] at h
    exact h
  rw [hsplit, Nat.add_assoc]
  have hsum := hterm1.add (hterm2.add (Nat.ModEq.refl (n := 2 ^ b - 1) (t * t)))
  rw [show t * t + t + 2 ^ (b - 2) = 2 ^ (b - 2) + (t + t * t) by omega]
  exact hsum

/-- `z = x² mod p` on the D4 cube, without a wrap. -/
theorem d4_z {b t : ℕ} (hb : 2 ≤ b)
    (hP : 2 ^ (b - 2) + (t * t + t) < 2 ^ b - 1) :
    ((2 ^ (b - 1) + t) * (2 ^ (b - 1) + t)) % (2 ^ b - 1) = 2 ^ (b - 2) + (t * t + t) := by
  have hcong := d4_collapse (b := b) (t := t) hb
  rw [Nat.ModEq] at hcong
  rw [show t * t + t + 2 ^ (b - 2) = 2 ^ (b - 2) + (t * t + t) by omega,
    Nat.mod_eq_of_lt hP] at hcong
  exact hcong

/-- **The D4 fibre.**  On the cube `t < 2^l` with no wrap, the fibre of the
low-`l` pattern `c` of `z = x² mod p` is exactly `Q_l(c)`. -/
theorem d4_fibre {b l c : ℕ} (hb : 3 ≤ b) (hlb : l ≤ b - 2)
    (hT : 2 ^ (b - 2) + ((2 ^ l - 1) * (2 ^ l - 1) + (2 ^ l - 1)) < 2 ^ b - 1) :
    ((Finset.range (2 ^ l)).filter (fun t =>
        ((((2 ^ (b - 1) + t) * (2 ^ (b - 1) + t)) % (2 ^ b - 1)) % 2 ^ l) = c)).card
      = Q l c := by
  unfold Q
  congr 1
  apply Finset.filter_congr
  intro t ht
  have htl : t < 2 ^ l := Finset.mem_range.mp ht
  have hP : 2 ^ (b - 2) + (t * t + t) < 2 ^ b - 1 := by
    have ht' : t ≤ 2 ^ l - 1 := by omega
    have hmul : t * t ≤ (2 ^ l - 1) * (2 ^ l - 1) := Nat.mul_le_mul ht' ht'
    omega
  rw [d4_z (by omega) hP]
  have hdiv : 2 ^ (b - 2) = 2 ^ l * 2 ^ (b - 2 - l) := by
    rw [← Nat.pow_add]
    congr 1
    omega
  rw [add_comm (2 ^ (b - 2)) (t * t + t), hdiv, Nat.add_mul_mod_self_left]

/-- **The D4 count.**  The low-`l` fibre is `2` for an even pattern and `0`
for an odd one: exactly twice the uniform `1`, for every `l`. -/
theorem d4_count {b l c : ℕ} (hb : 3 ≤ b) (hl : 1 ≤ l) (hlb : l ≤ b - 2) (hc : c < 2 ^ l)
    (hT : 2 ^ (b - 2) + ((2 ^ l - 1) * (2 ^ l - 1) + (2 ^ l - 1)) < 2 ^ b - 1) :
    ((Finset.range (2 ^ l)).filter (fun t =>
        ((((2 ^ (b - 1) + t) * (2 ^ (b - 1) + t)) % (2 ^ b - 1)) % 2 ^ l) = c)).card
      = if c % 2 = 0 then 2 else 0 := by
  rw [d4_fibre (l := l) hb hlb hT, Q_count l c hl hc]

/-! ## 3. Toys -/

theorem toy_Q4_zero : Q 4 0 = 2 := by decide

theorem toy_Q4_one : Q 4 1 = 0 := by decide

theorem toy_Q4_two : Q 4 2 = 2 := by decide

/-- `p = 63 = 2^6 − 1`, `l = 2`: the cube `t < 4`, `z = 16 + t + t²`
(`16, 18, 22, 28`), the low-2-bit classes `0, 2, 2, 0`. -/
theorem toy_p63 :
    (2 ^ (6 - 2) + ((2 ^ 2 - 1) * (2 ^ 2 - 1) + (2 ^ 2 - 1)) < 2 ^ 6 - 1)
    ∧ ((Finset.range (2 ^ 2)).filter (fun t =>
        ((((2 ^ (6 - 1) + t) * (2 ^ (6 - 1) + t)) % (2 ^ 6 - 1)) % 2 ^ 2) = 0)).card = 2
    ∧ ((Finset.range (2 ^ 2)).filter (fun t =>
        ((((2 ^ (6 - 1) + t) * (2 ^ (6 - 1) + t)) % (2 ^ 6 - 1)) % 2 ^ 2) = 1)).card = 0 := by
  refine ⟨by norm_num, ?_, ?_⟩
  · exact d4_count (b := 6) (l := 2) (c := 0) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num)
  · exact d4_count (b := 6) (l := 2) (c := 1) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num)

/-- `p = 127 = 2^7 − 1`, `l = 3`: the cube `t < 8`, the low-3-bit classes
`0,2,6,4,4,6,2,0`, so `c = 0` has fibre `2` and `c = 5` (odd) has `0`. -/
theorem toy_p127 :
    ((Finset.range (2 ^ 3)).filter (fun t =>
        ((((2 ^ (7 - 1) + t) * (2 ^ (7 - 1) + t)) % (2 ^ 7 - 1)) % 2 ^ 3) = 0)).card = 2
    ∧ ((Finset.range (2 ^ 3)).filter (fun t =>
        ((((2 ^ (7 - 1) + t) * (2 ^ (7 - 1) + t)) % (2 ^ 7 - 1)) % 2 ^ 3) = 5)).card = 0 := by
  constructor
  · exact d4_count (b := 7) (l := 3) (c := 0) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num)
  · exact d4_count (b := 7) (l := 3) (c := 5) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num) (by norm_num)

end D4Fibre
