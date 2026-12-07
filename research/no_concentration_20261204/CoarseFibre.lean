/-
  CoarseFibre.lean — in the coarse regime the fibre is a lattice count for the
  integer product.

  Setting (README section 1 of `research/no_concentration_20261204`): `p` an odd
  prime, a subcube `x = x_f + u`, `y = y_f + v` with `u ∈ U`, `v ∈ V`, the
  pattern the low `l` bits of `z = x * y % p`.

  The *coarse regime* is: every free bit of both operands lies at a position
  at least `l`, i.e. `2 ^ l ∣ u` for all `u ∈ U` and `2 ^ l ∣ v` for all
  `v ∈ V`. Then `x * y ≡ x_f * y_f (mod 2 ^ l)` on the whole cube, so with
  `q = x * y / p`

      z = x * y - q * p   gives   (z : ZMod (2 ^ l)) = x_f * y_f - q * p,

  and `p` is a unit of `ZMod (2 ^ l)`. So the pattern `z % 2 ^ l = c` is a
  condition on the quotient alone:

      z % 2 ^ l = c  ↔  (q : ZMod (2 ^ l)) = (x_f * y_f - c) * p ⁻¹ =: r,

  that is, `q ≡ r (mod 2 ^ l)`, that is, the integer product lies in one of
  the strips of width `p` that occur every `2 ^ l`-th time:

      ∃ t, (r + t * 2 ^ l) * p ≤ x * y < (r + t * 2 ^ l + 1) * p.

  So the fibre of `c` is the number of cube points whose product lies in that
  union of hyperbolic strips. This is the form in which the excess of the fibre
  has a mechanism (README of `research/fibre_bilinear_20261206`): a bilinear
  function `E(u, v) = g * u * v - a * u - b * v + c₀` that is congruent to
  `x * y` modulo `2 ^ l * p` has a critical point at `(b / g, a / g)` once its
  coefficients are reduced, and the strip holding the critical value collects a
  hyperbolic neighbourhood of it. The size of that neighbourhood is `p / g`.

  Proved here:

    * `isUnit_of_odd` — an odd `p` is a unit of `ZMod (2 ^ l)` (`l > 0`).
    * `pattern_iff_quotient` — in the coarse regime the pattern is a condition
      on `q = x * y / p` alone, modulo `2 ^ l`.
    * `pattern_iff_strip` — the same, as a condition on the integer product:
      it lies in one of the strips above.
    * `fibre_eq_strip_count` — the fibre of `c` on `U ×ˢ V` equals the number
      of points of `U ×ˢ V` whose product lies in a strip.
    * `toy_*` — on `p = 7`, one pattern bit, `x ∈ {2, 4}`, `y ∈ {4, 6}`: the
      products are `8, 12, 16, 24`, the quotients `1, 1, 2, 3`, `r = 1`, and
      the pattern `1` selects the three points with an odd quotient on both
      sides of the identity.

  What this does not show: any bound on the strip count. The reduction is an
  identity; the no-concentration lemma is a bound on its right-hand side.

  Standalone (imports Mathlib only). Audit: coarse_fibre_audit.log (standard
  three axioms, no `sorryAx`).
-/

import Mathlib

open Classical

namespace CoarseFibre

section Unit

/-- An odd `p` is a unit of `ZMod (2 ^ l)`. -/
theorem isUnit_of_odd {p l : ℕ} (hl : 0 < l) (hp : p % 2 = 1) :
    IsUnit (p : ZMod (2 ^ l)) := by
  rw [ZMod.isUnit_iff_coprime, Nat.coprime_pow_right_iff hl, Nat.coprime_comm,
    Nat.Prime.coprime_iff_not_dvd Nat.prime_two, Nat.dvd_iff_mod_eq_zero]
  omega

end Unit

section Main

variable {p l x_f y_f u v c : ℕ}

/-- **In the coarse regime the pattern is a condition on the quotient alone.**
With `q = x * y / p`: `z % 2 ^ l = c` holds exactly when `(q : ZMod (2 ^ l)) = r`,
for `r = (x_f * y_f - c) * p ⁻¹`. -/
theorem pattern_iff_quotient (hp : p % 2 = 1) (hl : 0 < l)
    (hu : u % 2 ^ l = 0) (hv : v % 2 ^ l = 0) (hc : c < 2 ^ l) (r : ℕ)
    (hr : (r : ZMod (2 ^ l)) = ((x_f * y_f : ZMod (2 ^ l)) - c) * (p : ZMod (2 ^ l)) ⁻¹) :
    (((x_f + u) * (y_f + v)) % p) % 2 ^ l = c ↔
      (((((x_f + u) * (y_f + v)) / p : ℕ) : ZMod (2 ^ l)) = (r : ZMod (2 ^ l))) := by
  have hp0 : 0 < p := by omega
  obtain ⟨P, hP⟩ : IsUnit (p : ZMod (2 ^ l)) := isUnit_of_odd hl hp
  have hpi : (p : ZMod (2 ^ l)) * ((p : ZMod (2 ^ l)) ⁻¹) = 1 := ZMod.mul_inv_of_unit _ ⟨P, hP⟩
  -- the division identity, cast into `ZMod (2 ^ l)`, with the free parts vanishing
  have hz : (p : ZMod (2 ^ l)) * ((((x_f + u) * (y_f + v)) / p : ℕ) : ZMod (2 ^ l)) +
      ((((x_f + u) * (y_f + v)) % p : ℕ) : ZMod (2 ^ l)) = ((x_f * y_f : ℕ) : ZMod (2 ^ l)) := by
    have hdm : p * ((x_f + u) * (y_f + v) / p) + (x_f + u) * (y_f + v) % p =
        (x_f + u) * (y_f + v) := Nat.div_add_mod _ _
    rw [← Nat.cast_mul, ← Nat.cast_add, hdm]
    push_cast
    rw [(ZMod.natCast_eq_zero_iff u (2 ^ l)).2 (Nat.dvd_of_mod_eq_zero hu),
      (ZMod.natCast_eq_zero_iff v (2 ^ l)).2 (Nat.dvd_of_mod_eq_zero hv)]
    ring
  have hpr : (p : ZMod (2 ^ l)) * (r : ZMod (2 ^ l)) = ((x_f * y_f : ℕ) : ZMod (2 ^ l)) - c := by
    rw [hr, mul_comm ((x_f * y_f : ZMod (2 ^ l)) - c) ((p : ZMod (2 ^ l)) ⁻¹),
      ← mul_assoc, hpi, one_mul, Nat.cast_mul]
  have cast_eq : ((((x_f + u) * (y_f + v)) % p : ℕ) : ZMod (2 ^ l)) = c ↔
      ((x_f + u) * (y_f + v)) % p % 2 ^ l = c := by
    rw [ZMod.natCast_eq_natCast_iff', Nat.mod_eq_of_lt hc]
  rw [← cast_eq]
  constructor
  · -- `z = c` turns the division identity into `p * q = x_f * y_f - c = p * r`
    intro h
    apply IsUnit.mul_left_cancel ⟨P, hP⟩
    have hq : (p : ZMod (2 ^ l)) * ((((x_f + u) * (y_f + v)) / p : ℕ) : ZMod (2 ^ l)) =
        ((x_f * y_f : ℕ) : ZMod (2 ^ l)) - c := by
      rw [eq_sub_iff_add_eq, ← h]
      exact hz
    rw [hq, ← hpr]
  · -- `q = r` turns it into `z = x_f * y_f - p * r = x_f * y_f - (x_f * y_f - c)`
    intro h
    have hqz : ((((x_f + u) * (y_f + v)) % p : ℕ) : ZMod (2 ^ l)) =
        ((x_f * y_f : ℕ) : ZMod (2 ^ l)) -
          (p : ZMod (2 ^ l)) * ((((x_f + u) * (y_f + v)) / p : ℕ) : ZMod (2 ^ l)) := by
      rw [eq_sub_iff_add_eq, add_comm]
      exact hz
    rw [hqz, h, hpr]
    ring

/-- **The same, as a condition on the integer product.** `z % 2 ^ l = c` holds
exactly when `x * y` lies in one of the strips `[(r + t * 2 ^ l) p, (r + t * 2 ^ l + 1) p)`. -/
theorem pattern_iff_strip (hp : p % 2 = 1) (hl : 0 < l)
    (hu : u % 2 ^ l = 0) (hv : v % 2 ^ l = 0) (hc : c < 2 ^ l) (r : ℕ) (hr2 : r < 2 ^ l)
    (hr : (r : ZMod (2 ^ l)) = ((x_f * y_f : ZMod (2 ^ l)) - c) * (p : ZMod (2 ^ l)) ⁻¹) :
    (((x_f + u) * (y_f + v)) % p) % 2 ^ l = c ↔
      ∃ t, (r + t * 2 ^ l) * p ≤ (x_f + u) * (y_f + v) ∧
        (x_f + u) * (y_f + v) < (r + t * 2 ^ l + 1) * p := by
  have hp0 : 0 < p := by omega
  have hpos : 0 < 2 ^ l := Nat.two_pow_pos l
  rw [pattern_iff_quotient hp hl hu hv hc r hr]
  constructor
  · -- `q ≡ r (mod 2 ^ l)` with `q % 2 ^ l`, `r` below `2 ^ l` … so `q = r + t * 2 ^ l`
    intro h
    have h1 : ((x_f + u) * (y_f + v)) / p % 2 ^ l = r % 2 ^ l := by
      rw [ZMod.natCast_eq_natCast_iff] at h
      exact h
    have hq : ((x_f + u) * (y_f + v)) / p % 2 ^ l = r := by
      rw [Nat.mod_eq_of_lt hr2] at h1
      exact h1
    have hK : r + ((x_f + u) * (y_f + v)) / p / 2 ^ l * 2 ^ l = (x_f + u) * (y_f + v) / p := by
      rw [← hq, Nat.add_comm]
      exact Nat.div_add_mod' (((x_f + u) * (y_f + v)) / p) (2 ^ l)
    refine ⟨((x_f + u) * (y_f + v)) / p / 2 ^ l, ?_, ?_⟩
    · have e1 : (r + ((x_f + u) * (y_f + v)) / p / 2 ^ l * 2 ^ l) * p =
          p * ((x_f + u) * (y_f + v) / p) := by rw [hK]; ring
      rw [e1]
      exact Nat.mul_div_le _ _
    · have e2 : (r + ((x_f + u) * (y_f + v)) / p / 2 ^ l * 2 ^ l + 1) * p =
          p * ((x_f + u) * (y_f + v) / p) + p := by rw [hK]; ring
      have hd : p * ((x_f + u) * (y_f + v) / p) + (x_f + u) * (y_f + v) % p =
          (x_f + u) * (y_f + v) := Nat.div_add_mod _ _
      have hlt : (x_f + u) * (y_f + v) % p < p := Nat.mod_lt _ hp0
      rw [e2]
      omega
  · -- the strip pins the quotient: `p * K ≤ x * y < p * K + p` forces `x * y / p = K`
    rintro ⟨t, hle, hlt⟩
    have hdm : p * ((x_f + u) * (y_f + v) / p) + (x_f + u) * (y_f + v) % p =
        (x_f + u) * (y_f + v) := Nat.div_add_mod _ _
    have hmod : (x_f + u) * (y_f + v) % p < p := Nat.mod_lt _ hp0
    have e2 : p * (r + t * 2 ^ l + 1) = p * (r + t * 2 ^ l) + p := by ring
    rw [Nat.mul_comm (r + t * 2 ^ l) p] at hle
    rw [Nat.mul_comm (r + t * 2 ^ l + 1) p] at hlt
    have key : (x_f + u) * (y_f + v) / p = r + t * 2 ^ l := by
      by_contra hne
      rcases lt_or_gt_of_ne hne with h | h
      · obtain ⟨j, hj⟩ := Nat.exists_eq_add_of_lt h
        have e : p * (r + t * 2 ^ l) = p * ((x_f + u) * (y_f + v) / p) + p * (j + 1) := by
          rw [hj]
          ring
        have hpj : p ≤ p * (j + 1) := Nat.le_mul_of_pos_right p (Nat.succ_pos j)
        omega
      · obtain ⟨j, hj⟩ := Nat.exists_eq_add_of_lt h
        have e : p * ((x_f + u) * (y_f + v) / p) = p * (r + t * 2 ^ l) + p * (j + 1) := by
          rw [hj]
          ring
        have hpj : p ≤ p * (j + 1) := Nat.le_mul_of_pos_right p (Nat.succ_pos j)
        omega
    rw [key]
    rw [Nat.cast_add, Nat.cast_mul, ZMod.natCast_self]
    ring

/-- **The fibre is a strip count.** For the cube `U ×ˢ V` in the coarse regime,
the number of points with pattern `c` equals the number of points whose integer
product lies in one of the strips `[(r + t 2 ^ l) p, (r + t 2 ^ l + 1) p)`. -/
theorem fibre_eq_strip_count (p l x_f y_f c : ℕ) (hp : p % 2 = 1) (hl : 0 < l)
    (hc : c < 2 ^ l) (U V : Finset ℕ) (hU : ∀ u ∈ U, u % 2 ^ l = 0)
    (hV : ∀ v ∈ V, v % 2 ^ l = 0) (r : ℕ) (hr2 : r < 2 ^ l)
    (hr : (r : ZMod (2 ^ l)) = ((x_f * y_f : ZMod (2 ^ l)) - c) * (p : ZMod (2 ^ l)) ⁻¹) :
    ((U ×ˢ V).filter (fun q : ℕ × ℕ =>
        ((x_f + q.1) * (y_f + q.2)) % p % 2 ^ l = c)).card =
      ((U ×ˢ V).filter (fun q : ℕ × ℕ =>
        ∃ t, (r + t * 2 ^ l) * p ≤ (x_f + q.1) * (y_f + q.2) ∧
          (x_f + q.1) * (y_f + q.2) < (r + t * 2 ^ l + 1) * p)).card := by
  have h : (U ×ˢ V).filter (fun q : ℕ × ℕ =>
        ((x_f + q.1) * (y_f + q.2)) % p % 2 ^ l = c) =
      (U ×ˢ V).filter (fun q : ℕ × ℕ =>
        ∃ t, (r + t * 2 ^ l) * p ≤ (x_f + q.1) * (y_f + q.2) ∧
          (x_f + q.1) * (y_f + q.2) < (r + t * 2 ^ l + 1) * p) := by
    ext q
    simp only [Finset.mem_filter, Finset.mem_product]
    constructor
    · rintro ⟨⟨h1, h2⟩, h3⟩
      exact ⟨⟨h1, h2⟩, (pattern_iff_strip hp hl (hU q.1 h1) (hV q.2 h2) hc r hr2 hr).1 h3⟩
    · rintro ⟨⟨h1, h2⟩, h3⟩
      exact ⟨⟨h1, h2⟩, (pattern_iff_strip hp hl (hU q.1 h1) (hV q.2 h2) hc r hr2 hr).2 h3⟩
  rw [h]

end Main

section Toy

/-- Toy instantiation of the process rule (README sections 14 and 15): the
hypotheses of `pattern_iff_strip` hold at every point of the cube
`p = 7`, `x ∈ {2, 4}`, `y ∈ {4, 6}`, with `r = 1`. -/
theorem toy_pointwise (q : ℕ × ℕ) (h1 : q.1 ∈ ({0, 2} : Finset ℕ))
    (h2 : q.2 ∈ ({0, 2} : Finset ℕ)) :
    ((2 + q.1) * (4 + q.2)) % 7 % 2 ^ 1 = 1 ↔
      ∃ t, (1 + t * 2 ^ 1) * 7 ≤ (2 + q.1) * (4 + q.2) ∧
        (2 + q.1) * (4 + q.2) < (1 + t * 2 ^ 1 + 1) * 7 := by
  simp only [Finset.mem_insert, Finset.mem_singleton] at h1 h2
  rcases h1 with h1 | h1 <;> rcases h2 with h2 | h2 <;> rw [h1, h2]
  · exact pattern_iff_strip (by decide) (by decide) (by decide) (by decide) (by decide)
      1 (by decide) (by decide)
  · exact pattern_iff_strip (by decide) (by decide) (by decide) (by decide) (by decide)
      1 (by decide) (by decide)
  · exact pattern_iff_strip (by decide) (by decide) (by decide) (by decide) (by decide)
      1 (by decide) (by decide)
  · exact pattern_iff_strip (by decide) (by decide) (by decide) (by decide) (by decide)
      1 (by decide) (by decide)

/-- The fibre of the pattern `1` on the toy cube: the three points with an odd
quotient, `(0,0)`, `(0,2)`, `(2,2)` (products `8`, `12`, `24`). -/
theorem toy_fibre :
    (({0, 2} : Finset ℕ) ×ˢ ({0, 2} : Finset ℕ)).filter (fun q : ℕ × ℕ =>
      ((2 + q.1) * (4 + q.2)) % 7 % 2 ^ 1 = 1) = {(0, 0), (0, 2), (2, 2)} := by
  decide

/-- The strip side of `fibre_eq_strip_count` on the toy cube has three points. -/
theorem toy_strip_count :
    ((({0, 2} : Finset ℕ) ×ˢ ({0, 2} : Finset ℕ)).filter (fun q : ℕ × ℕ =>
      ∃ t, (1 + t * 2 ^ 1) * 7 ≤ (2 + q.1) * (4 + q.2) ∧
        (2 + q.1) * (4 + q.2) < (1 + t * 2 ^ 1 + 1) * 7)).card = 3 := by
  have h := fibre_eq_strip_count 7 1 2 4 1 (by decide) (by decide) (by decide)
    ({0, 2} : Finset ℕ) ({0, 2} : Finset ℕ)
    (fun u hu => by simp only [Finset.mem_insert, Finset.mem_singleton] at hu; omega)
    (fun v hv => by simp only [Finset.mem_insert, Finset.mem_singleton] at hv; omega)
    1 (by decide) (by decide)
  rw [← h, toy_fibre]
  decide

end Toy

end CoarseFibre
