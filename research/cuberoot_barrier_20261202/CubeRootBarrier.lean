/-
  Arithmetic of the cube-root barrier (Mathlib).
  Index calculus: |FB| = r^{1/m}, total = |FB| * T, so a cube-root total needs
  T = r^{1/3 - 1/m}.  The treewidth floor gives T >= r^{1/4}; the two are
  compatible exactly when m >= 12.  Multi-target: with N = r^{1/3} targets the
  shared table is sqrt(N r) = r^{2/3} and the per-target walk is r^{1/3}.
-/

import Mathlib

open Real

namespace CubeRootBarrier

/-- The index-calculus split: `r^{1/m} * r^{1/3 - 1/m} = r^{1/3}`. -/
theorem ic_split (r : ℝ) (hr : 0 < r) (m : ℕ) (hm : 0 < m) :
    r ^ ((1 : ℝ) / m) * r ^ ((1 : ℝ) / 3 - 1 / m) = r ^ ((1 : ℝ) / 3) := by
  rw [← Real.rpow_add hr]
  congr 1
  have hm' : (m : ℝ) ≠ 0 := by exact_mod_cast (Nat.pos_iff_ne_zero.mp hm)
  field_simp
  ring

/-- The floor and the budget are compatible exactly when `m >= 12`:
`1/4 <= 1/3 - 1/m  ↔  12 <= m`. -/
theorem window (m : Nat) (hm : 0 < m) :
    (1 : ℝ) / 4 ≤ (1 : ℝ) / 3 - 1 / m ↔ 12 ≤ m := by
  have hm' : (0 : ℝ) < m := by exact_mod_cast hm
  have h1 : (1 : ℝ) / 3 - 1 / m = ((m : ℝ) - 3) / (3 * m) := by
    field_simp
  rw [h1, le_div_iff₀ (by positivity : (0 : ℝ) < 3 * m)]
  constructor
  · intro h
    by_contra hlt
    have hlt' : (m : ℝ) < 12 := by exact_mod_cast lt_of_not_ge hlt
    nlinarith
  · intro h
    have h' : (12 : ℝ) ≤ m := by exact_mod_cast h
    nlinarith

/-- Multi-target: with `N = r^{1/3}` targets the shared table is
`sqrt(N r) = r^{2/3}`, and the per-target walk is `r / r^{2/3} = r^{1/3}`. -/
theorem multi_target (r : ℝ) (hr : 0 < r) :
    Real.sqrt (r ^ ((1 : ℝ) / 3) * r) = r ^ ((2 : ℝ) / 3) ∧
      r / r ^ ((2 : ℝ) / 3) = r ^ ((1 : ℝ) / 3) := by
  constructor
  · have hmul : r ^ ((1 : ℝ) / 3) * r = r ^ ((1 : ℝ) / 3 + 1) := by
      rw [Real.rpow_add hr, Real.rpow_one]
    rw [hmul, show (1 : ℝ) / 3 + 1 = 4 / 3 by norm_num, Real.sqrt_eq_rpow,
      ← Real.rpow_mul (le_of_lt hr)]
    congr 1
    norm_num
  · have hsub : r / r ^ ((2 : ℝ) / 3) = r ^ (1 - 2 / 3 : ℝ) := by
      rw [Real.rpow_sub hr, Real.rpow_one]
    rw [hsub]
    congr 1
    norm_num

/-- AM-GM: `2 sqrt(S r) <= S + r`. -/
theorem advice_amgm (S r : ℝ) (hS : 0 < S) (hr : 0 < r) :
    2 * Real.sqrt (S * r) ≤ S + r := by
  have hmul : Real.sqrt (S * r) = Real.sqrt S * Real.sqrt r := by
    rw [Real.sqrt_mul (le_of_lt hS)]
  have hS2 : Real.sqrt S ^ 2 = S := Real.sq_sqrt (le_of_lt hS)
  have hr2 : Real.sqrt r ^ 2 = r := Real.sq_sqrt (le_of_lt hr)
  have hnn : 0 ≤ (Real.sqrt S - Real.sqrt r) ^ 2 := sq_nonneg _
  nlinarith

/-- Without advice, building an `S`-point table and walking costs at least
`2 sqrt r`: `S + r/S >= 2 sqrt r`. -/
theorem advice_bound (S r : ℝ) (hS : 0 < S) (hr : 0 < r) :
    2 * Real.sqrt r ≤ S + r / S := by
  have h := advice_amgm S (r / S) hS (div_pos hr hS)
  have hmul : S * (r / S) = r := by
    field_simp
  rwa [hmul] at h

/-- Door 2: affine-shift targets collide trivially —
`(Q + t1 • P) - (Q + t2 • P) = (t1 - t2) • P`. -/
theorem door2_shift {G : Type*} [AddCommGroup G] (P Q : G) (t1 t2 : ℤ) :
    (Q + t1 • P) - (Q + t2 • P) = (t1 - t2) • P := by
  rw [sub_smul]
  abel

/-! ## 3-torsion, 3-isogenies, and ℓ-descent -/

/-- A group of prime order `r ≠ 3` has no nontrivial 3-torsion: if `g^3 = 1`
then `g = 1`.  Applied to `G = E(F_p)` with `#E(F_p) = r` this says the
rational 3-torsion is trivial. -/
theorem torsion3_trivial {G : Type*} [Group G] [Fintype G]
    {r : ℕ} (hG : Fintype.card G = r) (hr : Nat.Prime r) (h3 : r ≠ 3)
    {g : G} (hg : g ^ 3 = 1) : g = 1 := by
  have h1 : orderOf g ∣ 3 := orderOf_dvd_of_pow_eq_one hg
  have h2 : orderOf g ∣ r := by
    have := orderOf_dvd_card (x := g)
    rwa [hG] at this
  have hcop : Nat.Coprime 3 r := by
    rw [Nat.Prime.coprime_iff_not_dvd (by norm_num : Nat.Prime 3)]
    intro hdvd
    have := hr.eq_one_or_self_of_dvd 3 hdvd
    omega
  have hgcd : Nat.gcd 3 r = 1 := Nat.coprime_iff_gcd_eq_one.mp hcop
  have hdvd1 : orderOf g ∣ 1 := by
    have := Nat.dvd_gcd h1 h2
    rwa [hgcd] at this
  exact orderOf_eq_one_iff.mp (Nat.dvd_one.mp hdvd1)

/-- A degree-3 isogeny is injective on a prime-order group: its kernel
consists of 3-torsion (`x^3 = 1`), and there is none. -/
theorem injective_of_ker_pow_three {G H : Type*} [Group G] [Group H] [Fintype G]
    {r : ℕ} (hG : Fintype.card G = r) (hr : Nat.Prime r) (h3 : r ≠ 3)
    (φ : G →* H) (hker : ∀ x : G, φ x = 1 → x ^ 3 = 1) :
    Function.Injective φ := by
  intro x y hxy
  have h1 : φ (x * y⁻¹) = 1 := by
    simp [map_mul, map_inv, hxy]
  have h2 : x * y⁻¹ = 1 := torsion3_trivial hG hr h3 (hker _ h1)
  exact mul_inv_eq_one.mp h2

/-- ℓ-descent cannot reveal the `r`-residue when `ℓ` and `r` are coprime:
every residue mod `ℓ` is compatible with every residue mod `r`. -/
theorem descent_no_digit (l r : ℕ) (h : l.Coprime r) (a b : ℕ) :
    ∃ k : ℕ, k ≡ a [MOD l] ∧ k ≡ b [MOD r] :=
  ⟨(Nat.chineseRemainder h a b).1, (Nat.chineseRemainder h a b).2.1,
    (Nat.chineseRemainder h a b).2.2⟩

/-- The same independence in `ZMod`: for every pair of residues there is an
integer `k` realizing both.  So even a free oracle for `k mod ℓ` (every
`ℓ ∤ r`) says nothing about `k mod r`. -/
theorem descent_no_digit_zmod (l r : ℕ) [NeZero l] [NeZero r] (h : l.Coprime r)
    (a : ZMod l) (b : ZMod r) :
    ∃ k : ℕ, (k : ZMod l) = a ∧ (k : ZMod r) = b := by
  obtain ⟨k, hk1, hk2⟩ := descent_no_digit l r h a.val b.val
  refine ⟨k, ?_, ?_⟩
  · rw [← ZMod.natCast_zmod_val a, ZMod.natCast_eq_natCast_iff]
    exact hk1
  · rw [← ZMod.natCast_zmod_val b, ZMod.natCast_eq_natCast_iff]
    exact hk2

/-- A prime-order group has no nontrivial quotient of smaller size: every
homomorphism to a group of cardinality `< r` is trivial.  This is the
no-quotient barrier behind k-tree/birthday algorithms. -/
theorem no_small_quotient {G H : Type*} [Group G] [Group H] [Fintype G] [Fintype H]
    {r : ℕ} (hG : Fintype.card G = r) (hr : Nat.Prime r) (hH : Fintype.card H < r)
    (φ : G →* H) : φ = 1 := by
  ext g
  have hg : orderOf g ∣ r := by
    have := orderOf_dvd_card (x := g)
    rwa [hG] at this
  rcases hr.eq_one_or_self_of_dvd (orderOf g) hg with h1 | hr'
  · rw [orderOf_eq_one_iff] at h1
    simp [h1]
  · have hmap : orderOf (φ g) ∣ orderOf g := orderOf_map_dvd φ g
    rw [hr'] at hmap
    rcases hr.eq_one_or_self_of_dvd (orderOf (φ g)) hmap with h2 | h2
    · rw [orderOf_eq_one_iff] at h2
      exact h2
    · exfalso
      have hdvdH : orderOf (φ g) ∣ Fintype.card H := orderOf_dvd_card
      rw [h2] at hdvdH
      have hpos : 0 < Fintype.card H := Fintype.card_pos
      have hle : r ≤ Fintype.card H := Nat.le_of_dvd hpos hdvdH
      omega

end CubeRootBarrier
