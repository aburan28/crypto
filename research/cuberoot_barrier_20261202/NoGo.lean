/-
  NoGo.lean — machine-checked core of the cube-root barrier campaign.

  One theorem (or small block) per technique class, cross-referenced to the
  measurement/argument that closes the class.  This file is self-contained and
  compiles against Mathlib; the axiom audit is run separately.

  Class -> theorem map
  --------------------
  1. index-calculus accounting      : ic_split, window
  2. treewidth / b/4 cap            : min_le_half, fooling_witness,
                                      support_witness, support_combine,
                                      rectangle_core, rank_cap
  3. multi-target walk              : door2_shift
  4. advice-free tradeoff           : advice_amgm, advice_bound
  5. k-tree / birthday (no quotient): no_small_quotient
  6. 3-torsion / 3-isogeny / descent: torsion3_trivial,
                                      injective_of_ker_pow_three,
                                      descent_no_digit, descent_no_digit_zmod
  7. p-adic / formal group          : not_mem_kernel_of_prime_order
  8. theta / trilinear              : covered by the b/4 cap (min_le_half)
                                      plus the informal degree argument in
                                      THETA.md
  9. covers / Prym                  : no Lean core; transfer search (prior
                                      campaign, PRs #3558/#3560/#3561)
 10. MOV / small characteristic     : scope exclusion (special curves only)
 11. quantum BHT                    : scope exclusion (classical only)

  The measurements and the full written arguments are in BARRIER.md, DOORS.md,
  TORSION3.md, THETA.md, CLOSURES.md and NO_GO.md in this directory.
-/

import Mathlib

open Real

namespace NoGo

/-! ## 1. Index-calculus accounting -/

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

/-! ## 2. Treewidth / b/4 cap -/

/-- The input split caps the smaller side: `2 * min a b <= B` whenever
`a + b <= B`.  This is the step that makes the protocol bound `t >= B/4 - 1/2`
and no better. -/
theorem min_le_half (B a b : Nat) (h : a + b ≤ B) : 2 * Nat.min a b ≤ B := by
  rcases Nat.le_total a b with hab | hab
  · have hmin : Nat.min a b = a := Nat.min_eq_left hab
    omega
  · have hmin : Nat.min a b = b := Nat.min_eq_right hab
    omega

/-- The fooling-set technique cannot force `t >= B/2`: with total budget
`B = 4m` and `a = b = 2m`, the hypotheses `a + b <= B` and `2t + 2 >= min a b`
hold with `t = m - 1`, yet `2t < B`. -/
theorem fooling_witness (m : Nat) (hm : 1 ≤ m) :
    ∃ a b t : Nat, a + b ≤ 4 * m ∧ 2 * t + 2 ≥ Nat.min a b ∧ 2 * t < 4 * m := by
  refine ⟨2 * m, 2 * m, m - 1, by omega, ?_, by omega⟩
  have h2 : 2 * (m - 1) + 2 = 2 * m := by omega
  rw [h2]
  exact Nat.min_le_left _ _

/-- The support/size technique cannot force `t >= B/2` either: with
`B = 4m`, `a = b = 2m`, `t = m - 1` and support `s = 3m - 1`, all of
`a + b <= B`, `2t + 2 >= min a b`, `s <= B` and `3t + 2 >= s` hold, yet
`2t < B`. -/
theorem support_witness (m : Nat) (hm : 1 ≤ m) :
    ∃ a b t s : Nat,
      a + b ≤ 4 * m ∧ 2 * t + 2 ≥ Nat.min a b ∧ s ≤ 4 * m ∧
        3 * t + 2 ≥ s ∧ 2 * t < 4 * m := by
  refine ⟨2 * m, 2 * m, m - 1, 3 * m - 1, by omega, ?_, by omega, by omega,
    by omega⟩
  have h2 : 2 * (m - 1) + 2 = 2 * m := by omega
  rw [h2]
  exact Nat.min_le_left _ _

/-- Combining the fooling-set hypothesis with the support bound: if the
separator has `t` bits and the smaller input side is `m`, a side's support `s`
obeys `s <= m + t`, and `2t + 2 >= m` gives `3t + 2 >= s`. -/
theorem support_combine {m t s : Nat} (h1 : 2 * t + 2 ≥ m) (h2 : m + t ≥ s) :
    3 * t + 2 ≥ s := by
  omega

/-- AM-GM core of the rectangle bound: `2xy <= x^2 + y^2`, hence a set of
cells inside an `x` by `y` grid obeys `4 * (x * y) <= (x + y)^2`. -/
theorem rectangle_core (x y : Nat) : 4 * (x * y) ≤ (x + y) * (x + y) := by
  have hEq : (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm y x]
    omega
  have h2 : 2 * (x * y) ≤ x * x + y * y := by
    rcases Nat.le_total x y with h | h
    · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
      simp only [Nat.mul_add, Nat.add_mul]
      rw [Nat.mul_comm d x]
      omega
    · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
      simp only [Nat.mul_add, Nat.add_mul]
      rw [Nat.mul_comm d y]
      omega
  rw [hEq]
  omega

/-- Separator-rank arithmetic.  A separator of size `t` splits the `b` free
inputs into `iA`, `iB` (the two sides) and `iS` (inside the separator, so
`iS <= t`).  The rank bound forces `t >= max iA iB`.  Then `3t >= b`: the
best bound this technique can give. -/
theorem rank_cap (b t iA iB iS : Nat) (hsum : iA + iB + iS = b)
    (hS : iS ≤ t) (hbound : t ≥ Nat.max iA iB) : 3 * t ≥ b := by
  have h1 : iA ≤ Nat.max iA iB := Nat.le_max_left _ _
  have h2 : iB ≤ Nat.max iA iB := Nat.le_max_right _ _
  omega

/-! ## 3. Multi-target walk -/

/-- Door 2: affine-shift targets collide trivially —
`(Q + t1 • P) - (Q + t2 • P) = (t1 - t2) • P`. -/
theorem door2_shift {G : Type*} [AddCommGroup G] (P Q : G) (t1 t2 : ℤ) :
    (Q + t1 • P) - (Q + t2 • P) = (t1 - t2) • P := by
  rw [sub_smul]
  abel

/-! ## 4. Advice-free tradeoff -/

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

/-! ## 5. k-tree / birthday: no quotient -/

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

/-! ## 6. 3-torsion, 3-isogenies, ℓ-descent -/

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

/-! ## 7. p-adic / formal group -/

/-- The p-adic (formal-group) attack needs `r = p`: the kernel of reduction
has order `p`, so a point of prime order `r ≠ p` is not in it.  This is the
group-theoretic core of the Smart/Frey-Rück closure for non-anomalous curves. -/
theorem not_mem_kernel_of_prime_order {G : Type*} [Group G] {K : Subgroup G}
    {p r : ℕ} (hp : Nat.Prime p) (hr : Nat.Prime r) (hrp : r ≠ p)
    (hK : ∀ y : G, y ∈ K → orderOf y ∣ p) {x : G} (hx : orderOf x = r) :
    x ∉ K := by
  intro hxK
  have hdvd : r ∣ p := by
    rw [← hx]
    exact hK x hxK
  rcases hp.eq_one_or_self_of_dvd r hdvd with h | h
  · exact hr.ne_one h
  · exact hrp h

end NoGo
