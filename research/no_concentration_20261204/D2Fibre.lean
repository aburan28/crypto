/-
  D2Fibre.lean — the D2 (integer product) fibre of a low-bit pattern, exactly.

  The D2 degenerate family of the no-concentration lemma
  (`research/no_concentration_20261204/`): a subcube on which the integer
  product stays below `p`, so `z = x·y` with no reduction.  On such a cube
  the low `l` bits of `z` are the low `l` bits of the integer product, and
  they depend only on the low `l` bits of the operands (D2Dispatch.lean).
  This file computes the resulting fibre exactly, and its worst case.

  The reduction.  Take the cube `{x₀ + a} × {y₀ + b}` with `a, b < 2^l` and
  `x₀, y₀ ≡ 0 (mod 2^l)` (the frozen parts sit above the free low window),
  and assume every product on the cube is below `p` (D2).  Then
  `z = x₀ y₀ + ... + a b ≡ a b (mod 2^l)`, and the low-`l` pattern `c` of `z`
  is the class of `a b`, so the fibre is exactly

      N_l(c) = #{ (a, b) : 0 ≤ a, b < 2^l,  a b ≡ c (mod 2^l) }.

  Extra free bits above the window multiply the cube and every fibre by the
  same factor: the distribution over patterns is `N_l` in all cases, which
  is why the window is the whole of the D2 low-bit phenomenon.

  Proved here:

    * `N` — the multiplicity `N_l(c)`.
    * `odd_unique` — for odd `a`, `b ↦ a b (mod 2^l)` is injective.
    * `odd_part_le`, `even_part_le`, `even_part_zero` — the recursion's two
      branches: the odd rows contribute at most `2^(l-1)` in total, and the
      even rows are exactly a double cover of the `l-1` problem (two lifts of
      each low `l-1` bit solution), or nothing when `c` is odd.
    * `N_decomp`, `N_le_rec` — `N_l(c) ≤ 2^(l-1) + [c even] · 2 N_(l-1)(c/2)`.
    * `N_le` — the worst case: `N_l(c) ≤ (l+2) · 2^(l-1)`.
    * `two_mul_N_le` — `2 N_l(c) ≤ (l+2) · 2^l`, i.e. the excess over the
      uniform `2^l` is at most the factor `(l+2)/2` (`log₂(l+2) − 1` bits).
    * `d2_fibre` — the model statement: on a cube with integer products the
      fibre of a low-`l` pattern is exactly `N_l(c)`; `d2_fibre_le` — its
      bound `(l+2) · 2^(l-1)`.
    * Toys: `N 1 0 = 3`, `N 1 1 = 1`, `N 4 0 = 48 = (4+2)·2^3` (attained:
      the bound is sharp); and the campaign prime `p = 65521` with
      `x₁ = 3, y₁ = 2, l = 4`: the low-4-bit pattern `0` has fibre exactly
      48 against the uniform 16.

  What this gives the dispatch: the D2 rows with a *low* pattern are `Good`
  with excess at most `log₂(l+2) − 1` bits — sublinear, hence inside the
  chain's budget for `l ≤ 2^(2ε)`.  What it does not cover: D2 cubes with a
  *high* pattern (the top bits of the integer product are not governed by
  the low-bit locality; that is the `dfw`/few-wraps mechanism of
  `research/fibre_bilinear_20261206/`), and D4.

  Audit: see d2_fibre_audit.log (standard axioms, no sorryAx).
-/

import Mathlib

open Classical

namespace D2Fibre

/-! ## 1. The low-bit multiplicity -/

/-- The candidate pairs of low bits. -/
def pairs (l : ℕ) : Finset (ℕ × ℕ) :=
  Finset.range (2 ^ l) ×ˢ Finset.range (2 ^ l)

/-- The number of low-bit pairs whose product has low pattern `c`. -/
def N (l c : ℕ) : ℕ :=
  ((pairs l).filter (fun q => (q.1 * q.2) % 2 ^ l = c)).card

theorem mem_pairs {l : ℕ} {q : ℕ × ℕ} :
    q ∈ pairs l ↔ q.1 < 2 ^ l ∧ q.2 < 2 ^ l := by
  simp [pairs]

theorem pow_split {l : ℕ} (hl : 1 ≤ l) : 2 * 2 ^ (l - 1) = 2 ^ l := by
  rw [← Nat.pow_succ']
  congr 1
  omega

/-! ## 2. Odd rows: at most one `b` per odd `a` -/

/-- For odd `a`, the map `b ↦ a b (mod 2^l)` is injective: an odd `a` is a
unit modulo `2^l`. -/
theorem odd_unique {l a b₁ b₂ : ℕ} (ha : a % 2 = 1)
    (h₁ : b₁ < 2 ^ l) (h₂ : b₂ < 2 ^ l)
    (h : (a * b₁) % 2 ^ l = (a * b₂) % 2 ^ l) : b₁ = b₂ := by
  have hcop : (2 ^ l).gcd a = 1 := by
    rw [Nat.gcd_comm]
    exact Nat.Coprime.pow_right l (Nat.coprime_two_right.mpr (Nat.odd_iff.mpr ha))
  exact (Nat.ModEq.cancel_left_of_coprime hcop h).eq_of_lt_of_lt h₁ h₂

/-- The odd part of `N_l(c)` is at most the number of odd `a < 2^l`. -/
theorem odd_part_le {l c : ℕ} (hl : 1 ≤ l) :
    ((pairs l).filter (fun q => q.1 % 2 = 1 ∧ (q.1 * q.2) % 2 ^ l = c)).card
      ≤ 2 ^ (l - 1) := by
  classical
  set S := (pairs l).filter (fun q => q.1 % 2 = 1 ∧ (q.1 * q.2) % 2 ^ l = c) with hS
  set T := (Finset.range (2 ^ l)).filter (fun a => a % 2 = 1) with hT
  have hinj : Set.InjOn (fun q : ℕ × ℕ => q.1) ↑S := by
    intro q₁ hq₁ q₂ hq₂ h1
    have hq₁' : q₁ ∈ S := hq₁
    have hq₂' : q₂ ∈ S := hq₂
    simp only [S, Finset.mem_filter] at hq₁' hq₂'
    obtain ⟨hm₁, ha₁, hc₁⟩ := hq₁'
    obtain ⟨hm₂, ha₂, hc₂⟩ := hq₂'
    have b₁ := (mem_pairs.mp hm₁).2
    have b₂ := (mem_pairs.mp hm₂).2
    have hprod : (q₁.1 * q₁.2) % 2 ^ l = (q₂.1 * q₂.2) % 2 ^ l := by rw [hc₁, hc₂]
    have h1' : q₁.1 = q₂.1 := h1
    have hb : q₁.2 = q₂.2 := by
      refine odd_unique ha₁ b₁ b₂ ?_
      rw [← h1'] at hprod
      exact hprod
    exact Prod.ext h1' hb
  have himg : Set.MapsTo (fun q : ℕ × ℕ => q.1) ↑S ↑T := by
    intro q hq
    have hq' : q ∈ S := hq
    simp only [S, Finset.mem_filter] at hq'
    obtain ⟨hm, ha, -⟩ := hq'
    simp only [T, Finset.mem_coe, Finset.mem_filter, Finset.mem_range]
    exact ⟨(mem_pairs.mp hm).1, ha⟩
  have hcard := Finset.card_le_card_of_injOn (fun q : ℕ × ℕ => q.1) himg hinj
  have hTcard : T.card = 2 ^ (l - 1) := by
    have heq : T = (Finset.range (2 ^ (l - 1))).image (fun k => 2 * k + 1) := by
      ext a
      simp only [T, Finset.mem_filter, Finset.mem_range, Finset.mem_image]
      constructor
      · rintro ⟨ha, ho⟩
        refine ⟨a / 2, ?_, ?_⟩
        · have hd := Nat.div_add_mod a 2
          have hp := pow_split hl
          omega
        · have hd := Nat.div_add_mod a 2
          omega
      · rintro ⟨k, hk, rfl⟩
        have hp := pow_split hl
        omega
    rw [heq, Finset.card_image_of_injective _ (fun k₁ k₂ h => by omega), Finset.card_range]
  omega

/-! ## 3. Even rows: a double cover of the `l - 1` problem -/

/-- The value identity for an even row: `a = 2 a'` turns the `l`-bit
condition into the `l-1`-bit condition on `a' b`. -/
theorem even_val {l a b : ℕ} (hl : 1 ≤ l) (ha : a % 2 = 0) :
    (a * b) % 2 ^ l = 2 * (((a / 2) * b) % 2 ^ (l - 1)) := by
  have ha' : a = 2 * (a / 2) := by
    have := Nat.div_add_mod a 2
    omega
  conv_lhs => rw [ha']
  rw [← pow_split hl]
  rw [show 2 * (a / 2) * b = 2 * ((a / 2) * b) by ring]
  exact Nat.mul_mod_mul_left 2 ((a / 2) * b) (2 ^ (l - 1))

/-- The even part, `c` even: at most twice the `l-1` problem. -/
theorem even_part_le {l c : ℕ} (hl : 1 ≤ l) (hc : c % 2 = 0) :
    ((pairs l).filter (fun q => q.1 % 2 = 0 ∧ (q.1 * q.2) % 2 ^ l = c)).card
      ≤ 2 * N (l - 1) (c / 2) := by
  classical
  set S := (pairs l).filter (fun q => q.1 % 2 = 0 ∧ (q.1 * q.2) % 2 ^ l = c) with hS
  set T := (pairs (l - 1)).filter (fun q => (q.1 * q.2) % 2 ^ (l - 1) = c / 2) with hT
  set f : ℕ × ℕ → ℕ × ℕ := fun q => (q.1 / 2, q.2 % 2 ^ (l - 1)) with hf
  have himg : Set.MapsTo f ↑S ↑T := by
    intro q hq
    have hq' : q ∈ S := hq
    simp only [S, Finset.mem_filter] at hq'
    obtain ⟨hm, ha, hc'⟩ := hq'
    have h1 := (mem_pairs.mp hm).1
    have h2 := (mem_pairs.mp hm).2
    simp only [T, hf, Finset.mem_coe, Finset.mem_filter]
    refine ⟨?_, ?_⟩
    · rw [mem_pairs]
      refine ⟨?_, Nat.mod_lt _ (Nat.two_pow_pos _)⟩
      have ha' : q.1 = 2 * (q.1 / 2) := by
        have := Nat.div_add_mod q.1 2
        omega
      have hp := pow_split hl
      omega
    · have hstep := even_val (l := l) (a := q.1) (b := q.2) hl ha
      rw [hc'] at hstep
      have hk : ((q.1 / 2) * q.2) % 2 ^ (l - 1) = c / 2 := by
        omega
      have hmod : ((q.1 / 2) * (q.2 % 2 ^ (l - 1))) % 2 ^ (l - 1)
          = ((q.1 / 2) * q.2) % 2 ^ (l - 1) := by
        have h : Nat.ModEq (2 ^ (l - 1)) ((q.1 / 2) * q.2)
            ((q.1 / 2) * (q.2 % 2 ^ (l - 1))) :=
          Nat.ModEq.mul_left (q.1 / 2) (Nat.mod_modEq q.2 (2 ^ (l - 1))).symm
        exact h.symm
      rw [hmod, hk]
  have hfib : ∀ r ∈ S.image f, (S.filter (fun q => f q = r)).card ≤ 2 := by
    intro r hr
    set U := S.filter (fun q => f q = r) with hU
    have hUinj : Set.InjOn (fun q : ℕ × ℕ => q.2 / 2 ^ (l - 1)) ↑U := by
      intro q₁ hq₁ q₂ hq₂ hquot
      have hq₁S : q₁ ∈ S := (Finset.mem_filter.mp hq₁).1
      have hq₂S : q₂ ∈ S := (Finset.mem_filter.mp hq₂).1
      have he₁ : f q₁ = r := (Finset.mem_filter.mp hq₁).2
      have he₂ : f q₂ = r := (Finset.mem_filter.mp hq₂).2
      simp only [S, Finset.mem_filter] at hq₁S hq₂S
      obtain ⟨hm₁, ha₁, -⟩ := hq₁S
      obtain ⟨hm₂, ha₂, -⟩ := hq₂S
      have hq1eq : q₁.1 = q₂.1 := by
        have hqa : q₁.1 / 2 = q₂.1 / 2 := by
          have := congrArg Prod.fst (he₁.trans he₂.symm)
          simpa [hf] using this
        have e₁ : q₁.1 = 2 * (q₁.1 / 2) := by
          have := Nat.div_add_mod q₁.1 2
          omega
        have e₂ : q₂.1 = 2 * (q₂.1 / 2) := by
          have := Nat.div_add_mod q₂.1 2
          omega
        omega
      have hrem : q₁.2 % 2 ^ (l - 1) = q₂.2 % 2 ^ (l - 1) := by
        have := congrArg Prod.snd (he₁.trans he₂.symm)
        simpa [hf] using this
      have d₁ := Nat.div_add_mod q₁.2 (2 ^ (l - 1))
      have d₂ := Nat.div_add_mod q₂.2 (2 ^ (l - 1))
      have hquot' : q₁.2 / 2 ^ (l - 1) = q₂.2 / 2 ^ (l - 1) := hquot
      have hq2eq : q₁.2 = q₂.2 := by
        rw [hquot', hrem] at d₁
        omega
      exact Prod.ext hq1eq hq2eq
    have himgU : Set.MapsTo (fun q : ℕ × ℕ => q.2 / 2 ^ (l - 1)) ↑U ↑(Finset.range 2) := by
      intro q hq
      have hqS : q ∈ S := (Finset.mem_filter.mp hq).1
      simp only [S, Finset.mem_filter] at hqS
      obtain ⟨hm, -, -⟩ := hqS
      simp only [Finset.mem_coe, Finset.mem_range]
      have h2 := (mem_pairs.mp hm).2
      have hp := pow_split hl
      rw [Nat.div_lt_iff_lt_mul (Nat.two_pow_pos _)]
      omega
    have := Finset.card_le_card_of_injOn (fun q : ℕ × ℕ => q.2 / 2 ^ (l - 1)) himgU hUinj
    simpa using this
  have hstep : S.card ≤ 2 * (S.image f).card := by
    rw [Finset.card_eq_sum_card_fiberwise (f := f) (t := S.image f)
      (fun q hq => Finset.mem_image_of_mem f hq)]
    calc ∑ r ∈ S.image f, (S.filter (fun q => f q = r)).card
        ≤ ∑ _r ∈ S.image f, 2 := Finset.sum_le_sum hfib
      _ = 2 * (S.image f).card := by simp [Nat.mul_comm]
  have hsub : S.image f ⊆ T := by
    intro r hr
    obtain ⟨q, hq, rfl⟩ := Finset.mem_image.mp hr
    exact himg hq
  have himage := Finset.card_le_card hsub
  have hTcard : T.card = N (l - 1) (c / 2) := rfl
  omega

/-- The even part, `c` odd: empty. -/
theorem even_part_zero {l c : ℕ} (hl : 1 ≤ l) (hc : c % 2 = 1) :
    ((pairs l).filter (fun q => q.1 % 2 = 0 ∧ (q.1 * q.2) % 2 ^ l = c)).card = 0 := by
  classical
  rw [Finset.card_eq_zero, ← Finset.not_nonempty_iff_eq_empty]
  rintro ⟨q, hq⟩
  simp only [Finset.mem_filter] at hq
  obtain ⟨-, ha, hc'⟩ := hq
  have hstep := even_val (l := l) (a := q.1) (b := q.2) hl ha
  rw [hc'] at hstep
  omega

/-! ## 4. The recursion and its solution -/

/-- The partition of `N_l(c)` into odd and even rows. -/
theorem N_decomp {l c : ℕ} :
    N l c
      = ((pairs l).filter (fun q => q.1 % 2 = 1 ∧ (q.1 * q.2) % 2 ^ l = c)).card
        + ((pairs l).filter (fun q => q.1 % 2 = 0 ∧ (q.1 * q.2) % 2 ^ l = c)).card := by
  classical
  unfold N
  set A := (pairs l).filter (fun q => (q.1 * q.2) % 2 ^ l = c) with hA
  have hsplit : A.card
      = (A.filter (fun q => q.1 % 2 = 1)).card
        + (A.filter (fun q => ¬ q.1 % 2 = 1)).card := by
    have h := Finset.card_filter_add_card_filter_not (s := A) (p := fun q => q.1 % 2 = 1)
    omega
  have e₁ : A.filter (fun q => q.1 % 2 = 1)
      = (pairs l).filter (fun q => q.1 % 2 = 1 ∧ (q.1 * q.2) % 2 ^ l = c) := by
    rw [hA, Finset.filter_filter]
    congr 1
    funext q
    exact propext (by tauto)
  have e₂ : A.filter (fun q => ¬ q.1 % 2 = 1)
      = (pairs l).filter (fun q => q.1 % 2 = 0 ∧ (q.1 * q.2) % 2 ^ l = c) := by
    rw [hA, Finset.filter_filter]
    congr 1
    funext q
    exact propext (by
      constructor
      · rintro ⟨hprod, hodd⟩
        exact ⟨by omega, hprod⟩
      · rintro ⟨heven, hprod⟩
        exact ⟨hprod, by omega⟩)
  rw [hsplit, e₁, e₂]

/-- The recursion: the odd rows give `2^(l-1)`, the even rows a double cover
of the `l-1` problem. -/
theorem N_le_rec {l c : ℕ} (hl : 1 ≤ l) :
    N l c ≤ 2 ^ (l - 1) + (if c % 2 = 0 then 2 * N (l - 1) (c / 2) else 0) := by
  rw [N_decomp]
  have hodd := odd_part_le (l := l) (c := c) hl
  by_cases hc : c % 2 = 0
  · have heven := even_part_le (l := l) (c := c) hl hc
    rw [if_pos hc]
    omega
  · have hodd2 : c % 2 = 1 := by omega
    have heven := even_part_zero (l := l) (c := c) hl hodd2
    rw [if_neg hc, heven]
    omega

/-- `N_0` is at most one. -/
theorem N_zero_le (c : ℕ) : N 0 c ≤ 1 := by
  unfold N
  have h1 : (pairs 0).card = 1 := by simp [pairs]
  calc ((pairs 0).filter (fun q => (q.1 * q.2) % 2 ^ 0 = c)).card
      ≤ (pairs 0).card := Finset.card_le_card (Finset.filter_subset _ _)
    _ = 1 := h1

/-- **The worst case of the D2 low-bit fibre**: `N_l(c) ≤ (l+2) · 2^(l-1)`. -/
theorem N_le (l c : ℕ) (hl : 1 ≤ l) : N l c ≤ (l + 2) * 2 ^ (l - 1) := by
  induction l using Nat.strong_induction_on generalizing c with
  | _ l ih =>
    rcases Nat.lt_or_ge l 2 with hlt | hge
    · -- l = 1
      have hl1 : l = 1 := by omega
      subst hl1
      have h := N_le_rec (l := 1) (c := c) (by omega)
      have h0 := N_zero_le (c / 2)
      have hif : (if c % 2 = 0 then 2 * N 0 (c / 2) else 0) ≤ 2 := by
        split_ifs with hc <;> omega
      calc N 1 c ≤ 2 ^ (1 - 1) + (if c % 2 = 0 then 2 * N 0 (c / 2) else 0) := h
        _ = 1 + (if c % 2 = 0 then 2 * N 0 (c / 2) else 0) := by norm_num
        _ ≤ 1 + 2 := Nat.add_le_add_left hif 1
        _ = (1 + 2) * 2 ^ (1 - 1) := by norm_num
    · -- l ≥ 2
      have h := N_le_rec (l := l) (c := c) hl
      have hprev := ih (l - 1) (by omega) (c / 2) (by omega)
      have e1 : l - 1 + 2 = l + 1 := by omega
      have e2 : l - 1 - 1 = l - 2 := by omega
      rw [e1, e2] at hprev
      have h2 : 2 * ((l + 1) * 2 ^ (l - 2)) = (l + 1) * 2 ^ (l - 1) := by
        have hp : 2 ^ (l - 1) = 2 * 2 ^ (l - 2) := by
          rw [show l - 1 = l - 2 + 1 by omega, Nat.pow_succ]
          ring
        rw [hp]
        ring
      have h3 : 2 ^ (l - 1) + (l + 1) * 2 ^ (l - 1) = (l + 2) * 2 ^ (l - 1) := by
        ring
      have hif : (if c % 2 = 0 then 2 * N (l - 1) (c / 2) else 0)
          ≤ 2 * N (l - 1) (c / 2) := by
        split_ifs with hc
        · exact le_rfl
        · exact Nat.zero_le _
      have hmid : 2 * N (l - 1) (c / 2) ≤ (l + 1) * 2 ^ (l - 1) := by
        have hm := Nat.mul_le_mul_left 2 hprev
        rwa [h2] at hm
      calc N l c ≤ 2 ^ (l - 1) + (if c % 2 = 0 then 2 * N (l - 1) (c / 2) else 0) := h
        _ ≤ 2 ^ (l - 1) + 2 * N (l - 1) (c / 2) := Nat.add_le_add_left hif _
        _ ≤ 2 ^ (l - 1) + (l + 1) * 2 ^ (l - 1) := Nat.add_le_add_left hmid _
        _ = (l + 2) * 2 ^ (l - 1) := h3

/-- The excess over the uniform `2^l` is at most the factor `(l+2)/2`. -/
theorem two_mul_N_le (l c : ℕ) (hl : 1 ≤ l) : 2 * N l c ≤ (l + 2) * 2 ^ l := by
  have h := N_le l c hl
  have hp := pow_split hl
  calc 2 * N l c ≤ 2 * ((l + 2) * 2 ^ (l - 1)) := Nat.mul_le_mul_left 2 h
    _ = (l + 2) * (2 * 2 ^ (l - 1)) := by ring
    _ = (l + 2) * 2 ^ l := by rw [hp]

/-! ## 5. The model statement: the D2 fibre is exactly `N_l(c)` -/

/-- **The D2 fibre.**  Cube `{x₁·2^l + a} × {y₁·2^l + b}`, `a, b < 2^l`, all
products below `p`: the fibre of the low-`l` pattern `c` of `z = x y` is
exactly `N_l(c)`. -/
theorem d2_fibre {p l x₁ y₁ c : ℕ}
    (hint : (2 ^ l * x₁ + (2 ^ l - 1)) * (2 ^ l * y₁ + (2 ^ l - 1)) < p) :
    ((pairs l).filter (fun q =>
        (((2 ^ l * x₁ + q.1) * (2 ^ l * y₁ + q.2)) % p) % 2 ^ l = c)).card = N l c := by
  classical
  unfold N
  congr 1
  apply Finset.filter_congr
  intro q hq
  have hq1 := (mem_pairs.mp hq).1
  have hq2 := (mem_pairs.mp hq).2
  have hlt : (2 ^ l * x₁ + q.1) * (2 ^ l * y₁ + q.2) < p := by
    have h1 : 2 ^ l * x₁ + q.1 ≤ 2 ^ l * x₁ + (2 ^ l - 1) := by omega
    have h2 : 2 ^ l * y₁ + q.2 ≤ 2 ^ l * y₁ + (2 ^ l - 1) := by omega
    exact (Nat.mul_le_mul h1 h2).trans_lt hint
  rw [Nat.mod_eq_of_lt hlt]
  have hmod : ((2 ^ l * x₁ + q.1) * (2 ^ l * y₁ + q.2)) % 2 ^ l = (q.1 * q.2) % 2 ^ l := by
    have hexp : (2 ^ l * x₁ + q.1) * (2 ^ l * y₁ + q.2)
        = q.1 * q.2 + (x₁ * (2 ^ l * y₁) + x₁ * q.2 + q.1 * y₁) * 2 ^ l := by ring
    rw [hexp]
    exact Nat.add_mul_mod_self_right (q.1 * q.2) _ _
  rw [hmod]

/-- The dispatch bound on the model cube: every low-`l` pattern fibre is at
most `(l+2) · 2^(l-1)`. -/
theorem d2_fibre_le {p l x₁ y₁ c : ℕ} (hl : 1 ≤ l)
    (hint : (2 ^ l * x₁ + (2 ^ l - 1)) * (2 ^ l * y₁ + (2 ^ l - 1)) < p) :
    ((pairs l).filter (fun q =>
        (((2 ^ l * x₁ + q.1) * (2 ^ l * y₁ + q.2)) % p) % 2 ^ l = c)).card
      ≤ (l + 2) * 2 ^ (l - 1) := by
  rw [d2_fibre hint]
  exact N_le l c hl

/-! ## 6. Toys -/

/-- `N_1(0) = 3`: of the four low-bit pairs, three have even product. -/
theorem toy_N1_zero : N 1 0 = 3 := by decide

/-- `N_1(1) = 1`: only `(1,1)` is odd. -/
theorem toy_N1_one : N 1 1 = 1 := by decide

/-- `N_4(0) = 48` — and the bound `(4+2)·2^3 = 48` is attained. -/
theorem toy_N4_zero : N 4 0 = 48 := by decide

/-- The bound at `l = 4` is exactly the attained value. -/
theorem toy_N4_bound : (4 + 2) * 2 ^ (4 - 1) = 48 := by norm_num

/-- **The campaign prime.**  `p = 65521`, `l = 4`, `x₁ = 3, y₁ = 2`
(`x₀ = 48`, `y₀ = 32`): the products are `63 · 47 = 2961 < p`, so the cube
is D2, and the low-4-bit pattern `0` has fibre exactly `48` against the
uniform `16` — the factor `3 = (l+2)/2`. -/
theorem toy_campaign :
    (((2 ^ 4 * 3 + (2 ^ 4 - 1)) * (2 ^ 4 * 2 + (2 ^ 4 - 1)) : ℕ) < 65521)
    ∧ ((pairs 4).filter (fun q =>
        (((2 ^ 4 * 3 + q.1) * (2 ^ 4 * 2 + q.2)) % 65521) % 2 ^ 4 = 0)).card = 48 := by
  constructor
  · norm_num
  · rw [d2_fibre (by norm_num)]
    exact toy_N4_zero

end D2Fibre
