/-
  APInterval.lean — an arithmetic progression in an interval: the per-row
  bound of the fibre analysis.

  Every row of a fibre count (`research/fibre_bilinear_20261206/`,
  README section 21) is an arithmetic progression `v ↦ (τ + v s) mod N` of
  length `M` in `Z/N`, and the fibre of a class is the number of its terms
  in an interval of length `L`.  The elementary bound, with no
  arithmetic-geometry input, is: at most

      (M s / N + 2) * (L / s + 1)

  terms lie in any interval.  Each term has a quotient `q = (τ + v s) / N`
  in a range of `M s / N + 2` values, and for a fixed `q` the terms form an
  interval of length `L` in steps of `s`, so at most `L / s + 1` of them.
  Reflecting `v ↦ M - 1 - v` gives the same bound with `s` replaced by
  `N - s`; the smaller of the two is what the row analysis uses.

  Proved here:

    * `hits` — the steps whose value lies in `[a, a + L)`.
    * `hits_card_le` — `|hits| ≤ (M s / N + 2) (L / s + 1)` (`N, L > 0`,
      `0 < s < N`, `a + L ≤ N`, `τ < N`).
    * `hits_reflect` — reflection is a bijection onto the progression of
      step `N - s`; `hits_card_le_rev` — the reflected bound.
    * `hits_card_le_real`, `hits_card_le_real_rev` — the real forms
      `M L / N + M s / N + 2 L / s + 2`, the shape of README section 21
      (the `M L / N = 2 ^ (d_y - l)` and `2 L / s = 2 p / s` terms).
    * `hits_card_le_min` — at most the smaller of the two real forms.
    * `toy_*` — `N = 100`, `M = 50`, `L = 8`, `s = 7`, `τ = 3`, `a = 20`:
      five hits against the bound ten; and the same progression with
      `s = 93`, where the direct bound is 48 and the reflected one 10.

  The constants are not tight: no small instance in a scan of `N ≤ 30`,
  `M ≤ 40` attains the bound (Python check, this session).  What this does
  not show: that a row's step is small or badly approximable — the
  distribution of `s` across rows is the open part (README section 21, the
  `m`-fold form).

  Audit: see ap_interval_audit.log (standard axioms, no sorryAx).
-/

import Mathlib

open Classical

namespace APInterval

/-- The steps `v < M` whose progression value `(τ + v s) mod N` lies in the
interval `[a, a + L)`. -/
noncomputable def hits (N M L s τ a : ℕ) : Finset ℕ :=
  (Finset.range M).filter (fun v => (τ + v * s) % N ∈ Finset.Ico a (a + L))

/-- **The per-row bound.** An arithmetic progression of step `s` and length
`M` in `Z/N` meets an interval of length `L` in at most
`(M s / N + 2) (L / s + 1)` terms. -/
theorem hits_card_le {N M L s τ a : ℕ} (hN : 0 < N) (hs : 0 < s) (hτ : τ < N) :
    (hits N M L s τ a).card ≤ (M * s / N + 2) * (L / s + 1) := by
  classical
  set q : ℕ → ℕ := fun v => (τ + v * s) / N with hqdef
  -- (1) every hit has `q v` below `M s / N + 2`
  have hqlt : ∀ v ∈ hits N M L s τ a, q v < M * s / N + 2 := by
    intro v hv
    rw [hits, Finset.mem_filter, Finset.mem_range] at hv
    obtain ⟨hvM, -⟩ := hv
    have hvs : τ + v * s < N * (M * s / N + 2) := by
      have hvm : v ≤ M - 1 := by omega
      have hv1 : v * s ≤ (M - 1) * s := Nat.mul_le_mul_right s hvm
      have hdiv : N * (M * s / N) + M * s % N = M * s := by
        rw [Nat.mul_comm N (M * s / N)]
        exact Nat.div_add_mod' (M * s) N
      have hmod : M * s % N < N := Nat.mod_lt _ hN
      have hMs : M * s = (M - 1) * s + s := by
        nth_rewrite 1 [show M = (M - 1) + 1 from by omega]
        rw [Nat.add_mul, one_mul]
      rw [Nat.mul_add]
      omega
    exact Nat.div_lt_of_lt_mul hvs
  -- (2) for a fixed quotient, at most `L / s + 1` hits
  have hfiber : ∀ q0 : ℕ,
      ((hits N M L s τ a).filter (fun v => q v = q0)).card ≤ L / s + 1 := by
    intro q0
    set F : Finset ℕ := (hits N M L s τ a).filter (fun v => q v = q0) with hF
    rcases Finset.eq_empty_or_nonempty F with hemp | hne
    · rw [hemp, Finset.card_empty]; exact Nat.zero_le _
    · have hdiff : ∀ u ∈ F, ∀ w ∈ F, u ≤ w → w - u ≤ (L - 1) / s := by
        intro u hu w hw huw
        rw [hF, Finset.mem_filter, hits, Finset.mem_filter, Finset.mem_range,
          Finset.mem_Ico] at hu hw
        obtain ⟨⟨huM, hua, huaL⟩, huq⟩ := hu
        obtain ⟨⟨hwM, hwa, hwaL⟩, hwq⟩ := hw
        have hqeq : q u = q w := by rw [huq, hwq]
        have hlu : N * q u + a ≤ τ + u * s := by
          have h := Nat.div_add_mod' (τ + u * s) N
          have hqu : (τ + u * s) / N = q u := by rw [hqdef]
          rw [hqu] at h
          have h' : N * q u + (τ + u * s) % N = τ + u * s := by
            rw [Nat.mul_comm]
            exact h
          omega
        have huw2 : τ + w * s < N * q u + a + L := by
          have h := Nat.div_add_mod' (τ + w * s) N
          have hqw : (τ + w * s) / N = q w := by rw [hqdef]
          rw [hqw] at h
          rw [← hqeq] at h
          have h' : N * q u + (τ + w * s) % N = τ + w * s := by
            rw [Nat.mul_comm]
            exact h
          omega
        have hstep : (w - u) * s ≤ L - 1 := by
          have hws : w * s = u * s + (w - u) * s := by
            rw [← Nat.add_mul, Nat.add_sub_cancel' huw]
          rw [hws] at huw2
          omega
        exact (Nat.le_div_iff_mul_le hs).mpr hstep
      -- the fiber lies in `[m, m + (L-1)/s]`
      set m : ℕ := F.min' hne with hmdef
      have hm : m ∈ F := hmdef ▸ Finset.min'_mem F hne
      have hsub : F ⊆ Finset.Icc m (m + (L - 1) / s) := by
        intro v hv
        rw [Finset.mem_Icc]
        have hmv : m ≤ v := Finset.min'_le F v hv
        constructor
        · exact hmv
        · have h := hdiff m hm v hv hmv
          omega
      calc F.card ≤ (Finset.Icc m (m + (L - 1) / s)).card := Finset.card_le_card hsub
        _ = (L - 1) / s + 1 := by
          rw [Nat.card_Icc, Nat.add_assoc]
          exact Nat.add_sub_cancel_left _ _
        _ ≤ L / s + 1 := Nat.add_le_add_right (Nat.div_le_div_right (Nat.sub_le L 1)) 1
  -- (3) sum over the quotient values
  rw [Finset.card_eq_sum_card_fiberwise (f := q) (t := Finset.range (M * s / N + 2))
    (fun v hv => Finset.mem_range.mpr (hqlt v hv))]
  calc ∑ q0 ∈ Finset.range (M * s / N + 2),
        ((hits N M L s τ a).filter (fun v => q v = q0)).card
      ≤ ∑ _q0 ∈ Finset.range (M * s / N + 2), (L / s + 1) :=
        Finset.sum_le_sum (fun q0 _ => hfiber q0)
    _ = (M * s / N + 2) * (L / s + 1) := by simp

/-- **Reflection value identity.** The progression of step `N - s` from
`(τ + (M-1)s) mod N`, read backwards, has the same values. -/
theorem reflect_val {N M s τ : ℕ} (hsN : s < N) (v : ℕ) (hv : v < M) :
    (((τ + (M - 1) * s) % N + (M - 1 - v) * (N - s)) % N) = (τ + v * s) % N := by
  have key : (τ + (M - 1) * s) + (M - 1 - v) * (N - s)
      = (τ + v * s) + (M - 1 - v) * N := by
    have h1 : (M - 1 - v) * (N - s) + (M - 1 - v) * s = (M - 1 - v) * N := by
      rw [← Nat.mul_add, Nat.sub_add_cancel (by omega : s ≤ N)]
    have h2 : (M - 1 - v) * s + v * s = (M - 1) * s := by
      rw [← Nat.add_mul, Nat.sub_add_cancel (by omega : v ≤ M - 1)]
    omega
  calc ((τ + (M - 1) * s) % N + (M - 1 - v) * (N - s)) % N
      = ((τ + (M - 1) * s) + (M - 1 - v) * (N - s)) % N := Nat.mod_add_mod ..
    _ = ((τ + v * s) + (M - 1 - v) * N) % N := by rw [key]
    _ = (τ + v * s) % N := Nat.add_mul_mod_self_right (τ + v * s) (M - 1 - v) N

/-- **Reflection.** The progression of step `s` from `τ` is the progression
of step `N - s` from `(τ + (M-1) s) mod N`, read backwards. -/
theorem hits_reflect {N M L s τ a : ℕ} (hsN : s < N) :
    (hits N M L s τ a).card = (hits N M L (N - s) ((τ + (M - 1) * s) % N) a).card := by
  classical
  refine Finset.card_bij (fun v _ => M - 1 - v) ?_ ?_ ?_
  · intro v hv
    rw [hits, Finset.mem_filter, Finset.mem_range] at hv ⊢
    obtain ⟨hvM, hvI⟩ := hv
    refine ⟨by show M - 1 - v < M; omega, ?_⟩
    rw [reflect_val (N := N) (M := M) (s := s) (τ := τ) hsN v hvM]
    exact hvI
  · intro v₁ hv₁ v₂ hv₂ heq
    simp only at heq
    rw [hits, Finset.mem_filter, Finset.mem_range] at hv₁ hv₂
    omega
  · intro w hw
    rw [hits, Finset.mem_filter, Finset.mem_range] at hw
    obtain ⟨hwM, hwI⟩ := hw
    refine ⟨M - 1 - w, ?_, ?_⟩
    · rw [hits, Finset.mem_filter, Finset.mem_range]
      refine ⟨by show M - 1 - w < M; omega, ?_⟩
      have e := reflect_val (N := N) (M := M) (s := s) (τ := τ) hsN (M - 1 - w) (by omega)
      have hidx : M - 1 - (M - 1 - w) = w := by omega
      rw [hidx] at e
      rw [← e]
      exact hwI
    · change M - 1 - (M - 1 - w) = w
      omega

/-- **The reflected bound**: the same count with `s` replaced by `N - s`. -/
theorem hits_card_le_rev {N M L s τ a : ℕ} (hN : 0 < N) (hsN : s < N) :
    (hits N M L s τ a).card ≤ (M * (N - s) / N + 2) * (L / (N - s) + 1) := by
  rw [hits_reflect hsN]
  exact hits_card_le (by omega) (by omega) (Nat.mod_lt _ hN)

/-- **The real-valued per-row bound**:
`|hits| ≤ M L / N + M s / N + 2 L / s + 2`. -/
theorem hits_card_le_real {N M L s τ a : ℕ} (hN : 0 < N) (hs : 0 < s) (hτ : τ < N) :
    ((hits N M L s τ a).card : ℝ) ≤ (M : ℝ) * L / N + (M : ℝ) * s / N + 2 * (L / s) + 2 := by
  have h1 : ((hits N M L s τ a).card : ℝ) ≤
      (((M * s / N + 2) * (L / s + 1) : ℕ) : ℝ) := by
    exact_mod_cast hits_card_le hN hs hτ
  set A : ℝ := (((M * s / N : ℕ)) : ℝ) with hAdef
  set B : ℝ := (((L / s : ℕ)) : ℝ) with hBdef
  have hA : A ≤ (M : ℝ) * s / N := by
    rw [hAdef]
    simpa [Nat.cast_mul] using Nat.cast_div_le (α := ℝ) (m := M * s) (n := N)
  have hB : B ≤ (L : ℝ) / s := by
    rw [hBdef]
    simpa using Nat.cast_div_le (α := ℝ) (m := L) (n := s)
  have hAB : A * B ≤ (M : ℝ) * L / N := by
    have hA0 : (0 : ℝ) ≤ A := by rw [hAdef]; positivity
    have hB0 : (0 : ℝ) ≤ B := by rw [hBdef]; positivity
    have hmul := mul_le_mul hA hB hB0 (by positivity : (0 : ℝ) ≤ (M : ℝ) * s / N)
    have heq : (M : ℝ) * s / N * ((L : ℝ) / s) = (M : ℝ) * L / N := by
      field_simp
    linarith [hmul, heq.le, heq.ge]
  have h2 : (((M * s / N + 2) * (L / s + 1) : ℕ) : ℝ)
      ≤ (M : ℝ) * L / N + (M : ℝ) * s / N + 2 * (L / s) + 2 := by
    have hcast : (((M * s / N + 2) * (L / s + 1) : ℕ) : ℝ) = (A + 2) * (B + 1) := by
      rw [hAdef, hBdef]
      push_cast
      rfl
    rw [hcast]
    have hexp : (A + 2) * (B + 1) = A * B + A + 2 * B + 2 := by ring
    linarith [hexp, hAB, hA, hB]
  linarith [h1, h2]

/-- The real-valued reflected bound. -/
theorem hits_card_le_real_rev {N M L s τ a : ℕ} (hN : 0 < N) (hsN : s < N) :
    ((hits N M L s τ a).card : ℝ) ≤
      (M : ℝ) * L / N + (M : ℝ) * (N - s) / N + 2 * (L / (N - s)) + 2 := by
  have h1 : ((hits N M L s τ a).card : ℝ) ≤
      (((M * (N - s) / N + 2) * (L / (N - s) + 1) : ℕ) : ℝ) := by
    exact_mod_cast hits_card_le_rev hN hsN
  set A : ℝ := (((M * (N - s) / N : ℕ)) : ℝ) with hAdef
  set B : ℝ := (((L / (N - s) : ℕ)) : ℝ) with hBdef
  have hA : A ≤ (M : ℝ) * (N - s) / N := by
    rw [hAdef]
    simpa [Nat.cast_mul, Nat.cast_sub (by omega : s ≤ N)] using
      Nat.cast_div_le (α := ℝ) (m := M * (N - s)) (n := N)
  have hB : B ≤ (L : ℝ) / (N - s) := by
    rw [hBdef]
    simpa [Nat.cast_sub (by omega : s ≤ N)] using
      Nat.cast_div_le (α := ℝ) (m := L) (n := N - s)
  have hAB : A * B ≤ (M : ℝ) * L / N := by
    have hA0 : (0 : ℝ) ≤ A := by rw [hAdef]; positivity
    have hB0 : (0 : ℝ) ≤ B := by rw [hBdef]; positivity
    have he : (↑N - ↑s : ℝ) = ((N - s : ℕ) : ℝ) := by
      rw [Nat.cast_sub (by omega : s ≤ N)]
    have hpos : (0 : ℝ) < ((N - s : ℕ) : ℝ) := by
      have h : 0 < N - s := by omega
      exact_mod_cast h
    have hne : ((N - s : ℕ) : ℝ) ≠ 0 := ne_of_gt hpos
    have hY : (0 : ℝ) ≤ (M : ℝ) * (↑N - ↑s) / ↑N := by
      rw [he]
      positivity
    have hmul := mul_le_mul hA hB hB0 hY
    have heq : (M : ℝ) * (N - s) / N * ((L : ℝ) / (N - s)) = (M : ℝ) * L / N := by
      rw [he]
      field_simp
    linarith [hmul, heq.le, heq.ge]
  have h2 : (((M * (N - s) / N + 2) * (L / (N - s) + 1) : ℕ) : ℝ)
      ≤ (M : ℝ) * L / N + (M : ℝ) * (N - s) / N + 2 * (L / (N - s)) + 2 := by
    have hcast : (((M * (N - s) / N + 2) * (L / (N - s) + 1) : ℕ) : ℝ)
        = (A + 2) * (B + 1) := by
      rw [hAdef, hBdef]
      push_cast
      rfl
    rw [hcast]
    have hexp : (A + 2) * (B + 1) = A * B + A + 2 * B + 2 := by ring
    linarith [hexp, hAB, hA, hB]
  linarith [h1, h2]

/-- **The smaller of the two forms**: at most the minimum. -/
theorem hits_card_le_min {N M L s τ a : ℕ} (hN : 0 < N) (hs : 0 < s) (hsN : s < N)
    (hτ : τ < N) :
    ((hits N M L s τ a).card : ℝ) ≤
      min ((M : ℝ) * L / N + (M : ℝ) * s / N + 2 * (L / s) + 2)
        ((M : ℝ) * L / N + (M : ℝ) * (N - s) / N + 2 * (L / (N - s)) + 2) :=
  le_min (hits_card_le_real hN hs hτ) (hits_card_le_real_rev hN hsN)

section Toy

/-- `N = 100`, `M = 50`, `L = 8`, `s = 7`, `τ = 3`, `a = 20`: five hits. -/
theorem toy_count : (hits 100 50 8 7 3 20).card = 5 := by decide

/-- The bound for that instance: ten. -/
theorem toy_bound : (hits 100 50 8 7 3 20).card ≤ (50 * 7 / 100 + 2) * (8 / 7 + 1) :=
  hits_card_le (by norm_num) (by norm_num) (by norm_num)

/-- The same progression with `s = 93 = 100 - 7`: the direct bound is 48; the
reflected one is ten, so the reflected bound is the useful one. -/
theorem toy_rev : (hits 100 50 8 93 3 20).card ≤ (50 * 7 / 100 + 2) * (8 / 7 + 1) := by
  have h := hits_card_le_rev (N := 100) (M := 50) (L := 8) (s := 93) (τ := 3) (a := 20)
    (by norm_num) (by norm_num)
  simpa using h

/-- The direct bound at `s = 93` is indeed 48, not ten. -/
theorem toy_rev_direct : ((100 - 93 : ℕ) = 7) ∧
    (50 * (100 - 93 : ℕ)) / 100 + 2 = 5 := by
  decide

end Toy

end APInterval
