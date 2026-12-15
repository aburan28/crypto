/-!
# Relation-matrix lemmas for SUBEXP-3 (zero dependencies; core Lean 4 only, no Mathlib)

Scope. Two statements used by the closure study `research/prime_correlated_la_spectral_20261213`:

1. **Peeling lemma** (`peel_dep_iff`, `dep_forces_zero`, `unit_dep`). If column `j` of `M` has exactly one nonzero
   entry, in row `r`, then every left dependency `c` (`c·M = 0`) has `c r = 0`, and the dependencies of `M` are
   exactly the dependencies of `M` with row `r` zeroed that vanish at `r`.  Zeroing row `r` adds exactly the one
   free dependency `e_r`.  Hence the left-null space of the row-`r`-zeroed matrix is the left-null space of `M`
   plus one dimension; with rank–nullity (rank = #rows − nullity, NOT formalized here, see the gap below) the rank
   drops by exactly one, the number of removed rows.
2. **Markowitz first-step identity** (`score_eq_count`, `fill_le_score`, `fill_eq_score_of_no_prior`). For a pivot
   `(r,c)` with `M r c ≠ 0`, the Markowitz score `(rowLen−1)(colDeg−1)` equals the number of positions
   `(i,j)`, `i ≠ r`, `j ≠ c`, with `M i c ≠ 0` and `M r j ≠ 0` (the positions the elimination step can touch
   outside the pivot row/column); the fill-in of the step (new nonzeros at positions that were zero) is at most
   that score, and equals it when no touched position was nonzero before.

Recorded gaps (not proved here): rank–nullity and `rank M = rank Mᵀ` (Mathlib), invariance under row permutation,
the iterated peeling to a fixpoint (induct on the single step), and the bound for a specific finite field
`F_n` (the lemmas hold over any `Lean.Grind.Field` with decidable equality; `F_n`, `n` prime, is such a field).
-/
open Lean.Grind
set_option linter.unusedSectionVars false

namespace RelationMatrix

variable {K : Type} [Field K] [DecidableEq K]

abbrev Mat (K : Type) (m n : Nat) := Fin m → Fin n → K

/-! ### finite sums over `Fin m` as left folds -/

def fsum {m : Nat} (f : Fin m → K) : K := (List.finRange m).foldl (fun a i => a + f i) 0

theorem foldl_zero {m : Nat} (f : Fin m → K) :
    ∀ (l : List (Fin m)) (a : K), (∀ y ∈ l, f y = 0) → l.foldl (fun a i => a + f i) a = a
  | [], _, _ => rfl
  | x :: xs, a, h => by
    simp only [List.foldl_cons]
    have hx : f x = 0 := h x (by simp)
    have : a + f x = a := by rw [hx]; grind
    rw [this]
    exact foldl_zero f xs a (fun y hy => h y (by simp [hy]))

theorem foldl_single {m : Nat} (f : Fin m → K) (r : Fin m) (hf : ∀ i, i ≠ r → f i = 0) :
    ∀ (l : List (Fin m)) (a : K), l.Nodup → r ∈ l → l.foldl (fun a i => a + f i) a = a + f r
  | [], _, _, h => by simp at h
  | x :: xs, a, hnd, hr => by
    simp only [List.foldl_cons]
    by_cases hx : x = r
    · subst hx
      have hnot : ∀ y ∈ xs, f y = 0 := fun y hy =>
        hf y (by rintro rfl; exact (List.nodup_cons.mp hnd).1 hy)
      exact foldl_zero f xs (a + f x) hnot
    · have hr' : r ∈ xs := by
        simp only [List.mem_cons] at hr
        rcases hr with h | h
        · exact absurd h.symm hx
        · exact h
      rw [foldl_single f r hf xs (a + f x) (List.nodup_cons.mp hnd).2 hr']
      have := hf x hx
      rw [this]
      grind

theorem fsum_single {m : Nat} (f : Fin m → K) (r : Fin m) (hf : ∀ i, i ≠ r → f i = 0) : fsum f = f r := by
  unfold fsum
  rw [foldl_single f r hf _ 0 (List.nodup_finRange m) (List.mem_finRange r)]
  grind

theorem fsum_zero {m : Nat} (f : Fin m → K) (hf : ∀ i, f i = 0) : fsum f = 0 := by
  unfold fsum
  rw [foldl_zero f _ 0 (fun y _ => hf y)]

/-! ### Part 1: the peeling lemma -/

/-- `c` is a left dependency of `M`: `Σ_i c i * M i j = 0` for every column `j`. -/
def IsDep {m n : Nat} (M : Mat K m n) (c : Fin m → K) : Prop :=
  ∀ j, fsum (fun i => c i * M i j) = 0

def zeroRow {m n : Nat} (M : Mat K m n) (r : Fin m) : Mat K m n :=
  fun i j => if i = r then 0 else M i j

def clr {m : Nat} (c : Fin m → K) (r : Fin m) : Fin m → K :=
  fun i => if i = r then 0 else c i

/-- A column whose only nonzero entry is in row `r` forces `c r = 0` in every dependency. -/
theorem dep_forces_zero {m n : Nat} (M : Mat K m n) (r : Fin m) (j : Fin n)
    (hr : M r j ≠ 0) (honly : ∀ i, i ≠ r → M i j = 0) {c : Fin m → K} (h : IsDep M c) : c r = 0 := by
  have h1 := h j
  rw [fsum_single (fun i => c i * M i j) r (fun i hi => by rw [honly i hi]; grind)] at h1
  have : c r * M r j = 0 := h1
  grind

theorem dep_zeroRow_iff {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin m → K) :
    IsDep (zeroRow M r) c ↔ IsDep M (clr c r) := by
  have key : ∀ j, (fun i => c i * zeroRow M r i j) = (fun i => clr c r i * M i j) := by
    intro j
    funext i
    unfold zeroRow clr
    by_cases hi : i = r <;> simp only [hi, ite_true, ite_false] <;> grind
  constructor <;> intro h j <;> have := h j <;> simpa [key j] using this

/-- Zeroing the peeled row adds exactly the free dependency `e_r`. -/
theorem unit_dep {m n : Nat} (M : Mat K m n) (r : Fin m) :
    IsDep (zeroRow M r) (fun i => if i = r then 1 else 0) := by
  intro j
  apply fsum_zero
  intro i
  unfold zeroRow
  by_cases hi : i = r <;> simp only [hi, ite_true, ite_false] <;> grind

/-- Peeling lemma: dependencies of `M` = dependencies of the row-`r`-zeroed matrix that vanish at `r`. -/
theorem peel_dep_iff {m n : Nat} (M : Mat K m n) (r : Fin m) (j : Fin n)
    (hr : M r j ≠ 0) (honly : ∀ i, i ≠ r → M i j = 0) (c : Fin m → K) :
    IsDep M c ↔ (IsDep (zeroRow M r) c ∧ c r = 0) := by
  constructor
  · intro h
    have hc := dep_forces_zero M r j hr honly h
    have hcl : clr c r = c := by
      funext i
      unfold clr
      by_cases hi : i = r
      · subst hi; simp [hc]
      · simp [hi]
    refine ⟨(dep_zeroRow_iff M r c).mpr ?_, hc⟩
    rw [hcl]; exact h
  · rintro ⟨h, hc⟩
    have hcl : clr c r = c := by
      funext i
      unfold clr
      by_cases hi : i = r
      · subst hi; simp [hc]
      · simp [hi]
    have := (dep_zeroRow_iff M r c).mp h
    rw [hcl] at this
    exact this

/-! ### Part 2: Markowitz first-step identity -/

/-- One elimination step with pivot `(r, c)`: every other row loses `(M i c / M r c)` times row `r`. -/
def elim {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) : Mat K m n :=
  fun i j => if i = r then M i j else M i j - (M i c / M r c) * M r j

def allPairs (m n : Nat) : List (Fin m × Fin n) :=
  (List.finRange m).flatMap fun i => (List.finRange n).map fun j => (i, j)

def rowLen {m n : Nat} (M : Mat K m n) (r : Fin m) : Nat :=
  (List.finRange n).countP fun j => decide (M r j ≠ 0)

def colDeg {m n : Nat} (M : Mat K m n) (c : Fin n) : Nat :=
  (List.finRange m).countP fun i => decide (M i c ≠ 0)

/-- Markowitz score `(row_len − 1)(col_deg − 1)`. -/
def score {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) : Nat :=
  (rowLen M r - 1) * (colDeg M c - 1)

/-- Positions the step can touch off the pivot row and column. -/
def touched {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) : Fin m × Fin n → Bool :=
  fun p => decide (p.1 ≠ r ∧ M p.1 c ≠ 0) && decide (p.2 ≠ c ∧ M r p.2 ≠ 0)

/-- Fill-in: positions off the pivot row/column that were zero and become nonzero. -/
def filled {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) : Fin m × Fin n → Bool :=
  fun p => decide (p.1 ≠ r ∧ p.2 ≠ c ∧ M p.1 p.2 = 0 ∧ elim M r c p.1 p.2 ≠ 0)

theorem count_pairs {m n : Nat} (a : Fin m → Bool) (b : Fin n → Bool) :
    (allPairs m n).countP (fun p => a p.1 && b p.2) =
      (List.finRange m).countP a * (List.finRange n).countP b := by
  unfold allPairs
  generalize List.finRange m = l1
  induction l1 with
  | nil => simp
  | cons x xs ih =>
    simp only [List.flatMap_cons, List.countP_append, ih, List.countP_cons]
    have : ((List.finRange n).map fun j => (x, j)).countP (fun p => a p.1 && b p.2) =
        (if a x = true then (List.finRange n).countP b else 0) := by
      rw [List.countP_map]
      by_cases hx : a x = true
      · simp [Function.comp_def, hx]
      · simp [Function.comp_def, hx]
    rw [this]
    by_cases hx : a x = true <;> simp [hx, Nat.add_mul, Nat.add_comm]

theorem pivot_count {α : Type} [DecidableEq α] (p : α → Bool) (l : List α) (c : α) (hnd : l.Nodup)
    (hc : c ∈ l) (hp : p c = true) :
    l.countP p = l.countP (fun x => decide (x ≠ c) && p x) + 1 := by
  induction l with
  | nil => simp at hc
  | cons x xs ih =>
    have hnd' := List.nodup_cons.mp hnd
    simp only [List.countP_cons]
    by_cases hx : x = c
    · subst hx
      have : xs.countP (fun y => decide (y ≠ x) && p y) = xs.countP p := by
        apply List.countP_congr
        intro y hy
        have : y ≠ x := fun h => hnd'.1 (h ▸ hy)
        simp [this]
      rw [this]
      simp [hp]
    · have hc' : c ∈ xs := by
        simp only [List.mem_cons] at hc
        rcases hc with h | h
        · exact absurd h.symm hx
        · exact h
      rw [ih hnd'.2 hc']
      by_cases hpx : p x = true <;> simp [hx, hpx] <;> omega

theorem rowLen_pos_split {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) (hr : M r c ≠ 0) :
    rowLen M r = (List.finRange n).countP (fun j => decide (j ≠ c ∧ M r j ≠ 0)) + 1 := by
  unfold rowLen
  have := pivot_count (fun j => decide (M r j ≠ 0)) (List.finRange n) c (List.nodup_finRange n)
    (List.mem_finRange c) (by simp [hr])
  rw [this]
  congr 1

theorem colDeg_split {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) (hr : M r c ≠ 0) :
    colDeg M c = (List.finRange m).countP (fun i => decide (i ≠ r ∧ M i c ≠ 0)) + 1 := by
  unfold colDeg
  have := pivot_count (fun i => decide (M i c ≠ 0)) (List.finRange m) r (List.nodup_finRange m)
    (List.mem_finRange r) (by simp [hr])
  rw [this]
  congr 1

/-- First-step identity: the Markowitz score counts exactly the positions the step can touch. -/
theorem score_eq_count {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) (hr : M r c ≠ 0) :
    (allPairs m n).countP (touched M r c) = score M r c := by
  unfold touched score
  rw [count_pairs (fun i => decide (i ≠ r ∧ M i c ≠ 0)) (fun j => decide (j ≠ c ∧ M r j ≠ 0))]
  rw [rowLen_pos_split M r c hr, colDeg_split M r c hr]
  simp [Nat.mul_comm]

/-- Off the pivot column, positions outside `touched` are unchanged by the step. -/
theorem elim_unchanged {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) (i : Fin m) (j : Fin n)
    (hj : j ≠ c) (h : touched M r c (i, j) = false) : elim M r c i j = M i j := by
  unfold elim
  by_cases hi : i = r
  · simp [hi]
  · simp only [hi, ite_false]
    unfold touched at h
    simp only [Bool.and_eq_false_iff, decide_eq_false_iff_not, _root_.not_and] at h
    rcases h with h | h
    · have : M i c = 0 := Classical.byContradiction fun hne => h hi hne
      rw [this]; grind
    · have : M r j = 0 := Classical.byContradiction fun hne => h hj hne
      rw [this]; grind

theorem filled_imp_touched {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) (p : Fin m × Fin n)
    (h : filled M r c p = true) : touched M r c p = true := by
  rcases Bool.eq_false_or_eq_true (touched M r c p) with ht | ht
  · exact ht
  · exfalso
    unfold filled at h
    simp only [decide_eq_true_eq] at h
    obtain ⟨_, hj, h0, h1⟩ := h
    have := elim_unchanged M r c p.1 p.2 hj ht
    exact h1 (by rw [this]; exact h0)

/-- Fill-in of one step never exceeds the Markowitz score. -/
theorem fill_le_score {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) (hr : M r c ≠ 0) :
    (allPairs m n).countP (filled M r c) ≤ score M r c := by
  rw [← score_eq_count M r c hr]
  exact List.countP_mono_left (fun p _ hp => filled_imp_touched M r c p hp)

/-- If every touched position was zero before the step, the fill-in equals the Markowitz score exactly. -/
theorem fill_eq_score_of_no_prior {m n : Nat} (M : Mat K m n) (r : Fin m) (c : Fin n) (hr : M r c ≠ 0)
    (hz : ∀ i j, touched M r c (i, j) = true → M i j = 0) :
    (allPairs m n).countP (filled M r c) = score M r c := by
  rw [← score_eq_count M r c hr]
  apply Nat.le_antisymm
  · exact List.countP_mono_left (fun p _ hp => filled_imp_touched M r c p hp)
  · apply List.countP_mono_left
    intro p _ hp
    have hp' := hp
    unfold touched at hp'
    simp only [Bool.and_eq_true, decide_eq_true_eq] at hp'
    obtain ⟨⟨hi, hic⟩, hj, hrj⟩ := hp'
    have h0 : M p.1 p.2 = 0 := hz p.1 p.2 hp
    unfold filled
    simp only [decide_eq_true_eq]
    refine ⟨hi, hj, h0, ?_⟩
    unfold elim
    simp only [hi, ite_false, h0]
    intro hcontra
    have hrc := hr
    have : (M p.1 c / M r c) * M r p.2 = 0 := by grind
    have h2 : M p.1 c / M r c ≠ 0 := by
      intro h3
      have : M p.1 c = 0 := by grind
      exact hic this
    grind

end RelationMatrix
