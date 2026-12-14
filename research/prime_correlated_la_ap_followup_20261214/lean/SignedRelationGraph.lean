/-!
# Signed-graph relation matrices: switching, peeling to a fixpoint, and the weight-2 cycle cases

Zero dependencies: core Lean 4 only (toolchain `leanprover/lean4:v4.35.0`), no Mathlib.

Scope. The study `research/prime_correlated_la_ap_followup_20261214` (PR isogeny-labs/crypto#8170) tests
whether the `ap_chain` m = 2 relation-matrix deviation of isogeny-labs/crypto#8148 is an artifact. At `m = 2`
a relation row `R = s_i P_i + s_j P_j` is a **signed edge** of a graph on the factor base, and the study's
central identity (identity I of `PROTOCOL.md`, char `K` ≠ 2) is

    rank = (# non-isolated columns) − (# balanced components containing an edge),

a *balanced* component being one that some switching `σ : columns → K^×` turns into an ordinary
(`+1, −1`)-signed incidence matrix. This file proves the algebraic facts that identity makes use of, in
left-null-space form (`IsDep`), so that no notion of rank or dimension is needed:

1. **Row order is immaterial** (`dep_append_comm`, `combo_append`). A left dependency of a list of rows
   transports to any concatenation order. The dependency space — hence the rank, hence every statistic in
   this study — is a function of the row *multiset* only. This is the formal content of control A1: the probe
   order can act only by changing *which* rows are collected, never by reordering a fixed collection.
2. **Switching invariance** (`dep_switch_iff`). Scaling column `j` by a unit `σ j` leaves the left null space
   pointwise unchanged, so "balanced" is well defined and switching cannot change the rank.
3. **Peeling to a fixpoint** (`peel_chain_dep_trivial`, `peel_chain_independent`). If the rows admit a
   *peel chain* — each row in turn has a column where it is the only nonzero entry among itself and the rows
   after it — then the only left dependency is zero. isogeny-labs/crypto#8148 proved one peeling step and
   recorded "iterated peeling to a fixpoint" as an open gap; this closes that gap by induction on the chain.
   A forest of signed edges admits such a chain (peel a leaf at a time), so every forest component
   contributes `size − 1` independent rows.
4. **The weight-2 cycle cases** (`parallel_independent`, `parallel_pm_independent`,
   `balanced_triangle_dep`, `unbalanced_triangle_independent`). Two parallel signed edges on the same pair
   are independent exactly when their sign products differ, which for `±1` signs needs `(2 : K) ≠ 0` — this
   is where characteristic `≠ 2` enters identity I. A balanced triangle carries an explicit dependency; an
   unbalanced one does not.

**Recorded gaps, not proved here.** (a) The counting form of identity I needs rank–nullity and
`dim`-counting (Mathlib), so it is *checked numerically instead*: `native/apctl` computes both sides for
every matrix of every panel — `rank_uf` from union-find plus balance, `rank_gauss` from exact Gaussian
elimination over `F_r` — and a mismatch voids the cell (0 mismatches were recorded; see `REPORT.md`).
(b) "A forest admits a peel chain" is the combinatorial half of item 3 and is not formalized; only the
algebraic half (peel chain ⇒ trivial null space) is. (c) The lemmas hold over any `Lean.Grind.Field` with
decidable equality; `F_r` for prime `r` is such a field, but that instance is not constructed here.
-/
open Lean.Grind
set_option linter.unusedSectionVars false

namespace SignedRelationGraph

variable {K : Type} [Field K] [DecidableEq K]
variable {n : Nat}

/-- A row of the relation matrix: a coefficient per factor-base column. -/
abbrev Row (K : Type) (n : Nat) := Fin n → K

/-- `combo cs rs j` is the `j`-th column entry of `Σ cs[i] • rs[i]`. Extra coefficients or rows are ignored
(the statements below all carry the matching-length hypothesis where it matters). -/
def combo (cs : List K) (rs : List (Row K n)) (j : Fin n) : K :=
  match cs, rs with
  | c :: cs', r :: rs' => c * r j + combo cs' rs' j
  | _, _ => 0

/-- `cs` is a left dependency of `rs`. -/
def IsDep (cs : List K) (rs : List (Row K n)) : Prop := ∀ j, combo cs rs j = 0

@[simp] theorem combo_nil_left (rs : List (Row K n)) (j : Fin n) : combo ([] : List K) rs j = 0 := by
  cases rs <;> rfl

@[simp] theorem combo_nil_right (cs : List K) (j : Fin n) : combo cs ([] : List (Row K n)) j = 0 := by
  cases cs <;> rfl

@[simp] theorem combo_cons (c : K) (cs : List K) (r : Row K n) (rs : List (Row K n)) (j : Fin n) :
    combo (c :: cs) (r :: rs) j = c * r j + combo cs rs j := rfl

/-! ### 1. The dependency space depends on the row multiset, not on the order -/

theorem combo_append (cs₁ : List K) (rs₁ : List (Row K n)) (cs₂ : List K) (rs₂ : List (Row K n))
    (h : cs₁.length = rs₁.length) (j : Fin n) :
    combo (cs₁ ++ cs₂) (rs₁ ++ rs₂) j = combo cs₁ rs₁ j + combo cs₂ rs₂ j := by
  induction cs₁ generalizing rs₁ with
  | nil =>
    cases rs₁ with
    | nil => simp only [List.nil_append, combo_nil_left]; grind
    | cons _ _ => simp at h
  | cons c cs ih =>
    cases rs₁ with
    | nil => simp at h
    | cons r rs =>
      have hl : cs.length = rs.length := by simpa using h
      simp only [List.cons_append, combo_cons, ih rs hl]
      grind

/-- Row order is immaterial: a dependency of `rs₁ ++ rs₂` is one of `rs₂ ++ rs₁` with the blocks swapped. -/
theorem dep_append_comm (cs₁ : List K) (rs₁ : List (Row K n)) (cs₂ : List K) (rs₂ : List (Row K n))
    (h₁ : cs₁.length = rs₁.length) (h₂ : cs₂.length = rs₂.length) :
    IsDep (cs₁ ++ cs₂) (rs₁ ++ rs₂) ↔ IsDep (cs₂ ++ cs₁) (rs₂ ++ rs₁) := by
  constructor
  · intro hd j
    have h := hd j
    rw [combo_append _ _ _ _ h₁] at h
    rw [combo_append _ _ _ _ h₂]
    grind
  · intro hd j
    have h := hd j
    rw [combo_append _ _ _ _ h₂] at h
    rw [combo_append _ _ _ _ h₁]
    grind

/-! ### 2. Switching: scaling columns by units -/

/-- Switching a row by `σ`: scale every column `j` by `σ j`. -/
def switch (σ : Fin n → K) (r : Row K n) : Row K n := fun j => r j * σ j

theorem combo_switch (σ : Fin n → K) (cs : List K) (rs : List (Row K n)) (j : Fin n) :
    combo cs (rs.map (switch σ)) j = combo cs rs j * σ j := by
  induction cs generalizing rs with
  | nil => simp only [combo_nil_left]; grind
  | cons c cs ih =>
    cases rs with
    | nil => simp only [List.map_nil, combo_nil_right]; grind
    | cons r rs => simp only [List.map_cons, combo_cons, ih rs, switch]; grind

/-- A switching by units leaves the left null space pointwise unchanged, so it cannot change the rank and
`balanced` is a well-defined property of the signed graph. -/
theorem dep_switch_iff (σ : Fin n → K) (hσ : ∀ j, σ j ≠ 0) (cs : List K) (rs : List (Row K n)) :
    IsDep cs (rs.map (switch σ)) ↔ IsDep cs rs := by
  constructor <;> intro hd j
  · have := hd j
    rw [combo_switch] at this
    grind [hσ j]
  · rw [combo_switch, hd j]
    grind

/-! ### 3. Peeling to a fixpoint -/

/-- `rs` admits a **peel chain**: the head has a column where it is the only nonzero entry among itself and
every row after it, and the tail admits one too. -/
def PeelChain : List (Row K n) → Prop
  | [] => True
  | r :: rs => (∃ j, r j ≠ 0 ∧ ∀ q ∈ rs, q j = 0) ∧ PeelChain rs

theorem combo_eq_zero_of_col_zero (cs : List K) (rs : List (Row K n)) (j : Fin n)
    (h : ∀ q ∈ rs, q j = 0) : combo cs rs j = 0 := by
  induction cs generalizing rs with
  | nil => simp only [combo_nil_left]
  | cons c cs ih =>
    cases rs with
    | nil => simp only [combo_nil_right]
    | cons r rs =>
      have hr : r j = 0 := h r (by simp)
      have ht : ∀ q ∈ rs, q j = 0 := fun q hq => h q (by simp [hq])
      simp only [combo_cons, hr, ih rs ht]
      grind

/-- **Iterated peeling (the gap isogeny-labs/crypto#8148 recorded).** A peel chain has only the zero left
dependency: peeling removes one row per step and reaches the empty matrix. -/
theorem peel_chain_dep_trivial :
    ∀ (rs : List (Row K n)) (cs : List K), PeelChain rs → cs.length = rs.length → IsDep cs rs →
      ∀ x ∈ cs, x = 0 := by
  intro rs
  induction rs with
  | nil => intro cs _ hlen _ x hx; cases cs with
    | nil => simp at hx
    | cons _ _ => simp at hlen
  | cons r rs ih =>
    intro cs hpc hlen hdep x hx
    cases cs with
    | nil => simp at hlen
    | cons c cs =>
      obtain ⟨⟨j, hrj, hzero⟩, hpc'⟩ := hpc
      have hlen' : cs.length = rs.length := by simpa using hlen
      -- the private column forces the head coefficient to vanish
      have hc : c = 0 := by
        have h0 := hdep j
        rw [combo_cons, combo_eq_zero_of_col_zero cs rs j hzero] at h0
        grind
      -- with `c = 0` the tail is itself a dependency
      have hdep' : IsDep cs rs := by
        intro k
        have := hdep k
        rw [combo_cons, hc] at this
        grind
      have := ih cs hpc' hlen' hdep'
      cases hx with
      | head => exact hc
      | tail _ hmem => exact this x hmem

/-- Restatement: the rows of a peel chain are linearly independent on the left. With the standard
"trivial left null space ⇒ full row rank" step (rank–nullity, a recorded gap) this gives
`rank = rs.length`, so a forest of signed edges contributes `size − 1` independent rows per component. -/
theorem peel_chain_independent (rs : List (Row K n)) (cs : List K)
    (hpc : PeelChain rs) (hlen : cs.length = rs.length) (hdep : IsDep cs rs) :
    cs = List.replicate cs.length 0 := by
  have hz := peel_chain_dep_trivial rs cs hpc hlen hdep
  exact List.eq_replicate_iff.mpr ⟨rfl, hz⟩

/-! ### 4. Weight-2 rows: the signed edges -/

/-- The signed edge `s_i • e_i + s_j • e_j`. -/
def edge (i j : Fin n) (si sj : K) : Row K n :=
  fun k => if k = i then si else if k = j then sj else 0

@[simp] theorem edge_at_i (i j : Fin n) (si sj : K) : edge i j si sj i = si := by simp [edge]

@[simp] theorem edge_at_j (i j : Fin n) (si sj : K) (h : j ≠ i) : edge i j si sj j = sj := by
  simp [edge, h]

theorem edge_at_other (i j k : Fin n) (si sj : K) (hi : k ≠ i) (hj : k ≠ j) :
    edge i j si sj k = 0 := by simp [edge, hi, hj]

/-- **Parallel signed edges.** Two rows on the same column pair are left-independent exactly when their
sign products differ (`s − t ≠ 0`). In signed-graph terms the 2-cycle is *unbalanced*, and it then
contributes `2` to the rank instead of `1`. -/
theorem parallel_independent (i j : Fin n) (hij : j ≠ i) (s t : K) (hst : s - t ≠ 0)
    (a b : K) (hdep : IsDep [a, b] [edge i j 1 s, edge i j 1 t]) : a = 0 ∧ b = 0 := by
  have hi := hdep i
  have hj := hdep j
  simp only [combo_cons, combo_nil_left, edge] at hi hj
  grind

/-- The `±1` case: this is exactly where identity I needs characteristic `≠ 2`. -/
theorem parallel_pm_independent (i j : Fin n) (hij : j ≠ i) (h2 : (1 : K) + 1 ≠ 0)
    (a b : K) (hdep : IsDep [a, b] [edge i j 1 1, edge i j 1 (-1)]) : a = 0 ∧ b = 0 :=
  parallel_independent i j hij 1 (-1) (by grind) a b hdep

/-- **A balanced triangle is dependent.** Three ordinary incidence rows on `{a,b,c}` satisfy
`r₁ + r₂ − r₃ = 0`, so a balanced component with a cycle has a rank deficit — the `− balanced` term of
identity I. -/
theorem balanced_triangle_dep (a b c : Fin n) (hab : a ≠ b) (hbc : b ≠ c) (hac : a ≠ c) :
    IsDep (([1, 1, -1] : List K))
      (([edge a b 1 (-1), edge b c 1 (-1), edge a c 1 (-1)] : List (Row K n))) := by
  intro k
  simp only [combo_cons, combo_nil_left, edge]
  grind

/-- **An unbalanced triangle is independent.** Flipping one sign (all-`+1` rows) destroys the dependency
whenever `2 ≠ 0`, so the component contributes its full column count to the rank. -/
theorem unbalanced_triangle_independent (a b c : Fin n) (hab : a ≠ b) (hbc : b ≠ c) (hac : a ≠ c)
    (h2 : (1 : K) + 1 ≠ 0) (x y z : K)
    (hdep : IsDep [x, y, z] (([edge a b 1 1, edge b c 1 1, edge a c 1 1] : List (Row K n)))) :
    x = 0 ∧ y = 0 ∧ z = 0 := by
  have ha := hdep a
  have hb := hdep b
  have hc := hdep c
  simp only [combo_cons, combo_nil_left, edge] at ha hb hc
  grind

end SignedRelationGraph
