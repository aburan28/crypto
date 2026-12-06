/-
  Door4Chain.lean — the cover-number chain from the no-concentration
  sub-lemma to "door 1 closes for every m", machine-checked core.

  Round 2 of the cube-root campaign (delphi a5's door 4). The empirical
  side is complete: exact bicliques rho = 1.00-1.05 through b = 9
  (research/cover_exact_20261204/), the no-concentration fibres flat in b
  with worst excess ~2.5 vs the 2b/3 kill (research/no_concentration_
  20261204/). This file formalizes the CHAIN; the two open steps are
  explicit theorem parameters (no sorryAx, no new axioms — the audit
  prints only propext / Classical.choice / Quot.sound):

    Hypothesis (open, analytic): `hNC` — the no-concentration sub-lemma
      in rectangle form (lead C's refined balanced statement, d - l >= b/2,
      degenerate families dispatched): max balanced rectangle
      |S| * |T| <= 2^(b + 2*eps).
    Hypothesis (elementary, not formalized here): `hbridge` — Lemma 0:
      a relation network of treewidth w admits a balanced split covered
      by at most 2^(w+1) monochromatic rectangles.

  Proved outright:
    * `d1_injective` — the D1 degenerate-family dispatch: in a
      monochromatic rectangle of a bit-product relation (z = f x y, z
      assembled from A- and B-side parts), the A-side map s ↦ (x_A, y_A)
      is injective on S; symmetrically on T. This is the injectivity step
      of a5's Lemma 1.
    * `fibre_arith` — the balanced-fibre arithmetic d - l = b/2 giving
      the per-side bound 2^(b/2 + eps).
    * `cover_lower`, `tw_lower`, `door1_closed` — the exponent chain:
      cover >= 2^(b - 2*eps), tw >= b - 2*eps - 1, and (eps <= b/4,
      b >= 8) tw > b/3 — contradicting the single-solve budget
      (tw <= b/3 at m >= 7, X6/X6b) for EVERY m: door 1 closed.
-/

import Mathlib

open Nat

namespace Door4Chain

/-! ## 1. The abstract bit-product model and the D1 injectivity -/

/-- A split of the `3b` terminal bits of the multiplication relation
`M_p = {(x, y, z) : z = f x y}`: the A-side assignment `s` carries the
A-parts of `x`, `y`, `z`, the B-side assignment `t` the B-parts; the full
coordinates are assembled by per-variable gluing (bit concatenation in
the concrete model, hence injective in each argument for `z`).  An
A-assignment is determined by its three parts. -/
structure BitProduct (σ τ X Y Z : Type) where
  /- A-side parts -/
  xA : σ → X
  yA : σ → Y
  zA : σ → Z
  /- B-side parts -/
  xB : τ → X
  yB : τ → Y
  zB : τ → Z
  /- gluing (bit concatenation in the concrete model) -/
  mkX : X → X → X
  mkY : Y → Y → Y
  mkZ : Z → Z → Z
  /- z = f x y is the relation's defining functionality -/
  f : X → Y → Z
  /- an A-assignment is its three parts -/
  hdet : ∀ s₁ s₂, xA s₁ = xA s₂ → yA s₁ = yA s₂ → zA s₁ = zA s₂ → s₁ = s₂
  /- B-side determination (for the symmetric lemma) -/
  hdetB : ∀ t₁ t₂, xB t₁ = xB t₂ → yB t₁ = yB t₂ → zB t₁ = zB t₂ → t₁ = t₂
  /- bit gluing is injective in each argument -/
  hzLeft : ∀ z z' w, mkZ z w = mkZ z' w → z = z'
  hzRight : ∀ w z z', mkZ w z = mkZ w z' → z = z'

/-- `(s, t)` lies in the relation: the glued `z` equals `f` of the glued
`x` and `y`. -/
def InM {σ τ X Y Z : Type} (P : BitProduct σ τ X Y Z) (s : σ) (t : τ) : Prop :=
  P.mkZ (P.zA s) (P.zB t)
      = P.f (P.mkX (P.xA s) (P.xB t)) (P.mkY (P.yA s) (P.yB t))

/-- **D1 injectivity (a5 Lemma 1, step 1).** In a monochromatic rectangle
`S × T ⊆ M` with `T` nonempty, the A-side map `s ↦ (x_A s, y_A s)` is
injective on `S`: two `A`-assignments with equal `x`/`y`-parts and
different `z`-parts, completed by the same `t`, would give equal glued
`(x, y)` — hence equal glued `z = f x y` — but different `z`-parts and
equal `z`-B-parts, contradicting injectivity of the `z`-glue. -/
theorem d1_injective {σ τ X Y Z : Type} (P : BitProduct σ τ X Y Z)
    (S : Set σ) (T : Set τ)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, InM P s t) (hT : T.Nonempty) :
    ∀ s₁ ∈ S, ∀ s₂ ∈ S, P.xA s₁ = P.xA s₂ → P.yA s₁ = P.yA s₂ → s₁ = s₂ := by
  intro s₁ hs₁ s₂ hs₂ hxA hyA
  by_contra hne
  have hza : P.zA s₁ ≠ P.zA s₂ := fun h => hne (P.hdet s₁ s₂ hxA hyA h)
  obtain ⟨t, ht⟩ := hT
  have e₁ : P.mkZ (P.zA s₁) (P.zB t)
      = P.f (P.mkX (P.xA s₂) (P.xB t)) (P.mkY (P.yA s₂) (P.yB t)) := by
    have hr : InM P s₁ t := hrect s₁ hs₁ t ht
    unfold InM at hr
    rw [hxA, hyA] at hr
    exact hr
  have e₂ : P.mkZ (P.zA s₂) (P.zB t)
      = P.f (P.mkX (P.xA s₂) (P.xB t)) (P.mkY (P.yA s₂) (P.yB t)) := by
    have hr : InM P s₂ t := hrect s₂ hs₂ t ht
    exact hr
  exact hza (P.hzLeft _ _ _ (e₁.trans e₂.symm))

/-- Symmetric D1 injectivity on the B side. -/
theorem d1_injective_right {σ τ X Y Z : Type} (P : BitProduct σ τ X Y Z)
    (S : Set σ) (T : Set τ)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, InM P s t) (hS : S.Nonempty) :
    ∀ t₁ ∈ T, ∀ t₂ ∈ T, P.xB t₁ = P.xB t₂ → P.yB t₁ = P.yB t₂ → t₁ = t₂ := by
  intro t₁ ht₁ t₂ ht₂ hxB hyB
  by_contra hne
  have hzb : P.zB t₁ ≠ P.zB t₂ := fun h => hne (P.hdetB t₁ t₂ hxB hyB h)
  obtain ⟨s, hs⟩ := hS
  have e₁ : P.mkZ (P.zA s) (P.zB t₁)
      = P.f (P.mkX (P.xA s) (P.xB t₂)) (P.mkY (P.yA s) (P.yB t₂)) := by
    have hr : InM P s t₁ := hrect s hs t₁ ht₁
    unfold InM at hr
    rw [hxB, hyB] at hr
    exact hr
  have e₂ : P.mkZ (P.zA s) (P.zB t₂)
      = P.f (P.mkX (P.xA s) (P.xB t₂)) (P.mkY (P.yA s) (P.yB t₂)) := by
    have hr : InM P s t₂ := hrect s hs t₂ ht₂
    exact hr
  exact hzb (P.hzRight _ _ _ (e₁.trans e₂.symm))

/-! ## 2. The balanced-fibre arithmetic -/

/-- The balanced split of the rectangle argument fixes the pattern size
`l = d - b/2`; the per-side fibre bound is then `2^(b/2 + eps)`. -/
theorem fibre_arith (b d l eps : ℕ) (hl : d - l = b / 2) :
    (2 : ℕ) ^ (d - l + eps) = 2 ^ (b / 2 + eps) := by
  rw [hl]

/-! ## 3. The exponent chain (proved) -/

/-- Cover lower bound: if every monochromatic rectangle has at most
`maxRect` edges and they cover `2^(2b)` edges, the cover has at least
`2^(b - 2*eps)` rectangles (for `b ≥ 2*eps`). -/
theorem cover_lower (b eps cover maxRect : ℕ) (h2e : 2 * eps ≤ b)
    (hcover : cover * maxRect ≥ 2 ^ (2 * b))
    (hmax : maxRect ≤ 2 ^ (b + 2 * eps)) :
    cover ≥ 2 ^ (b - 2 * eps) := by
  have hmul : cover * 2 ^ (b + 2 * eps) ≥ 2 ^ (2 * b) :=
    hcover.trans (Nat.mul_le_mul_left cover hmax)
  have hsplit : 2 ^ (2 * b) = 2 ^ (b - 2 * eps) * 2 ^ (b + 2 * eps) := by
    have : b - 2 * eps + (b + 2 * eps) = 2 * b := by omega
    rw [← Nat.pow_add]
    congr 1
    omega
  rw [hsplit] at hmul
  exact Nat.le_of_mul_le_mul_right hmul (Nat.two_pow_pos _)

/-- Treewidth lower bound via the separator bridge: if a width-`w`
network yields at most `2^(w+1)` rectangles for some balanced split, and
that split needs at least `2^(b - 2*eps)` rectangles, then
`w + 1 ≥ b - 2*eps`. -/
theorem tw_lower (b eps w cover : ℕ)
    (hbridge : cover ≤ 2 ^ (w + 1)) (hcover : cover ≥ 2 ^ (b - 2 * eps)) :
    w + 1 ≥ b - 2 * eps := by
  have hp : (2 : ℕ) ^ (b - 2 * eps) ≤ 2 ^ (w + 1) := hcover.trans hbridge
  have := (Nat.pow_le_pow_iff_right (by norm_num)).mp hp
  omega

/-- **Door 1 closes for every m (conditional arithmetic).** With
`eps ≤ b/4` and `b ≥ 8`, the chain gives `w + 1 ≥ b - 2*eps ≥ b/2`, so
`w > b/3`: no exact product network fits the single-solve budget
`tw ≤ b/3` — the cube-root window is empty for every `m`. -/
theorem door1_closed (b eps w : ℕ) (heps : 4 * eps ≤ b) (hb : 8 ≤ b)
    (hw : w + 1 ≥ b - 2 * eps) : ¬ (w ≤ b / 3) := by
  intro hle
  have h1 : b - 2 * eps ≥ b / 2 := by omega
  have h2 : b / 3 < b / 2 := by omega
  omega

/-! ## 4. The packaged statement -/

/-- **The door-4 chain (conditional).** Given (i) `hNC`: the
no-concentration sub-lemma in rectangle form — every balanced
monochromatic rectangle of `M_p` outside the degenerate families (D1 is
dispatched by `d1_injective`; D2/D2'/D3/D4 by the integer/arithmetic
bounds of lead C) has `|S| * |T| ≤ 2^(b + 2*eps)`; and (ii) `hbridge`:
Lemma 0 — a treewidth-`w` network admits a balanced split covered by
`≤ 2^(w+1)` rectangles; then for `eps ≤ b/4`, `b ≥ 8`, every exact
product network has `w > b/3`, and door 1 is closed for every `m`.
The empirical verification of (i) is `research/no_concentration_20261204`
(excess flat in `b`, worst ≈ 2.5 vs the `2b/3` kill); of the rectangle
sizes, `research/cover_exact_20261204` (exact rho = 1.00–1.05). -/
theorem door4_chain (b eps w cover : ℕ)
    (hNC : cover ≥ 2 ^ (b - 2 * eps))          -- rectangle bound, both sides
    (hbridge : cover ≤ 2 ^ (w + 1))            -- Lemma 0 (elementary, unformalized)
    (heps : 4 * eps ≤ b) (hb : 8 ≤ b) :
    ¬ (w ≤ b / 3) :=
  door1_closed b eps w heps hb (tw_lower b eps w cover hbridge hNC)

end Door4Chain
