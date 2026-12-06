/-
  ModelLink.lean — the completing set of a row is bounded by an input-pair fibre.

  The chain's per-row input is a bound on `completes rel s`: the number of
  B-side assignments that complete a fixed A-side assignment `s`.  In the
  abstract bit-product model (`Door4Chain.BitProduct`) the glue
  `mkZ (zA s) (zB t)` is injective in its second argument, since it is the
  `z = f x y` relation: for fixed `s` and fixed B-side *inputs* `(xB, yB)`
  the value `z` — hence `zB t` — is determined.  So `t ↦ (xB t, yB t)` is
  injective on the completing set, and the completing set is no larger than
  the set of input pairs whose `z`-A-part is `zA s`:

      |completes s| ≤ # { (u, v) : zApart (f (mkX (xA s) u) (mkY (yA s) v)) = zA s }.

  The right-hand side is an *input-pair fibre*: a subcube of the B-side input
  bits, pattern the A-side `z`-bits.  That is where the fibre bounds of
  `D2Fibre.lean` and `D4Fibre.lean` live — this file is the link from the
  chain's `completes` to those fibres.

  Proved here:

    * `inputFibre` — the input-pair fibre of a row.
    * `completes_card_le_inputFibre` — the injection, hence the bound; it
      needs one structural hypothesis, `zApart (mkZ a b) = a` (the read-off
      of the A-part of the glue, which the concrete split provides).
    * `rectangle_bound_of_input_fibre` — one row whose input fibre is at most
      `2^(d−l+eps)`, every column's completing set at most the same, and the
      rectangle is bounded by `2^(b+2 eps)` (the one-sided rectangle bound
      with the fibre replaced by the input fibre).
    * `toy_*` — the smallest instance of `BitProduct` (`Fin 1` on each side,
      two-bit parts): one completing `t`, four input pairs, `1 ≤ 4`.

  What this does not do.  It does not bound the input fibre itself: on an
  arbitrary separator restriction the free input bits are an arbitrary
  subset, and that bound is the open `hScale`.  What it does is make the
  chain's `completes` a *fibre count* — the gap the README's section 14/17
  readings called "model link".

  Imports `Door4Chain`, `RectangleOneSided`.  Audit: model_link_audit.log
  (standard axioms, no sorryAx).
-/

import Door4Chain
import RectangleOneSided

open Classical

namespace ModelLink

open Door4Chain RectangleFibre RectangleOneSided

variable {σ τ X Y Z : Type} [Fintype σ] [Fintype τ] [Fintype X] [Fintype Y]

/-- The input-pair fibre of a row: the B-side input pairs whose glue has the
row's `z`-A-part. -/
noncomputable def inputFibre (P : BitProduct σ τ X Y Z) (zApart : Z → Z) (s : σ) :
    Finset (X × Y) :=
  Finset.univ.filter (fun p : X × Y =>
    zApart (P.f (P.mkX (P.xA s) p.1) (P.mkY (P.yA s) p.2)) = P.zA s)

omit [Fintype σ] in
/-- **The model link.**  The completing set of a row injects into the row's
input-pair fibre: `|completes s| ≤ |inputFibre s|`. -/
theorem completes_card_le_inputFibre (P : BitProduct σ τ X Y Z) (zApart : Z → Z)
    (hapr : ∀ a b, zApart (P.mkZ a b) = a) [DecidableEq Z] [DecidableRel (InM P)]
    (s : σ) :
    (completes (InM P) s).card ≤ (inputFibre P zApart s).card := by
  classical
  refine Finset.card_le_card_of_injOn (fun t : τ => (P.xB t, P.yB t)) ?_ ?_
  · -- the image lies in the input fibre
    intro t ht
    have ht' : InM P s t := by simpa [completes] using ht
    simp only [inputFibre, Finset.mem_coe, Finset.mem_filter]
    refine ⟨Finset.mem_univ _, ?_⟩
    have h := ht'
    unfold InM at h
    rw [← h, hapr]
  · -- injectivity on the completing set
    intro t₁ ht₁ t₂ ht₂ heq
    have h₁ : InM P s t₁ := by simpa [completes] using ht₁
    have h₂ : InM P s t₂ := by simpa [completes] using ht₂
    have hxB : P.xB t₁ = P.xB t₂ := congrArg Prod.fst heq
    have hyB : P.yB t₁ = P.yB t₂ := congrArg Prod.snd heq
    unfold InM at h₁ h₂
    have hzB : P.zB t₁ = P.zB t₂ :=
      P.hzRight (P.zA s) (P.zB t₁) (P.zB t₂) (by rw [h₁, h₂, hxB, hyB])
    exact P.hdetB t₁ t₂ hxB hyB hzB

/-- **The rectangle bound from one input fibre.**  One row whose input fibre
is at most `2^(d−l+eps)`, every column's completing set at most the same, and
the rectangle has at most `2^(b + 2 eps)` points. -/
theorem rectangle_bound_of_input_fibre (P : BitProduct σ τ X Y Z) (zApart : Z → Z)
    (hapr : ∀ a b, zApart (P.mkZ a b) = a) [DecidableEq Z] [DecidableRel (InM P)]
    (S : Finset σ) (T : Finset τ) (b d l eps : ℕ) (hl : d - l = b / 2)
    (hrect : ∀ s ∈ S, ∀ t ∈ T, InM P s t)
    (hrow : ∃ s ∈ S, (inputFibre P zApart s).card ≤ 2 ^ (d - l + eps))
    (hcol : ∀ t ∈ T, (completesLeft (InM P) t).card ≤ 2 ^ (d - l + eps)) :
    S.card * T.card ≤ 2 ^ (b + 2 * eps) := by
  classical
  obtain ⟨s₀, hs₀, hb₀⟩ := hrow
  have hrow' : ∃ s ∈ S, (completes (InM P) s).card ≤ 2 ^ (d - l + eps) := by
    refine ⟨s₀, hs₀, ?_⟩
    exact (completes_card_le_inputFibre P zApart hapr s₀).trans hb₀
  have h1 : S.card * T.card ≤ 2 ^ (d - l + eps) * 2 ^ (d - l + eps) :=
    rectangle_bound_one_sided (InM P) S T _ _ hrect hrow' hcol
  rw [← pow_add] at h1
  refine h1.trans (Nat.pow_le_pow_right (by norm_num) ?_)
  have h2 : 2 * (d - l) ≤ b := by omega
  omega

/-! ## A toy -/

/-- The smallest non-degenerate instance: one assignment on each side, the
glued value in `Fin 1` (so the gluing is trivially injective), inputs in
`Fin 2`, `z = f x y = 0`. -/
def toyP : BitProduct (Fin 1) (Fin 1) (Fin 2) (Fin 2) (Fin 1) where
  xA _ := 0
  yA _ := 0
  zA _ := 0
  xB _ := 0
  yB _ := 0
  zB _ := 0
  mkX a _ := a
  mkY a _ := a
  mkZ _ _ := 0
  f _ _ := 0
  hdet := fun _ _ _ _ _ => Subsingleton.elim _ _
  hdetB := fun _ _ _ _ _ => Subsingleton.elim _ _
  hzLeft := fun _ _ _ _ => Subsingleton.elim _ _
  hzRight := fun _ _ _ _ => Subsingleton.elim _ _

instance : DecidableRel (InM toyP) := fun s t => by unfold InM; infer_instance

/-- The row `0` is completed by one `t`, and its input fibre is all four
pairs: `1 ≤ 4`. -/
theorem toy_link :
    (completes (InM toyP) 0).card ≤ (inputFibre toyP id 0).card :=
  completes_card_le_inputFibre toyP id (fun _ _ => Subsingleton.elim _ _) 0

end ModelLink
