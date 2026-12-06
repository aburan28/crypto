/-
  BitSplit.lean — the model link at the bit level.

  `ModelLink.lean` proved, in the abstract bit-product model, that a row's
  completing set injects into an input-pair fibre, under the read-off
  hypothesis `zApart (mkZ a b) = a`.  This file gives that read-off
  concretely: the terminals are the `b` bits of `x`, `y`, `z`; a split puts
  the position sets `X_A`, `Y_A`, `Z_A` on the A side; a side assignment is a
  bit-vector supported on its side; the glue is the pointwise OR; and the
  relation is `z = x·y mod p`.

  Then for a row `s` the completing `t` are in bijection with the B-side
  input pairs whose `Z_A`-pattern matches the row's — exactly the object the
  chain's `hfib` bounds.  The `z`-B part is forced, so each matching pair has
  exactly one completing `t`.

  Proved here:

    * `glue_apply_mem`, `glue_apply_notmem` — the glue reads the supported
      side.
    * `completes_card_eq_pairFibre` — the completing set of a row has the
      same cardinality as the pair fibre
      `{ (u,v) : ∀ i ∈ Z_A, (x·y mod p) i = s_z i }`.
    * `toy_two_bits` — the identity at `b = 2`, `p = 3`, `X_A = Y_A = {0}`,
      `Z_A = {1}`, for every row.

  What this gives.  The read-off hypothesis of `ModelLink` is not an extra
  assumption at the bit level: with the natural split it holds by
  construction, and the completing set *is* the cube fibre that
  `D2Model`/`D4General` bound.  What it does not do: connect the abstract
  split to the chain's constraint-system model (the network semantics); this
  is the bit-level instance only.

  Audit: see bit_split_audit.log (standard axioms, no sorryAx).
-/

import Mathlib

open Classical

namespace BitSplit

variable {b p : ℕ}

/-- A side assignment: a bit-vector supported on `S`. -/
def Side (S : Finset (Fin b)) := {v : Fin b → Bool // ∀ i, i ∉ S → v i = false}

noncomputable instance sideFintype (S : Finset (Fin b)) : Fintype (Side S) := by
  classical
  exact Subtype.fintype _

noncomputable instance sideDecEq (S : Finset (Fin b)) : DecidableEq (Side S) :=
  Classical.decEq _

/-- The glue of an A-side and a B-side vector (disjoint supports): pointwise OR. -/
def glue {S : Finset (Fin b)} (v : Side S) (w : Side Sᶜ) : Fin b → Bool :=
  fun i => v.val i || w.val i

theorem glue_apply_mem {S : Finset (Fin b)} (v : Side S) (w : Side Sᶜ) {i : Fin b}
    (hi : i ∈ S) : glue v w i = v.val i := by
  have hni : i ∉ Sᶜ := by simpa using hi
  unfold glue
  rw [w.property i hni, Bool.or_false]

theorem glue_apply_notmem {S : Finset (Fin b)} (v : Side S) (w : Side Sᶜ) {i : Fin b}
    (hi : i ∉ S) : glue v w i = w.val i := by
  unfold glue
  rw [v.property i hi, Bool.false_or]

/-- The A-side assignment in the split. -/
abbrev ASide (XA YA ZA : Finset (Fin b)) := Side XA × Side YA × Side ZA

/-- The B-side assignment in the split. -/
abbrev BSide (XA YA ZA : Finset (Fin b)) := Side XAᶜ × Side YAᶜ × Side ZAᶜ

/-- The relation: the glued point is a point of `M_p`. -/
def rel (XA YA ZA : Finset (Fin b)) (s : ASide XA YA ZA) (t : BSide XA YA ZA) : Prop :=
  ∀ i : Fin b,
    glue s.2.2 t.2.2 i
      = (Nat.ofBits (glue s.1 t.1) * Nat.ofBits (glue s.2.1 t.2.1) % p).testBit i

/-- The pair fibre of a row: the B-side input pairs whose `Z_A`-pattern agrees
with the row's `z`-A part. -/
noncomputable def pairFibre (XA YA ZA : Finset (Fin b)) (s : ASide XA YA ZA) :
    Finset (Side XAᶜ × Side YAᶜ) :=
  Finset.univ.filter (fun u =>
    ∀ i ∈ ZA,
      (Nat.ofBits (glue s.1 u.1) * Nat.ofBits (glue s.2.1 u.2) % p).testBit i
        = s.2.2.val i)

/-- **The model link at the bit level.**  The completing set of a row has the
same cardinality as its pair fibre. -/
theorem completes_card_eq_pairFibre (XA YA ZA : Finset (Fin b)) (s : ASide XA YA ZA) :
    (Finset.univ.filter (fun t : BSide XA YA ZA => rel (p := p) XA YA ZA s t)).card
      = (pairFibre (p := p) XA YA ZA s).card := by
  classical
  refine Finset.card_bij
    (fun (t : BSide XA YA ZA) _ => (t.1, t.2.1)) ?_ ?_ ?_
  · -- the image lies in the pair fibre
    intro t ht
    beta_reduce
    have hrel : rel (p := p) XA YA ZA s t := (Finset.mem_filter.mp ht).2
    simp only [pairFibre, Finset.mem_filter, Finset.mem_univ, true_and]
    intro i hi
    have h := hrel i
    rw [glue_apply_mem s.2.2 t.2.2 hi] at h
    exact h.symm
  · -- injectivity: the z-B part is forced
    intro t₁ ht₁ t₂ ht₂ heq
    beta_reduce at heq
    have h1 : rel (p := p) XA YA ZA s t₁ := (Finset.mem_filter.mp ht₁).2
    have h2 : rel (p := p) XA YA ZA s t₂ := (Finset.mem_filter.mp ht₂).2
    obtain ⟨hx, hy⟩ := Prod.mk.inj heq
    have hz : t₁.2.2 = t₂.2.2 := by
      apply Subtype.ext
      funext i
      by_cases hi : i ∈ ZA
      · -- the A-z side: both B-vectors vanish off ZAᶜ
        have hi' : i ∉ ZAᶜ := by simpa using hi
        rw [t₁.2.2.property i hi', t₂.2.2.property i hi']
      · -- the B-z side: both equal the computed bits, which agree
        have hi' : i ∈ ZAᶜ := by simpa using hi
        have e1 := h1 i
        have e2 := h2 i
        rw [glue_apply_notmem s.2.2 t₁.2.2 hi] at e1
        rw [glue_apply_notmem s.2.2 t₂.2.2 hi] at e2
        rw [← hx, ← hy] at e2
        exact e1.trans e2.symm
    exact Prod.ext hx (Prod.ext hy hz)
  · -- surjectivity: build the forced z-B part
    rintro ⟨u1, u2⟩ hu
    simp only [pairFibre, Finset.mem_filter, Finset.mem_univ, true_and] at hu
    let C : Fin b → Bool := fun i =>
      (Nat.ofBits (glue s.1 u1) * Nat.ofBits (glue s.2.1 u2) % p).testBit i
    let zB : Side ZAᶜ := ⟨fun i => if i ∈ ZAᶜ then C i else false,
      by intro i hi; exact if_neg hi⟩
    have hzBval : ∀ i, zB.val i = if i ∈ ZAᶜ then C i else false := fun i => rfl
    refine ⟨(u1, u2, zB), ?_, rfl⟩
    · -- the relation holds
      simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      intro i
      by_cases hi : i ∈ ZAᶜ
      · rw [glue_apply_notmem s.2.2 zB (by simpa using hi), hzBval i, if_pos hi]
      · have hiA : i ∈ ZA := by simpa using hi
        rw [glue_apply_mem s.2.2 zB hiA]
        exact (hu i hiA).symm

/-- `b = 2`, `p = 3`, `X_A = Y_A = {0}`, `Z_A = {1}`: the identity for every
row. -/
theorem toy_two_bits (s : ASide ({0} : Finset (Fin 2)) ({0} : Finset (Fin 2)) ({1} : Finset (Fin 2))) :
    (Finset.univ.filter (fun t : BSide ({0} : Finset (Fin 2)) ({0} : Finset (Fin 2)) ({1} : Finset (Fin 2)) =>
        rel (p := 3) ({0} : Finset (Fin 2)) ({0} : Finset (Fin 2)) ({1} : Finset (Fin 2)) s t)).card
      = (pairFibre (p := 3) ({0} : Finset (Fin 2)) ({0} : Finset (Fin 2)) ({1} : Finset (Fin 2)) s).card :=
  completes_card_eq_pairFibre _ _ _ s

end BitSplit
