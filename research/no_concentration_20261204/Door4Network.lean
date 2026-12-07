/-
  Door4Network.lean — the door-4 chain for a constraint system with a
  tree decomposition.

  CORRECTION (2026-12-05, after #6943; see Door4Classes.lean and README
  section 14). `door1_closed_of_tree_decomposition` below is vacuous. Its
  `hcard` asks that `points (RelOf cs A B)` equal `2 ^ (2 * b)` for EVERY
  triple of sets `(A, B, S)`, and for `A = B = ∅` that relation lives on
  singleton types and has at most one point
  (Door4Classes.hcard_unsatisfiable). `RelOf` also quantifies the
  separator's variables existentially, so for M_p the count is not "one
  per pair (x, y)" when the separator contains an input bit. The
  statements below are kept as merged; the corrected theorem, which counts
  solutions per separator assignment, is
  Door4Classes.door1_closed_of_tree_decomposition.

  A constraint system (Bridge0.Constraint) whose scopes are cliques of an
  edge relation with a tree decomposition of width at most `w` gets its
  separated split and its rectangle cover from BridgeSep; Door4FromFibres
  turns fibre bounds on the cover's rectangles into "door 1 is closed".
  Here the two are composed: the only inputs left are

    * `hcard`   — the split relation has `2 ^ (2 * b)` points (for M_p:
                  one per pair (x, y));
    * `hfib`    — the fibre bounds `2 ^ (d - l + eps)` on the non-degenerate
                  (`Good`) monochromatic rectangles of every split, with
                  `d - l = b / 2` (the anti-concentration form through
                  hScale, the Azuma bound and the dispatches);
    * `hdisp`   — the rectangle bound `2 ^ (b + 2 * eps)` for the
                  monochromatic rectangles that are not `Good` (the
                  degenerate-family dispatches).

  Checked like BridgeSep.lean (Bridge0, BagSeparator, Door4Chain,
  RectangleFibre, BridgeSep and Door4FromFibres compiled to olean first).
  Audit: door4_network_audit.log.
-/

import BridgeSep
import Door4FromFibres

open Classical Bridge0 BagSeparator BridgeSep Door4FromFibres RectangleFibre

namespace Door4Network

variable {Var : Type} [Fintype Var]

/-- The side assignment of a total assignment. -/
def Restr (A : Set Var) (z : Var → Bool) : {x // x ∈ A} → Bool := fun x => z x.1

/-- A total assignment that extends a side assignment (arbitrary elsewhere). -/
noncomputable def Ext (A : Set Var) (u : {x // x ∈ A} → Bool) : Var → Bool :=
  fun x => if h : x ∈ A then u ⟨x, h⟩ else false

/-- The split relation: two side assignments that are the restrictions of
one satisfying assignment. -/
noncomputable def RelOf (cs : Set (Constraint Var)) (A B : Set Var)
    (u : {x // x ∈ A} → Bool) (w : {x // x ∈ B} → Bool) : Prop :=
  ∃ z : Var → Bool, Sat cs z ∧ Set.EqOn z (Ext A u) A ∧ Set.EqOn z (Ext B w) B

/-- The rectangle side of an `S`-assignment: the A-side class, as a finite
set of side assignments. -/
noncomputable def AsideF (cs : Set (Constraint Var)) (A S : Set Var)
    (σ : {x // x ∈ S} → Bool) [Fintype {x // x ∈ A}] : Finset ({x // x ∈ A} → Bool) :=
  Finset.univ.filter fun u => Aside cs A S (Ext S σ) (Ext A u)

/-- The B-side class of an `S`-assignment. -/
noncomputable def BsideF (cs : Set (Constraint Var)) (B S : Set Var)
    (σ : {x // x ∈ S} → Bool) [Fintype {x // x ∈ B}] : Finset ({x // x ∈ B} → Bool) :=
  Finset.univ.filter fun w => Bside cs B S (Ext S σ) (Ext B w)

omit [Fintype Var] in
lemma ext_restrict (A : Set Var) (z : Var → Bool) : Set.EqOn z (Ext A (Restr A z)) A := by
  intro x hx
  simp [Ext, Restr, hx]

omit [Fintype Var] in
/-- **Door 1 is closed for a separated split.** -/
theorem door1_closed_of_split (cs : Set (Constraint Var)) {A B S : Set Var}
    [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}] [Fintype {x // x ∈ S}]
    (hsep : Separated cs A B S)
    (hAB : ∀ x, x ∈ A → x ∉ B) (hAS : ∀ x, x ∈ A → x ∉ S) (hBS : ∀ x, x ∈ B → x ∉ S)
    (Good : Finset ({x // x ∈ A} → Bool) → Finset ({x // x ∈ B} → Bool) → Prop)
    (b d l eps w : ℕ) (hl : d - l = b / 2) (heps : 4 * eps ≤ b) (hb : 8 ≤ b)
    (hcard : (points (RelOf cs A B)).card = 2 ^ (2 * b))
    (hfib : ∀ U V, Good U V → (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
      ((∀ u ∈ U, (completes (RelOf cs A B) u).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ v ∈ V, (completesLeft (RelOf cs A B) v).card ≤ 2 ^ (d - l + eps))))
    (hdisp : ∀ U V, ¬ Good U V → (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
      U.card * V.card ≤ 2 ^ (b + 2 * eps))
    (hS : Fintype.card {x // x ∈ S} ≤ w + 1) :
    ¬ (w ≤ b / 3) := by
  let e : Fin (Fintype.card ({x // x ∈ S} → Bool)) ≃ ({x // x ∈ S} → Bool) :=
    (Fintype.equivFin _).symm
  have hmono : ∀ i, ∀ u ∈ AsideF cs A S (e i), ∀ v ∈ BsideF cs B S (e i), RelOf cs A B u v := by
    intro i u hu v hv
    simp only [AsideF, BsideF, Finset.mem_filter, Finset.mem_univ, true_and] at hu hv
    exact bridge_monochromatic cs A B S hsep hAB hAS hBS _ _ _ hu hv
  have hcover : ∀ u v, RelOf cs A B u v →
      ∃ i, u ∈ AsideF cs A S (e i) ∧ v ∈ BsideF cs B S (e i) := by
    intro u v huv
    obtain ⟨z, hz, hzu, hzw⟩ := huv
    refine ⟨e.symm (Restr S z), ?_, ?_⟩
    · simp only [Equiv.apply_symm_apply, AsideF, Finset.mem_filter, Finset.mem_univ, true_and]
      exact ⟨z, hz, ext_restrict S z, hzu⟩
    · simp only [Equiv.apply_symm_apply, BsideF, Finset.mem_filter, Finset.mem_univ, true_and]
      exact ⟨z, hz, ext_restrict S z, hzw⟩
  exact door1_closed_of_fibres (RelOf cs A B) Good b d l eps w _ hl heps hb hcard hfib hdisp
    (fun i => AsideF cs A S (e i)) (fun i => BsideF cs B S (e i)) hmono hcover
    (bridge_count S w hS)

/-- **Door 1 is closed for a network with a tree decomposition.** The
split and the cover come from BridgeSep; `Good` is a kind of rectangle
that may depend on the split. -/
theorem door1_closed_of_tree_decomposition
    (cs : Set (Constraint Var)) {Edge : Var → Var → Prop} {N : Type*}
    [Fintype N] [Nonempty N] {T : SimpleGraph N} {bag : N → Set Var}
    (D : TreeDecomposition T bag Edge)
    (hclique : ∀ c ∈ cs, ∀ x ∈ c.scope, ∀ y ∈ c.scope, Edge x y)
    (Good : (A B S : Set Var) → Finset ({x // x ∈ A} → Bool) →
      Finset ({x // x ∈ B} → Bool) → Prop)
    (b d l eps w : ℕ) (hl : d - l = b / 2) (heps : 4 * eps ≤ b) (hb : 8 ≤ b)
    (hcard : ∀ (A B S : Set Var) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}], (points (RelOf cs A B)).card = 2 ^ (2 * b))
    (hfib : ∀ (A B S : Set Var) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), Good A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
        ((∀ u ∈ U, (completes (RelOf cs A B) u).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ v ∈ V, (completesLeft (RelOf cs A B) v).card ≤ 2 ^ (d - l + eps))))
    (hdisp : ∀ (A B S : Set Var) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), ¬ Good A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) → U.card * V.card ≤ 2 ^ (b + 2 * eps))
    (hwidth : ∀ c, Fintype.card {x // x ∈ bag c} ≤ w + 1) :
    ¬ (w ≤ b / 3) := by
  obtain ⟨A, B, S, hsep, hAB, hAS, hBS, hSw⟩ :=
    exists_separating_bag D hclique hwidth
  exact door1_closed_of_split cs hsep hAB hAS hBS (Good A B S) b d l eps w hl heps hb
    (hcard A B S) (hfib A B S) (hdisp A B S) hSw

end Door4Network
