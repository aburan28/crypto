/-
  BridgeSep.lean — `hbridge` completed: the labelled plumbing of
  Bridge0.lean, now formalized.

  A constraint system whose scopes are cliques of an edge relation with a
  tree decomposition of width at most `w` has a bag `S` of at most `w + 1`
  variables with the system separated (Bridge0.Separated) and the sides
  disjoint from each other and from `S`. Hence, by Bridge0
  (`bridge_covering`, `bridge_monochromatic`, `bridge_count`), its terminal
  relation is covered by at most `2 ^ (w + 1)` monochromatic rectangles:
  the content of the `hbridge` hypothesis of Door4Chain.door4_chain.

  Checked from a Lean + Mathlib project (the audit below is from Lean
  v4.28.0, Mathlib `fadcf92bfcfe`) with the three files copied into a
  directory `D` and compiled in order:
    lake env lean -R D -o D/Bridge0.olean D/Bridge0.lean
    lake env lean -R D -o D/BagSeparator.olean D/BagSeparator.lean
    LEAN_PATH="D:$(lake env printenv LEAN_PATH)" $(lake env which lean) -R D \
      D/BridgeSep.lean
  The axiom audit (`bridge_sep_audit_checks.lean`) is recorded in
  `bridge_sep_audit.log`.
-/

import Bridge0
import BagSeparator

open Classical Bridge0 BagSeparator

namespace BridgeSep

-- `Constraint` is stated in `Type` by Bridge0, so the variables live there too.
variable {N : Type*} {V : Type}

/-- From a tree decomposition of the constraint graph: a bag `S` of at
most `w + 1` variables, with the system separated and the sides disjoint
from each other and from `S`. -/
theorem exists_separating_bag [Fintype N] [Nonempty N] [Fintype V]
    {cs : Set (Constraint V)} {Edge : V → V → Prop} {T : SimpleGraph N} {bag : N → Set V}
    (D : TreeDecomposition T bag Edge)
    (hclique : ∀ c ∈ cs, ∀ x ∈ c.scope, ∀ y ∈ c.scope, Edge x y)
    {w : ℕ} (hwidth : ∀ c, Fintype.card {x // x ∈ bag c} ≤ w + 1) :
    ∃ Avars Bvars S : Set V,
      Separated cs Avars Bvars S ∧
      (∀ x, x ∈ Avars → x ∉ Bvars) ∧
      (∀ x, x ∈ Avars → x ∉ S) ∧
      (∀ x, x ∈ Bvars → x ∉ S) ∧
      Fintype.card {x // x ∈ S} ≤ w + 1 := by
  set home : V → N := fun x => Classical.choose (D.vcover x) with hhome
  have hhome : ∀ x, x ∈ bag (home x) := fun x => Classical.choose_spec (D.vcover x)
  obtain ⟨t, X, hXF, hpart, hsep, hS, -, -⟩ :=
    exists_balanced_bag_separator T bag Edge D home hhome ∅ w hwidth
  refine ⟨(Homed T home t X) \ bag t, (Homed T home t (nb T t \ X)) \ bag t, bag t,
    ?_, ?_, ?_, ?_, hS⟩
  · refine scope_separation cs _ _ _ Edge ?_ hclique ?_
    · intro x
      rcases hpart x with h | h | h
      · exact Or.inr (Or.inr h)
      · by_cases hxt : x ∈ bag t
        · exact Or.inr (Or.inr hxt)
        · exact Or.inl ⟨h, fun h' => hxt h'⟩
      · by_cases hxt : x ∈ bag t
        · exact Or.inr (Or.inr hxt)
        · exact Or.inr (Or.inl ⟨h, fun h' => hxt h'⟩)
    · intro x y hxA hxB hyA hyB hxy
      exact hsep x y hxy hxA.2 hyA.2 ⟨hxA.1, hyA.1⟩
  · -- the two sides do not meet: they are unions of disjoint sides of `t`
    intro x hxA hxB
    obtain ⟨c, hcX, hxc⟩ := hxA.1
    obtain ⟨c', hc'X, hxc'⟩ := hxB.1
    have hcc : c = c' :=
      Side.eq_of_mem_both D.tree (mem_nb.mp (hXF hcX))
        (mem_nb.mp (Finset.mem_sdiff.mp hc'X).1) hxc hxc'
    exact (Finset.mem_sdiff.mp hc'X).2 (hcc ▸ hcX)
  · exact fun x hx => hx.2
  · exact fun x hx => hx.2

/-- **The rectangle cover** (`hbridge`, Lemma 0, complete): the terminal
relation of the system is covered by at most `2 ^ (w + 1)` monochromatic
rectangles — one per assignment of the bag. -/
theorem rectangle_cover_of_tree_decomposition [Fintype N] [Nonempty N] [Fintype V]
    {cs : Set (Constraint V)} {Edge : V → V → Prop} {T : SimpleGraph N} {bag : N → Set V}
    (D : TreeDecomposition T bag Edge)
    (hclique : ∀ c ∈ cs, ∀ x ∈ c.scope, ∀ y ∈ c.scope, Edge x y)
    {w : ℕ} (hwidth : ∀ c, Fintype.card {x // x ∈ bag c} ≤ w + 1) :
    ∃ Avars Bvars S : Set V,
      (∀ v : V → Bool, Sat cs v → Aside cs Avars S v v ∧ Bside cs Bvars S v v) ∧
      (∀ σ u w : V → Bool, Aside cs Avars S σ u → Bside cs Bvars S σ w →
        ∃ z : V → Bool, Sat cs z ∧ Set.EqOn z u Avars ∧ Set.EqOn z w Bvars) ∧
      Fintype.card ({x // x ∈ S} → Bool) ≤ 2 ^ (w + 1) := by
  obtain ⟨Avars, Bvars, S, hsep, hAB, hAS, hBS, hS⟩ :=
    exists_separating_bag D hclique hwidth
  exact ⟨Avars, Bvars, S,
    fun v hv => bridge_covering cs Avars Bvars S v hv,
    fun σ u w hu hw => bridge_monochromatic cs Avars Bvars S hsep hAB hAS hBS σ u w hu hw,
    bridge_count S w hS⟩

end BridgeSep
