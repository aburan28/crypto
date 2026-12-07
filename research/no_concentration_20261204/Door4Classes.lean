/-
  Door4Classes.lean — the door-4 chain for a constraint system, counted per
  separator assignment. A correction of Door4Network.lean.

  The defect. `Door4Network.door1_closed_of_tree_decomposition` takes, as
  `hcard`, that for EVERY triple of sets `(A, B, S)` the split relation
  `RelOf cs A B` has exactly `2 ^ (2 * b)` points. `RelOf` existentially
  quantifies the separator's variables, so its points are `(A, B)`-
  restrictions of solutions, not solutions. Two consequences:

    * `hcard_unsatisfiable` below: for `A = B = ∅` the relation lives on
      singleton types and has at most one point, so `hcard` is false for
      every constraint system, and that theorem is vacuous.
    * For M_p the count is not "one per pair (x, y)" when the separator
      contains an input bit: the row y = 0 collapses (every x gives z = 0).

  The count the chain needs (README section 2, steps 8-9) is of solutions,
  class by class. The solutions whose S-restriction is σ inject into the
  one rectangle that σ produces (Bridge0's `AsideF σ ×ˢ BsideF σ`); each
  rectangle has at most `2 ^ (b + 2 * eps)` points; there are at most
  `2 ^ (w + 1)` values of σ. So

      2 ^ (2 * b) ≤ 2 ^ (w + 1) * 2 ^ (b + 2 * eps),   i.e.  w + 1 ≥ b − 2ε,

  with no loss. The inputs, each satisfiable in principle for M_p:

    * `hsol`   — the system has at least `2 ^ (2 * b)` solutions (for M_p:
                 one per pair (x, y));
    * `hcover` — every variable lies on one of the two sides or in the
                 bag (the separator lemma provides it;
                 `exists_separating_bag_cover`);
    * `hfib`, `hdisp`, `Good` — as in Door4Network: fibre bounds on the
                 `Good` rectangles, the rectangle bound on the others.

  Proved here:
    * `hcard_unsatisfiable` — the old `hcard` is false for every `cs`.
    * `exists_separating_bag_cover` — BridgeSep's separating bag with the
      coverage of the variables.
    * `door1_closed_of_classes` — the per-assignment count, for a covering
      split and an abstract per-rectangle bound.
    * `door1_closed_of_fibres` — the per-rectangle bound from `hfib` and
      `hdisp` (through RectangleFibre.rectangle_bound_of_fibres).
    * `door1_closed_of_tree_decomposition` — the corrected network theorem.
    * `sat_free_card` — the count hypothesis is satisfiable: the system
      without constraints on `n` variables has `2 ^ n` solutions.

  What is shown and what is not. `hsol` is a hypothesis about the model,
  not discharged for M_p here; `hfib` is hScale through the assembly and
  the dispatches; `hdisp` needs the D2-D4 dispatches in rectangle form.

  Checked like Door4Network.lean, with Door4Network.olean compiled first.
  Audit: door4_classes_audit.log (standard axioms, no sorryAx).
-/

import Door4Network

open Classical Bridge0 BagSeparator BridgeSep Door4FromFibres RectangleFibre Door4Network

namespace Door4Classes

variable {Var : Type} [Fintype Var]

/-! ## 1. The old count hypothesis is unsatisfiable -/

omit [Fintype Var] in
/-- **The `hcard` of Door4Network is false for every constraint system.**
For `A = B = ∅` the split relation is a relation between singleton types
and has at most one point, never `2 ^ (2 * b)` for `b ≥ 1`. So
`Door4Network.door1_closed_of_tree_decomposition` is vacuous. -/
theorem hcard_unsatisfiable (cs : Set (Constraint Var)) {b : ℕ} (hb : 1 ≤ b) :
    ¬ ∀ (A B S : Set Var) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
      [Fintype {x // x ∈ S}], (points (RelOf cs A B)).card = 2 ^ (2 * b) := by
  intro h
  have h0 := h (∅ : Set Var) (∅ : Set Var) (∅ : Set Var)
  have hempty : Fintype.card {x : Var // x ∈ (∅ : Set Var)} = 0 :=
    Fintype.card_eq_zero_iff.mpr ⟨fun x => x.2.elim⟩
  have hle : (points (RelOf cs (∅ : Set Var) (∅ : Set Var))).card ≤ 1 := by
    refine (Finset.card_le_univ _).trans ?_
    rw [Fintype.card_prod, Fintype.card_fun, Fintype.card_bool, hempty, Nat.pow_zero, Nat.mul_one]
  have h4 : 4 ≤ 2 ^ (2 * b) :=
    (show (4 : ℕ) ≤ 2 ^ 2 by norm_num).trans
      (Nat.pow_le_pow_right (by norm_num) (show 2 ≤ 2 * b by omega))
  omega

/-- The count hypothesis of this file is satisfiable: a system without
constraints on `n` Boolean variables has `2 ^ n` solutions. -/
theorem sat_free_card (n : ℕ) :
    Fintype.card {z : Fin n → Bool // Sat (∅ : Set (Constraint (Fin n))) z} = 2 ^ n := by
  have e : {z : Fin n → Bool // Sat (∅ : Set (Constraint (Fin n))) z} ≃ (Fin n → Bool) :=
    { toFun := fun z => z.1
      invFun := fun z => ⟨z, by simp [Sat]⟩
      left_inv := fun _ => rfl
      right_inv := fun _ => rfl }
  rw [Fintype.card_congr e, Fintype.card_fun, Fintype.card_fin, Fintype.card_bool]

/-! ## 2. The separating bag, with the coverage of the variables -/

/-- BridgeSep's separating bag, and in addition every variable lies on one
of the two sides or in the bag (which the separator lemma's conclusion
carries and BridgeSep does not restate). -/
theorem exists_separating_bag_cover [Fintype N] [Nonempty N] [Fintype V]
    {cs : Set (Constraint V)} {Edge : V → V → Prop} {T : SimpleGraph N} {bag : N → Set V}
    (D : TreeDecomposition T bag Edge)
    (hclique : ∀ c ∈ cs, ∀ x ∈ c.scope, ∀ y ∈ c.scope, Edge x y)
    {w : ℕ} (hwidth : ∀ c, Fintype.card {x // x ∈ bag c} ≤ w + 1) :
    ∃ Avars Bvars S : Set V,
      Separated cs Avars Bvars S ∧
      (∀ x, x ∈ Avars → x ∉ Bvars) ∧
      (∀ x, x ∈ Avars → x ∉ S) ∧
      (∀ x, x ∈ Bvars → x ∉ S) ∧
      (∀ x, x ∈ Avars ∨ x ∈ Bvars ∨ x ∈ S) ∧
      Fintype.card {x // x ∈ S} ≤ w + 1 := by
  set home : V → N := fun x => Classical.choose (D.vcover x) with hhome
  have hhome : ∀ x, x ∈ bag (home x) := fun x => Classical.choose_spec (D.vcover x)
  obtain ⟨t, X, hXF, hpart, hsep, hS, -, -⟩ :=
    exists_balanced_bag_separator T bag Edge D home hhome ∅ w hwidth
  refine ⟨(Homed T home t X) \ bag t, (Homed T home t (nb T t \ X)) \ bag t, bag t,
    ?_, ?_, ?_, ?_, ?_, hS⟩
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
  · -- coverage: the bag, or one of the two sides
    intro x
    rcases hpart x with h | h | h
    · exact Or.inr (Or.inr h)
    · by_cases hxt : x ∈ bag t
      · exact Or.inr (Or.inr hxt)
      · exact Or.inl ⟨h, hxt⟩
    · by_cases hxt : x ∈ bag t
      · exact Or.inr (Or.inr hxt)
      · exact Or.inr (Or.inl ⟨h, hxt⟩)

/-! ## 3. The count per separator assignment -/

/-- The rectangles of a split, one per S-assignment: a value of σ and a
point of the rectangle `AsideF σ ×ˢ BsideF σ`. -/
abbrev Rects (cs : Set (Constraint Var)) (A B S : Set Var)
    [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}] :
    Type :=
  (σ : {x // x ∈ S} → Bool) ×
    {p : ({x // x ∈ A} → Bool) × ({x // x ∈ B} → Bool) //
      p ∈ AsideF cs A S σ ×ˢ BsideF cs B S σ}

omit [Fintype Var] in
/-- Every solution lands in the rectangle of its S-restriction. -/
lemma mem_rects (cs : Set (Constraint Var)) {A B S : Set Var}
    [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}] (z : {z // Sat cs z}) :
    (Restr A z, Restr B z) ∈ AsideF cs A S (Restr S z) ×ˢ BsideF cs B S (Restr S z) := by
  refine Finset.mem_product.mpr ⟨?_, ?_⟩
  · simp only [AsideF, Finset.mem_filter, Finset.mem_univ, true_and]
    exact ⟨z, z.2, ext_restrict S z, ext_restrict A z⟩
  · simp only [BsideF, Finset.mem_filter, Finset.mem_univ, true_and]
    exact ⟨z, z.2, ext_restrict S z, ext_restrict B z⟩

/-- **The count per separator assignment.** If every variable lies on one
of the two sides or in the bag, the system has at least `2 ^ (2 * b)`
solutions, every rectangle of the split has at most `2 ^ (b + 2 * eps)`
points, and the bag has at most `w + 1` variables, then door 1 is closed:
each solution lands in the rectangle of its S-restriction. -/
theorem door1_closed_of_classes (cs : Set (Constraint Var)) {A B S : Set Var}
    [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}] [Fintype {x // x ∈ S}]
    (b eps w : ℕ) (heps : 4 * eps ≤ b) (hb : 8 ≤ b)
    (hcover : ∀ x : Var, x ∈ A ∨ x ∈ B ∨ x ∈ S)
    (hsol : 2 ^ (2 * b) ≤ Fintype.card {z // Sat cs z})
    (hrect : ∀ σ : {x // x ∈ S} → Bool,
      (AsideF cs A S σ).card * (BsideF cs B S σ).card ≤ 2 ^ (b + 2 * eps))
    (hS : Fintype.card {x // x ∈ S} ≤ w + 1) :
    ¬ (w ≤ b / 3) := by
  have hinj : Function.Injective (fun (z : {z // Sat cs z}) =>
      (Sigma.mk (Restr S z) ⟨(Restr A z, Restr B z), mem_rects cs z⟩ :
        Rects cs A B S)) := by
    intro z z' h
    apply Subtype.ext
    funext x
    rcases hcover x with hA | hB | hSx
    · exact congrFun (congrArg (fun p : Rects cs A B S => p.2.1.1) h) ⟨x, hA⟩
    · exact congrFun (congrArg (fun p : Rects cs A B S => p.2.1.2) h) ⟨x, hB⟩
    · exact congrFun (congrArg (fun p : Rects cs A B S => p.1) h) ⟨x, hSx⟩
  have hle : Fintype.card {z // Sat cs z} ≤ Fintype.card (Rects cs A B S) :=
    Fintype.card_le_of_injective _ hinj
  have hcard : Fintype.card (Rects cs A B S)
      = ∑ σ : {x // x ∈ S} → Bool, (AsideF cs A S σ).card * (BsideF cs B S σ).card := by
    unfold Rects
    rw [Fintype.card_sigma]
    simp only [Fintype.card_coe, Finset.card_product]
  have hsum : Fintype.card (Rects cs A B S) ≤ 2 ^ (w + 1) * 2 ^ (b + 2 * eps) := by
    rw [hcard]
    calc ∑ σ : {x // x ∈ S} → Bool, (AsideF cs A S σ).card * (BsideF cs B S σ).card
        ≤ ∑ _σ : {x // x ∈ S} → Bool, 2 ^ (b + 2 * eps) :=
          Finset.sum_le_sum fun σ _ => hrect σ
      _ = Fintype.card ({x // x ∈ S} → Bool) * 2 ^ (b + 2 * eps) := by
          rw [Finset.sum_const, Finset.card_univ, Nat.nsmul_eq_mul]
      _ = 2 ^ Fintype.card {x // x ∈ S} * 2 ^ (b + 2 * eps) := by
          rw [Fintype.card_fun, Fintype.card_bool]
      _ ≤ 2 ^ (w + 1) * 2 ^ (b + 2 * eps) :=
          Nat.mul_le_mul_right _ (Nat.pow_le_pow_right (by norm_num) hS)
  have hpow : 2 ^ (2 * b) ≤ 2 ^ ((w + 1) + (b + 2 * eps)) := by
    rw [Nat.pow_add]
    exact hsol.trans (hle.trans hsum)
  have hexp : 2 * b ≤ (w + 1) + (b + 2 * eps) :=
    (Nat.pow_le_pow_iff_right (by norm_num)).mp hpow
  exact Door4Chain.door1_closed b eps w heps hb (by omega)

/-- **Door 1 is closed for a covering, separated split**, from fibre bounds
on the `Good` rectangles and the rectangle bound on the others. The
per-rectangle bound comes exactly as in Door4Network.door1_closed_of_split;
what changes is the count: of solutions, per separator assignment. -/
theorem door1_closed_of_fibres (cs : Set (Constraint Var)) {A B S : Set Var}
    [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}] [Fintype {x // x ∈ S}]
    (hsep : Separated cs A B S)
    (hAB : ∀ x, x ∈ A → x ∉ B) (hAS : ∀ x, x ∈ A → x ∉ S) (hBS : ∀ x, x ∈ B → x ∉ S)
    (Good : Finset ({x // x ∈ A} → Bool) → Finset ({x // x ∈ B} → Bool) → Prop)
    (b d l eps w : ℕ) (hl : d - l = b / 2) (heps : 4 * eps ≤ b) (hb : 8 ≤ b)
    (hcover : ∀ x : Var, x ∈ A ∨ x ∈ B ∨ x ∈ S)
    (hsol : 2 ^ (2 * b) ≤ Fintype.card {z // Sat cs z})
    (hfib : ∀ U V, Good U V → (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
      ((∀ u ∈ U, (completes (RelOf cs A B) u).card ≤ 2 ^ (d - l + eps)) ∧
        (∀ v ∈ V, (completesLeft (RelOf cs A B) v).card ≤ 2 ^ (d - l + eps))))
    (hdisp : ∀ U V, ¬ Good U V → (∀ u ∈ U, ∀ v ∈ V, RelOf cs A B u v) →
      U.card * V.card ≤ 2 ^ (b + 2 * eps))
    (hS : Fintype.card {x // x ∈ S} ≤ w + 1) :
    ¬ (w ≤ b / 3) := by
  have hmono : ∀ σ : {x // x ∈ S} → Bool, ∀ u ∈ AsideF cs A S σ,
      ∀ v ∈ BsideF cs B S σ, RelOf cs A B u v := by
    intro σ u hu v hv
    simp only [AsideF, BsideF, Finset.mem_filter, Finset.mem_univ, true_and] at hu hv
    exact bridge_monochromatic cs A B S hsep hAB hAS hBS _ _ _ hu hv
  refine door1_closed_of_classes cs b eps w heps hb hcover hsol ?_ hS
  intro σ
  by_cases hG : Good (AsideF cs A S σ) (BsideF cs B S σ)
  · exact rectangle_bound_of_fibres (RelOf cs A B) (AsideF cs A S σ) (BsideF cs B S σ)
      b d l eps hl (hmono σ) ((hfib _ _ hG (hmono σ)).1) ((hfib _ _ hG (hmono σ)).2)
  · exact hdisp _ _ hG (hmono σ)

/-! ## 4. The corrected network theorem -/

/-- **Door 1 is closed for a network with a tree decomposition** — the
corrected form of Door4Network.door1_closed_of_tree_decomposition. The
split and its coverage come from the decomposition; `Good` is a kind of
rectangle that may depend on the split. The count is of solutions
(`hsol`), not of restrictions, so the hypotheses are satisfiable for M_p:
`Sat_free_card` shows the form of `hsol`; `hfib` is hScale through the
assembly and the dispatches; `hdisp` needs the dispatches in rectangle
form. -/
theorem door1_closed_of_tree_decomposition [Fintype N] [Nonempty N]
    (cs : Set (Constraint Var)) {Edge : Var → Var → Prop} {T : SimpleGraph N} {bag : N → Set Var}
    (D : TreeDecomposition T bag Edge)
    (hclique : ∀ c ∈ cs, ∀ x ∈ c.scope, ∀ y ∈ c.scope, Edge x y)
    (Good : (A B S : Set Var) → Finset ({x // x ∈ A} → Bool) →
      Finset ({x // x ∈ B} → Bool) → Prop)
    (b d l eps w : ℕ) (hl : d - l = b / 2) (heps : 4 * eps ≤ b) (hb : 8 ≤ b)
    (hsol : 2 ^ (2 * b) ≤ Fintype.card {z // Sat cs z})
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
  obtain ⟨A, B, S, hsep, hAB, hAS, hBS, hcov, hSw⟩ :=
    exists_separating_bag_cover D hclique hwidth
  exact door1_closed_of_fibres cs hsep hAB hAS hBS (Good A B S) b d l eps w hl heps hb hcov hsol
    (hfib A B S) (hdisp A B S) hSw

end Door4Classes
