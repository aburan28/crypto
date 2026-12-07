/-
  BagSeparator.lean — the tree-decomposition bag-selection lemma: the
  graph side of `hbridge` (Door4Chain.door4_chain), the plumbing that
  Bridge0.lean leaves labelled.

  Statement. Let a constraint graph (here a edge relation `Edge` on the
  variables) have a tree decomposition `(T, bag)` of width `≤ w`: a tree
  `T` whose bags cover the vertices and the edges, with the running-
  intersection property. Give each variable a home node whose bag
  contains it, and let `Γ` be a finite set of terminal variables. Then
  there are a node `t` and a partition of its neighbours into `X` and
  `Y` such that, with

    S  = bag t,
    A  = the variables homed in the components of `T - t` rooted at `X`,
    B  = the variables homed in the components rooted at `Y`,

  (1) `S` has at most `w + 1` variables (`Fintype.card` of the subtype);
  (2) no `Edge` joins `A ∖ S` to `B ∖ S` (the bag is a separator);
  (3) each of `A`, `B` holds at most two thirds of `Γ` (the split is
      balanced);
  (4) every variable outside `S` is in `A` or in `B`.

  With Bridge0.scope_separation (clique scopes) and Bridge0.bridge_count,
  this is `cover ≤ 2 ^ (w + 1)` for the rectangle cover of the split.

  Method. Sides are the classes of "joined by a walk avoiding `t`"; the
  bag is a centroid of the tree weighted by the terminals it homes,
  found by walking toward the heavy side with a lexicographic potential;
  the 2/3 split needs no sorting: either some side already weighs at
  least a third (take it alone), or every side is below a third and a
  greedy union lands in [1/3, 2/3).

  Everything rests on path uniqueness in a tree (`IsTree.existsUnique_path`);
  no cycle calculus is used. No `sorry`, no new axioms: the audit
  `bag_separator_audit_checks.lean` records `[propext, Classical.choice,
  Quot.sound]`.
-/

import Mathlib

open Classical SimpleGraph SimpleGraph.Walk

namespace BagSeparator

variable {V : Type*}

/-! ## Walks in a tree -/

section Walks

variable {T : SimpleGraph V}

/-- Every walk contains a path with the same ends whose support is
contained in the walk's support. -/
theorem exists_isPath_support_subset {a b : V} (p : T.Walk a b) :
    ∃ q : T.Walk a b, q.IsPath ∧ ∀ x, x ∈ q.support → x ∈ p.support := by
  induction p with
  | nil => exact ⟨Walk.nil, Walk.IsPath.nil, fun _ hx => hx⟩
  | @cons u v w h p ih =>
    obtain ⟨q, hq, hsub⟩ := ih
    by_cases hu : u ∈ q.support
    · obtain ⟨q₁, q₂, hq₁, hq₂, hq₁₂⟩ := hq.mem_support_iff_exists_append.mp hu
      refine ⟨q₂, hq₂, fun x hx => ?_⟩
      have hxq : x ∈ q.support := by
        rw [hq₁₂, Walk.support_append]
        cases q₂ with
        | nil =>
          simp only [Walk.support_nil, List.mem_singleton] at hx
          subst hx
          simp only [Walk.support_nil, List.tail_cons, List.append_nil]
          exact end_mem_support q₁
        | cons h' t =>
          rw [Walk.support_cons, List.mem_cons] at hx
          rcases hx with rfl | hx
          · exact List.mem_append_left _ (end_mem_support q₁)
          · exact List.mem_append_right _ hx
      exact List.mem_cons_of_mem _ (hsub x hxq)
    · refine ⟨Walk.cons h q, (cons_isPath_iff h q).2 ⟨hq, hu⟩, fun x hx => ?_⟩
      rw [Walk.support_cons, List.mem_cons] at hx
      rcases hx with rfl | hx
      · exact Walk.start_mem_support _
      · exact List.mem_cons_of_mem _ (hsub x hx)

/-- The unique `T`-path from `a` to `b`. -/
noncomputable def upath (hT : T.IsTree) (a b : V) : T.Walk a b :=
  Classical.choose (hT.existsUnique_path a b)

lemma upath_isPath (hT : T.IsTree) (a b : V) : (upath hT a b).IsPath :=
  (Classical.choose_spec (hT.existsUnique_path a b)).1

lemma path_eq_upath (hT : T.IsTree) {a b : V} {p : T.Walk a b} (hp : p.IsPath) :
    p = upath hT a b :=
  (Classical.choose_spec (hT.existsUnique_path a b)).2 p hp

/-- The unique path between adjacent vertices is the edge. -/
lemma upath_of_adj (hT : T.IsTree) {a b : V} (h : T.Adj a b) :
    upath hT a b = h.toWalk := (path_eq_upath hT (IsPath.of_adj h)).symm

/-- The unique path between distinct vertices leaves its start along an
edge. -/
lemma upath_eq_cons (hT : T.IsTree) {a b : V} (h : a ≠ b) :
    ∃ c, ∃ hac : T.Adj a c, ∃ p : T.Walk c b, upath hT a b = Walk.cons hac p := by
  cases hp : upath hT a b with
  | nil => exact absurd rfl h
  | @cons _ c _ hac p => exact ⟨c, hac, p, rfl⟩

/-- In a tree, if the unique path from `a` passes through the neighbour
`b` of `a`, then `b` is its second vertex. -/
lemma eq_second_of_mem_upath (hT : T.IsTree) {a b x : V} (hab : T.Adj a b)
    (hb : b ∈ (upath hT a x).support) {c} (hac : T.Adj a c) (p : T.Walk c x)
    (hup : upath hT a x = Walk.cons hac p) : c = b := by
  have hP : (Walk.cons hac p).IsPath := hup ▸ upath_isPath hT a x
  obtain ⟨hp, hanot⟩ := (cons_isPath_iff hac p).1 hP
  have hba : a ≠ b := hab.ne
  have hbp : b ∈ p.support := by
    rw [hup, Walk.support_cons, List.mem_cons] at hb
    rcases hb with h | h
    · exact absurd h.symm hba
    · exact h
  obtain ⟨q, r, hq, _, hqr⟩ := hp.mem_support_iff_exists_append.mp hbp
  have hqa : a ∉ q.support := fun ha =>
    hanot (by rw [hqr, Walk.support_append]; exact List.mem_append_left _ ha)
  have hcons : (Walk.cons hac q).IsPath := (cons_isPath_iff hac q).2 ⟨hq, hqa⟩
  have heq : Walk.cons hac q = hab.toWalk := by
    rw [path_eq_upath hT hcons, upath_of_adj hT hab]
  cases q with
  | nil => rfl
  | @cons _ c' _ h' q' =>
    simp at heq
    exact heq.1

end Walks

/-! ## Sides of a node -/

section Sides

variable {T : SimpleGraph V}

/-- `a` and `b` are joined by a walk that avoids `t`. -/
def Same (T : SimpleGraph V) (t a b : V) : Prop := ∃ p : T.Walk a b, t ∉ p.support

theorem Same.self {t a : V} (h : t ≠ a) : Same T t a a := ⟨Walk.nil, by simpa using h⟩

theorem Same.symm {t a b : V} (h : Same T t a b) : Same T t b a := by
  obtain ⟨p, hp⟩ := h
  refine ⟨p.reverse, ?_⟩
  rw [Walk.support_reverse]
  simpa using hp

theorem Same.trans {t a b c : V} (h1 : Same T t a b) (h2 : Same T t b c) : Same T t a c := by
  obtain ⟨p, hp⟩ := h1
  obtain ⟨q, hq⟩ := h2
  refine ⟨p.append q, ?_⟩
  rw [Walk.support_append, List.mem_append, not_or]
  exact ⟨hp, fun h => hq (List.mem_of_mem_tail h)⟩

theorem Same.not_self (t a : V) : ¬ Same T t a t := fun ⟨p, hp⟩ => hp (end_mem_support p)

theorem Same.exists_path {t a b : V} (h : Same T t a b) :
    ∃ p : T.Walk a b, p.IsPath ∧ t ∉ p.support := by
  obtain ⟨p, hp⟩ := h
  obtain ⟨q, hq, hsub⟩ := exists_isPath_support_subset p
  exact ⟨q, hq, fun h => hp (hsub _ h)⟩

/-- No path leaves `b` along an edge to `n ≠ a` and reaches the neighbour
`a` of `b`. -/
lemma not_isPath_cons_of_adj_of_ne (hT : T.IsTree) {a b n : V} (hba : T.Adj b a)
    (hbn : T.Adj b n) {p : T.Walk n a} (hna : n ≠ a) (hp : p.IsPath) (hpb : b ∉ p.support) :
    False := by
  have hcons : (Walk.cons hbn p).IsPath := (cons_isPath_iff hbn p).2 ⟨hp, hpb⟩
  have heq : Walk.cons hbn p = hba.toWalk := by
    rw [path_eq_upath hT hcons, upath_of_adj hT hba]
  cases p with
  | nil => exact hna rfl
  | cons h q =>
    simp at heq
    exact hna heq.1

/-- A neighbour of `t` that reaches another neighbour of `t` avoiding `t`
is that neighbour. -/
theorem eq_of_adj_of_Same (hT : T.IsTree) {t c c' : V} (hc : T.Adj t c) (hc' : T.Adj t c')
    (h : Same T t c' c) : c' = c := by
  obtain ⟨p, hp, hpt⟩ := h.exists_path
  have hcons : (Walk.cons hc' p).IsPath := (cons_isPath_iff hc' p).2 ⟨hp, hpt⟩
  have heq : Walk.cons hc' p = hc.toWalk := by
    rw [path_eq_upath hT hcons, upath_of_adj hT hc]
  cases p with
  | nil => rfl
  | cons h q =>
    simp at heq
    exact heq.1

/-- The side of `t` at its neighbour `c`: the nodes joined to `c` by a
walk avoiding `t`. -/
def Side (T : SimpleGraph V) (t c : V) : Set V := {b | Same T t c b}

theorem mem_Side_self {t c : V} (h : t ≠ c) : c ∈ Side T t c := Same.self h

/-- The node `a` is not on the side of `a` at `b`. -/
theorem not_mem_Side (T : SimpleGraph V) (a b : V) : a ∉ Side T a b := Same.not_self a b

theorem Side.disjoint (hT : T.IsTree) {t c c' : V} (hc : T.Adj t c) (hc' : T.Adj t c')
    (hne : c ≠ c') : Disjoint (Side T t c) (Side T t c') := by
  rw [Set.disjoint_iff]
  intro x hx
  obtain ⟨hxc, hxc'⟩ := hx
  have e1 : Same T t c x := hxc
  have e2 : Same T t c' x := hxc'
  exact absurd (eq_of_adj_of_Same hT hc hc' (e2.trans e1.symm)).symm hne

/-- Two sides of `t` that share a node are the same side. -/
theorem Side.eq_of_mem_both (hT : T.IsTree) {t c c' : V} (hc : T.Adj t c) (hc' : T.Adj t c')
    {x : V} (hx : x ∈ Side T t c) (hx' : x ∈ Side T t c') : c = c' := by
  have e1 : Same T t c x := hx
  have e2 : Same T t c' x := hx'
  exact (eq_of_adj_of_Same hT hc hc' (e2.trans e1.symm)).symm

/-- Every node other than `t` lies on the side of some neighbour of `t`. -/
theorem exists_mem_Side_of_ne (hT : T.IsTree) {t x : V} (h : t ≠ x) :
    ∃ c, T.Adj t c ∧ x ∈ Side T t c := by
  obtain ⟨c, hac, p, hp⟩ := upath_eq_cons hT h
  exact ⟨c, hac, p, ((cons_isPath_iff hac p).1 (hp ▸ upath_isPath hT t x)).2⟩

/-- For an edge `a - b`, every node lies on `a`'s side (beyond `b`) or on
`b`'s side (beyond `a`). -/
theorem Side.cover_edge (hT : T.IsTree) {a b x : V} (hab : T.Adj a b) :
    x ∈ Side T a b ∨ x ∈ Side T b a := by
  by_cases hax : a = x
  · subst hax
    exact Or.inr (mem_Side_self hab.ne.symm)
  · obtain ⟨c, hac, p, hp⟩ := upath_eq_cons hT hax
    by_cases hcb : c = b
    · subst hcb
      exact Or.inl ⟨p, ((cons_isPath_iff hac p).1 (hp ▸ upath_isPath hT a x)).2⟩
    · refine Or.inr ⟨upath hT a x, fun hmem => ?_⟩
      exact hcb (eq_second_of_mem_upath hT hab hmem hac p hp)

/-- For an edge `a - b`, the two sides do not meet. -/
theorem Side.disjoint_edge (hT : T.IsTree) {a b x : V} (hab : T.Adj a b)
    (hx : x ∈ Side T a b) (hx' : x ∈ Side T b a) : False := by
  obtain ⟨p, hp, hpa⟩ := (hx : Same T a b x).exists_path
  obtain ⟨q, hq, hqb⟩ := (hx' : Same T b a x).exists_path
  have hcons : (Walk.cons hab p).IsPath := (cons_isPath_iff hab p).2 ⟨hp, hpa⟩
  have heq : Walk.cons hab p = q := by
    rw [path_eq_upath hT hcons, ← path_eq_upath hT hq]
  exact hqb (heq ▸ List.mem_cons_of_mem _ (start_mem_support p))

/-- If `b` is adjacent to both `a` and `n` with `n ≠ a`, then the side of
`b` at `n` lies inside the side of `a` at `b`. -/
theorem Side.subset_of_adj (hT : T.IsTree) {a b n x : V} (hab : T.Adj a b) (hbn : T.Adj b n)
    (hna : n ≠ a) (hx : x ∈ Side T b n) : x ∈ Side T a b := by
  obtain ⟨p, hp, hpb⟩ := (hx : Same T b n x).exists_path
  obtain ⟨q, hq, hsub⟩ := exists_isPath_support_subset (Walk.cons hbn p)
  refine ⟨q, fun hmem => ?_⟩
  have ha' : a ∈ (Walk.cons hbn p).support := hsub a hmem
  rw [Walk.support_cons, List.mem_cons] at ha'
  have hap : a ∈ p.support := by
    rcases ha' with h | h
    · exact absurd h hab.ne
    · exact h
  obtain ⟨p₁, p₂, hp₁, _, hp₁₂⟩ := hp.mem_support_iff_exists_append.mp hap
  exact not_isPath_cons_of_adj_of_ne hT hab.symm hbn hna hp₁
    (fun h => hpb (by rw [hp₁₂, Walk.support_append]; exact List.mem_append_left _ h))

end Sides

/-! ## Measures on node sets, partitions -/

section Measure

variable {N : Type*} [Fintype N] {T : SimpleGraph N}

/-- A finitely additive measure on finite node sets (for the application:
the number of terminals homed in the set). -/
structure AddMeasure (N : Type*) [Fintype N] where
  /-- The measure of a node set. -/
  val : Finset N → ℕ
  /-- The empty set has measure zero. -/
  empty' : val ∅ = 0
  /-- Additivity over disjoint sets. -/
  add' : ∀ {A B : Finset N}, Disjoint A B → val (A ∪ B) = val A + val B

lemma AddMeasure.mono (m : AddMeasure N) {A B : Finset N} (h : A ⊆ B) : m.val A ≤ m.val B := by
  have hu : A ∪ (B \ A) = B := Finset.union_sdiff_of_subset h
  have hdisj : Disjoint A (B \ A) := Finset.disjoint_left.mpr fun x hxa hxb =>
    absurd hxa (Finset.mem_sdiff.mp hxb).2
  have had := m.add' hdisj
  rw [hu] at had
  omega

lemma AddMeasure.biUnion (m : AddMeasure N) {ι : Type*} (F : Finset ι) (g : ι → Finset N)
    (h : ∀ i ∈ F, ∀ j ∈ F, i ≠ j → Disjoint (g i) (g j)) :
    m.val (F.biUnion g) = ∑ i ∈ F, m.val (g i) := by
  classical
  induction F using Finset.induction_on with
  | empty => simp [m.empty']
  | insert a F ha ih =>
    have hdisj : Disjoint (g a) (F.biUnion g) := by
      rw [Finset.disjoint_biUnion_right]
      intro i hi
      exact h a (Finset.mem_insert_self a F) i (Finset.mem_insert_of_mem hi)
        (fun heq => ha (heq ▸ hi))
    rw [Finset.biUnion_insert, m.add' hdisj, Finset.sum_insert ha]
    exact congrArg _ (ih fun i hi j hj hne => h i (Finset.mem_insert_of_mem hi)
      j (Finset.mem_insert_of_mem hj) hne)

/-- The neighbours of `t`, as a finite set. -/
noncomputable def nb (T : SimpleGraph N) [Fintype N] (t : N) : Finset N :=
  Finset.univ.filter fun c => T.Adj t c

omit [Fintype N] in
lemma mem_nb {T : SimpleGraph N} [Fintype N] {t c : N} : c ∈ nb T t ↔ T.Adj t c := by
  simp [nb]

/-- For an edge `a - b`, the two sides are disjoint and cover every node. -/
lemma edge_partition (hT : T.IsTree) {a b : N} (hab : T.Adj a b) (m : AddMeasure N) :
    m.val Finset.univ = m.val ((Side T a b).toFinset) + m.val ((Side T b a).toFinset) := by
  have hd : Disjoint (Side T a b).toFinset (Side T b a).toFinset := by
    rw [Finset.disjoint_left]
    intro x hx hx'
    exact Side.disjoint_edge hT hab (Set.mem_toFinset.mp hx) (Set.mem_toFinset.mp hx')
  have hcov : ((Side T a b).toFinset ∪ (Side T b a).toFinset : Finset N) = Finset.univ := by
    ext x
    simp only [Finset.mem_univ, iff_true]
    rcases Side.cover_edge hT hab with h | h
    · exact Finset.mem_union_left _ (Set.mem_toFinset.mpr h)
    · exact Finset.mem_union_right _ (Set.mem_toFinset.mpr h)
  rw [← hcov, m.add' hd]

/-- The sides of `t` at its neighbours are disjoint, avoid `t`, and cover
every other node. -/
lemma node_partition (hT : T.IsTree) (m : AddMeasure N) (t : N) :
    m.val Finset.univ = m.val {t} +
      ∑ c ∈ nb T t, m.val ((Side T t c).toFinset) := by
  classical
  set F := nb T t with hF
  set g : N → Finset N := fun c => (Side T t c).toFinset with hg
  have hpair : ∀ i ∈ F, ∀ j ∈ F, i ≠ j → Disjoint (g i) (g j) := by
    intro i hi j hj hne
    rw [Finset.disjoint_left]
    intro x hx hx'
    exact hne (Side.eq_of_mem_both hT (mem_nb.mp hi) (mem_nb.mp hj)
      (Set.mem_toFinset.mp hx) (Set.mem_toFinset.mp hx'))
  have hdisj : Disjoint ({t} : Finset N) (F.biUnion g) := by
    rw [Finset.disjoint_singleton_left, Finset.mem_biUnion]
    rintro ⟨c, hc, htc⟩
    exact not_mem_Side T t c (Set.mem_toFinset.mp htc)
  have hcov : ({t} ∪ F.biUnion g : Finset N) = Finset.univ := by
    ext x
    simp only [Finset.mem_univ, iff_true]
    by_cases hxt : x = t
    · subst hxt
      exact Finset.mem_union_left _ (Finset.mem_singleton_self _)
    · obtain ⟨c, hac, hxc⟩ := exists_mem_Side_of_ne hT (fun h => hxt h.symm)
      refine Finset.mem_union_right _
        (Finset.mem_biUnion.mpr ⟨c, mem_nb.mpr hac, Set.mem_toFinset.mpr hxc⟩)
  rw [← hcov, m.add' hdisj, m.biUnion F g hpair]

end Measure

/-! ## The centroid -/

section Centroid

variable {N : Type*} [Fintype N] {T : SimpleGraph N}

/-- The side of `a` at its neighbour `b` carries more than half of the
total measure. -/
def Heavy (T : SimpleGraph N) (m : AddMeasure N) (a b : N) : Prop :=
  2 * m.val ((Side T a b).toFinset) > m.val Finset.univ

/-- A centroid: every side carries at most half of the total measure. -/
def Centroid (T : SimpleGraph N) (m : AddMeasure N) (t : N) : Prop :=
  ∀ c, T.Adj t c → 2 * m.val ((Side T t c).toFinset) ≤ m.val Finset.univ

lemma Heavy.not_symm (hT : T.IsTree) {m : AddMeasure N} {a b : N} (hab : T.Adj a b)
    (h : Heavy T m a b) : ¬ Heavy T m b a := by
  intro h'
  have hp := edge_partition hT hab m
  unfold Heavy at h h'
  omega

/-- Walking from a heavy side toward the next heavy side strictly shrinks
the heavy side, so the walk ends at a centroid. -/
theorem exists_centroid_aux (hT : T.IsTree) (m : AddMeasure N) : ∀ k : ℕ, ∀ a b : N,
    T.Adj a b → Heavy T m a b → ((Side T a b).toFinset).card ≤ k → ∃ t, Centroid T m t := by
  intro k
  induction k with
  | zero =>
    intro a b hab _ hk
    have hb : b ∈ (Side T a b).toFinset := Set.mem_toFinset.mpr (mem_Side_self hab.ne)
    rw [Nat.le_zero] at hk
    rw [Finset.card_eq_zero.mp hk] at hb
    simp at hb
  | succ k ih =>
    intro a b hab hh hk
    by_cases hhb : ∃ c, T.Adj b c ∧ Heavy T m b c
    · obtain ⟨c, hbc, hhc⟩ := hhb
      have hca : c ≠ a := by
        intro h
        subst h
        exact Heavy.not_symm hT hbc hhc hh
      have hsub : (Side T b c).toFinset ⊆ (Side T a b).toFinset := by
        rw [Finset.subset_iff]
        intro x hx
        exact Set.mem_toFinset.mpr
          (Side.subset_of_adj hT hab hbc hca (Set.mem_toFinset.mp hx))
      have hss : (Side T b c).toFinset ⊂ (Side T a b).toFinset :=
        Finset.ssubset_iff.mpr
          ⟨b, fun h => not_mem_Side T b c (Set.mem_toFinset.mp h),
            Finset.insert_subset_iff.mpr
              ⟨Set.mem_toFinset.mpr (mem_Side_self hab.ne), hsub⟩⟩
      have hcard : ((Side T b c).toFinset).card ≤ k := by
        have := Finset.card_lt_card hss
        omega
      exact ih b c hbc hhc hcard
    · refine ⟨b, ?_⟩
      intro c hbc
      by_contra hle
      exact hhb ⟨c, hbc, by unfold Heavy; omega⟩

/-- Every weighted tree has a centroid. -/
theorem exists_centroid (hT : T.IsTree) (m : AddMeasure N) [Nonempty N] :
    ∃ t, Centroid T m t := by
  by_cases hx : ∃ a b : N, T.Adj a b ∧ Heavy T m a b
  · obtain ⟨a, b, hab, hh⟩ := hx
    exact exists_centroid_aux hT m _ a b hab hh le_rfl
  · refine ⟨Classical.arbitrary N, ?_⟩
    intro c hac
    by_contra hle
    exact hx ⟨_, c, hac, by unfold Heavy; omega⟩

end Centroid

/-! ## The two-thirds split -/

section Split

variable {ι : Type*}

/-- Greedy: when every item is at most a third of `W` and the total is at
most `W`, grow `X` until it reaches a third; then `X` is below two thirds
and so is the rest. -/
theorem exists_two_thirds_split_greedy (F : Finset ι) (f : ι → ℕ) (W : ℕ)
    (hsum : ∑ c ∈ F, f c ≤ W) (hall : ∀ c ∈ F, 3 * f c ≤ W) :
    ∃ X ⊆ F, 3 * (∑ c ∈ X, f c) ≤ 2 * W ∧ 3 * (∑ c ∈ F \ X, f c) ≤ 2 * W := by
  classical
  induction F using Finset.induction_on with
  | empty => exact ⟨∅, Finset.empty_subset _, by simp, by simp⟩
  | insert c F hc ih =>
    have hF : ∑ x ∈ F, f x ≤ W :=
      le_trans (Finset.sum_le_sum_of_subset (Finset.subset_insert c F)) hsum
    obtain ⟨X, hXF, hX, hXc⟩ := ih hF fun x hx => hall x (Finset.mem_insert_of_mem hx)
    by_cases hthird : W ≤ 3 * (∑ x ∈ X, f x)
    · refine ⟨X, hXF.trans (Finset.subset_insert c F), hX, ?_⟩
      have hsub : X ⊆ insert c F := hXF.trans (Finset.subset_insert c F)
      have hs := Finset.sum_sdiff (f := f) hsub
      omega
    · refine ⟨insert c X, Finset.insert_subset_insert c hXF, ?_, ?_⟩
      · rw [Finset.sum_insert (by intro h; exact hc (hXF h))]
        have := hall c (Finset.mem_insert_self c F)
        omega
      · have heq : insert c F \ insert c X = F \ X := by
          rw [Finset.insert_sdiff_insert, Finset.sdiff_insert_of_notMem hc X]
        rw [heq]
        exact hXc

/-- Two thirds: items of total weight at most `W`, each at most half of
`W`, split into a part and its complement of weight at most two thirds
of `W` each. -/
theorem exists_two_thirds_split (F : Finset ι) (f : ι → ℕ) (W : ℕ)
    (hsum : ∑ c ∈ F, f c ≤ W) (hmax : ∀ c ∈ F, 2 * f c ≤ W) :
    ∃ X ⊆ F, 3 * (∑ c ∈ X, f c) ≤ 2 * W ∧ 3 * (∑ c ∈ F \ X, f c) ≤ 2 * W := by
  by_cases h : ∀ c ∈ F, 3 * f c ≤ W
  · exact exists_two_thirds_split_greedy F f W hsum h
  · push_neg at h
    obtain ⟨c, hc, hcW⟩ := h
    refine ⟨{c}, Finset.singleton_subset_iff.mpr hc, ?_, ?_⟩
    · rw [Finset.sum_singleton]
      have := hmax c hc
      omega
    · have hs := Finset.sum_sdiff (f := f) (Finset.singleton_subset_iff.mpr hc)
      rw [Finset.sum_singleton] at hs
      omega

end Split

/-! ## The bag-selection lemma -/

section Main

variable {N : Type*} [Fintype N] {V : Type*} [Fintype V]

/-- A tree decomposition of the edge relation `Edge` on the variables `V`. -/
structure TreeDecomposition (T : SimpleGraph N) (bag : N → Set V) (Edge : V → V → Prop) : Prop
    where
  /-- The decomposition graph is a tree. -/
  tree : T.IsTree
  /-- Every variable lies in some bag. -/
  vcover : ∀ x : V, ∃ c, x ∈ bag c
  /-- Every edge lies inside some bag. -/
  ecover : ∀ x y : V, Edge x y → ∃ c, x ∈ bag c ∧ y ∈ bag c
  /-- Running intersection: a variable that lies in two bags lies in every
  bag on the unique path between them. -/
  runint : ∀ (x : V) (a b c : N), x ∈ bag a → x ∈ bag b →
    c ∈ (upath tree a b).support → x ∈ bag c

/-- The variables whose home node lies on a side of `t` rooted at a node
of `X`. -/
def Homed (T : SimpleGraph N) (home : V → N) (t : N) (X : Finset N) : Set V :=
  {x | ∃ c ∈ X, home x ∈ Side T t c}

omit [Fintype V] in
lemma mem_Homed_iff {T : SimpleGraph N} {home : V → N} {t : N} {X : Finset N} {x : V} :
    x ∈ Homed T home t X ↔ home x ∈ X.biUnion fun c => (Side T t c).toFinset := by
  simp [Homed]

/-- The number of terminals homed in a node set is an additive measure. -/
noncomputable def homedMeasure (home : V → N) (Γ : Finset V) : AddMeasure N where
  val S := (Γ.filter fun x => home x ∈ S).card
  empty' := by simp
  add' := by
    intro A B hd
    have h1 : Γ.filter (fun x => home x ∈ A ∪ B) =
        Γ.filter (fun x => home x ∈ A) ∪ Γ.filter (fun x => home x ∈ B) := by
      ext x
      simp [and_or_left]
    have h2 : Disjoint (Γ.filter (fun x => home x ∈ A)) (Γ.filter (fun x => home x ∈ B)) := by
      rw [Finset.disjoint_left]
      intro x hx hx'
      exact Finset.disjoint_left.mp hd (Finset.mem_filter.mp hx).2 (Finset.mem_filter.mp hx').2
    rw [h1, Finset.card_union_of_disjoint h2]

omit [Fintype V] in
lemma homedMeasure_total (home : V → N) (Γ : Finset V) :
    (homedMeasure home Γ).val Finset.univ = Γ.card := by
  simp [homedMeasure]

/-- **The bag-selection lemma** (the graph side of `hbridge`). A constraint
network whose primal edge relation `Edge` has a tree decomposition of
width at most `w` admits a bag `bag t` and a split of its sides into two
groups such that the bag is small, every variable is in the bag or on one
side, no edge joins the two sides outside the bag, and each side holds at
most two thirds of the terminals `Γ`. -/
theorem exists_balanced_bag_separator (T : SimpleGraph N) (bag : N → Set V) (Edge : V → V → Prop)
    (D : TreeDecomposition T bag Edge) (home : V → N) (hhome : ∀ x, x ∈ bag (home x))
    (Γ : Finset V) (w : ℕ) (hwidth : ∀ c, Fintype.card {x // x ∈ bag c} ≤ w + 1) [Nonempty N] :
    ∃ (t : N) (X : Finset N),
      X ⊆ nb T t ∧
      (∀ x : V, x ∈ bag t ∨ x ∈ Homed T home t X ∨ x ∈ Homed T home t (nb T t \ X)) ∧
      (∀ x y : V, Edge x y → x ∉ bag t → y ∉ bag t →
        ¬ (x ∈ Homed T home t X ∧ y ∈ Homed T home t (nb T t \ X))) ∧
      Fintype.card {x // x ∈ bag t} ≤ w + 1 ∧
      3 * (Γ.filter fun x => x ∈ Homed T home t X).card ≤ 2 * Γ.card ∧
      3 * (Γ.filter fun x => x ∈ Homed T home t (nb T t \ X)).card ≤ 2 * Γ.card := by
  classical
  have htotal : (homedMeasure home Γ).val Finset.univ = Γ.card := homedMeasure_total home Γ
  obtain ⟨t, ht⟩ := exists_centroid D.tree (homedMeasure home Γ)
  -- the sides of `t` are pairwise disjoint
  have hpair : ∀ i ∈ nb T t, ∀ j ∈ nb T t, i ≠ j →
      Disjoint ((Side T t i).toFinset) ((Side T t j).toFinset) := by
    intro i hi j hj hne
    rw [Finset.disjoint_left]
    intro x hx hx'
    exact hne (Side.eq_of_mem_both D.tree (mem_nb.mp hi) (mem_nb.mp hj)
      (Set.mem_toFinset.mp hx) (Set.mem_toFinset.mp hx'))
  have hsum : ∑ c ∈ nb T t, (homedMeasure home Γ).val ((Side T t c).toFinset) ≤
      (homedMeasure home Γ).val Finset.univ := by
    have hp := node_partition D.tree (homedMeasure home Γ) t
    omega
  have hmax : ∀ c ∈ nb T t,
      2 * (homedMeasure home Γ).val ((Side T t c).toFinset) ≤
        (homedMeasure home Γ).val Finset.univ :=
    fun c hc => ht c (mem_nb.mp hc)
  obtain ⟨X, hXF, hX, hXc⟩ :=
    exists_two_thirds_split (nb T t) (fun c => (homedMeasure home Γ).val ((Side T t c).toFinset))
      ((homedMeasure home Γ).val Finset.univ) hsum hmax
  rw [htotal] at hX hXc
  -- the measure of a group of sides is the sum of its sides' measures ...
  have hgroup : ∀ Y : Finset N, Y ⊆ nb T t →
      (homedMeasure home Γ).val (Y.biUnion fun c => (Side T t c).toFinset) =
        ∑ c ∈ Y, (homedMeasure home Γ).val ((Side T t c).toFinset) := by
    intro Y hYF
    exact (homedMeasure home Γ).biUnion Y _ fun i hi j hj hne =>
      hpair i (hYF hi) j (hYF hj) hne
  -- ... and it is the number of terminals homed on it
  have hterm : ∀ Y : Finset N,
      (Γ.filter fun x => x ∈ Homed T home t Y).card =
        (homedMeasure home Γ).val (Y.biUnion fun c => (Side T t c).toFinset) := by
    intro Y
    simp only [homedMeasure]
    congr 1
    ext x
    simp [mem_Homed_iff]
  refine ⟨t, X, hXF, ?_, ?_, hwidth t, ?_, ?_⟩
  · -- every variable is in the bag or on one of the two sides
    intro x
    by_cases hxt : home x = t
    · exact Or.inl (hxt ▸ hhome x)
    · obtain ⟨c, hac, hxc⟩ := exists_mem_Side_of_ne D.tree (fun h => hxt h.symm)
      by_cases hcX : c ∈ X
      · exact Or.inr (Or.inl ⟨c, hcX, hxc⟩)
      · exact Or.inr (Or.inr ⟨c, Finset.mem_sdiff.mpr ⟨mem_nb.mpr hac, hcX⟩, hxc⟩)
  · -- no edge joins the two sides outside the bag
    intro x y hxy hxt hyt ⟨hx, hy⟩
    obtain ⟨c, hcX, hxc⟩ := hx
    obtain ⟨c', hc'X, hyc⟩ := hy
    obtain ⟨d, hxd, hyd⟩ := D.ecover x y hxy
    have hxs : Same T t (home x) d :=
      ⟨upath D.tree (home x) d, fun hmem => hxt (D.runint x (home x) d t (hhome x) hxd hmem)⟩
    have hys : Same T t (home y) d :=
      ⟨upath D.tree (home y) d, fun hmem => hyt (D.runint y (home y) d t (hhome y) hyd hmem)⟩
    have e1 : Same T t c (home x) := hxc
    have e2 : Same T t c' (home y) := hyc
    have hcd : c = c' :=
      Side.eq_of_mem_both D.tree (mem_nb.mp (hXF hcX))
        (mem_nb.mp (Finset.mem_sdiff.mp hc'X).1) (e1.trans hxs) (e2.trans hys)
    exact (Finset.mem_sdiff.mp hc'X).2 (hcd ▸ hcX)
  · -- balance of the first side
    rw [hterm X, hgroup X hXF]
    exact hX
  · -- balance of the second side
    rw [hterm (nb T t \ X), hgroup (nb T t \ X) fun _ hx => (Finset.mem_sdiff.mp hx).1]
    exact hXc

end Main
