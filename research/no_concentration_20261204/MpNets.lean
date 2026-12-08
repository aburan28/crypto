/-
  MpNets.lean — networks for `M_p`: constraint systems with gate
  variables, and what a separator assignment counts.

  MpModel.door1_closed_of_mp speaks of constraint systems on the terminals
  alone (`Var b`), whose solutions are the points of `M_p`. A network that
  computes `z = x · y mod p` has gate variables, and its solutions project
  onto the points of `M_p`. This file adds them.

  Proved here:

    * `NetVar b g` — the terminals and `g` gate variables. `Projects`: the
      solutions project onto the points of `M_p`. `Determined`: a solution
      is determined by its input bits (the network is deterministic).
    * `combine`, `combine_sat`, `combine_eqOn_*` — the bridge of Bridge0
      with its separator agreement: the combined assignment (u on A, w on
      B, σ on S) satisfies the system and agrees with σ on S.
      `Bridge0.bridge_monochromatic` states the first two agreements only.
    * `card_sat_of_net` — a network for `M_p` that is determined by its
      inputs has `2 ^ (2 * b)` solutions; `door1_closed_of_mp_net` — the
      chain's end for a network, as `Door4Except.door1_closed_of_mp_with_exceptions`.
    * `card_rect_eq` — **per separator assignment, the rectangle of a
      covering, separated split has as many points as there are input pairs
      whose solution has that separator restriction.** The bridge completes
      every point of `AsideF σ ×ˢ BsideF σ` to a solution; the network being
      determined, the input pair recovers the point.

  Why the last item is the one to prove. In a separated system ON THE
  TERMINALS ALONE no split puts an x-bit on the A side and a y-bit on the
  B side: the rectangle of the points `(2 ^ i, 0)` and `(0, 2 ^ j)` would
  complete to a solution with inputs `(2 ^ i, 2 ^ j)` and all z-bits `0`,
  against `2 ^ (i + j) mod p ≠ 0` for odd `p`. (First stated without the
  qualifier, as a reading. MpSplit.lean shows it, and shows that it fails
  with a gate in the separator: a gate can copy `x` across.) So for a
  system on the terminals a row that fixes an operand faces a side
  without input bits, and the degenerate cubes of the chain (README
  sections 5 and 13) are not rectangles of the variable space. They are
  rectangles of the terminal relation `M_p`. The identity above is the
  bridge between the two levels: a bound on the input pairs with a given
  separator restriction bounds the per-assignment rectangle, which is the
  count hypothesis of the chain.

  The toy (process rule of README section 14) is a one-gate network at
  `b = 1`, `p = 3` (`g = x ∧ y`, `z = g`): its hypotheses are checked, and
  the identity is evaluated on a split of it. Checked like Door4Except.lean,
  with Door4Except.olean compiled first. Audit: mp_nets_audit.log
  (standard axioms, no sorryAx).
-/

import Door4Except

open Classical Bridge0 BagSeparator BridgeSep Door4FromFibres RectangleFibre Door4Network
  Door4Classes MpModel Door4Except

namespace MpNets

/-! ## 1. The bridge with its separator assignment -/

variable {Var : Type} [Fintype Var]

/-- The combined assignment of `Bridge0.bridge_monochromatic`: `u` on the
A-side, `w` on the B-side, `σ` on the separator. -/
noncomputable def combine (A B : Set Var) (u w σ : Var → Bool) : Var → Bool :=
  fun x => if x ∈ A then u x else if x ∈ B then w x else σ x

omit [Fintype Var] in
/-- **The combined assignment satisfies the system.** -/
theorem combine_sat (cs : Set (Constraint Var)) {A B S : Set Var}
    (hsep : Separated cs A B S) (hAB : ∀ x, x ∈ A → x ∉ B)
    (hAS : ∀ x, x ∈ A → x ∉ S) (hBS : ∀ x, x ∈ B → x ∉ S) (σ u w : Var → Bool)
    (hu : Aside cs A S σ u) (hw : Bside cs B S σ w) : Sat cs (combine A B u w σ) := by
  obtain ⟨v_u, hv_u, hSu, hAu⟩ := hu
  obtain ⟨v_w, hv_w, hSw, hBw⟩ := hw
  intro c hc
  rcases hsep c hc with hscope | hscope
  · have hagree : Set.EqOn (combine A B u w σ) v_u c.scope := by
      intro x hx
      have hx' := hscope hx
      by_cases hA : x ∈ A
      · have hzx : combine A B u w σ x = u x := by simp [combine, hA]
        rw [hzx]
        exact (hAu hA).symm
      · have hSx : x ∈ S := by
          rcases Set.mem_or_mem_of_mem_union hx' with h | h
          · exact absurd h hA
          · exact h
        have hB : x ∉ B := fun hb => hBS x hb hSx
        have hzx : combine A B u w σ x = σ x := by simp [combine, hA, hB]
        rw [hzx]
        exact (hSu hSx).symm
    exact (c.dep _ _ hagree).mpr (hv_u c hc)
  · have hagree : Set.EqOn (combine A B u w σ) v_w c.scope := by
      intro x hx
      have hx' := hscope hx
      have hA : x ∉ A := by
        intro h
        rcases Set.mem_or_mem_of_mem_union hx' with h' | h'
        · exact hAB x h h'
        · exact hAS x h h'
      by_cases hB : x ∈ B
      · have hzx : combine A B u w σ x = w x := by simp [combine, hA, hB]
        rw [hzx]
        exact (hBw hB).symm
      · have hSx : x ∈ S := by
          rcases Set.mem_or_mem_of_mem_union hx' with h' | h'
          · exact absurd h' hB
          · exact h'
        have hzx : combine A B u w σ x = σ x := by simp [combine, hA, hB]
        rw [hzx]
        exact (hSw hSx).symm
    exact (c.dep _ _ hagree).mpr (hv_w c hc)

omit [Fintype Var] in
theorem combine_eqOn_A (A B : Set Var) (u w σ : Var → Bool) :
    Set.EqOn (combine A B u w σ) u A := by
  intro x hx
  show (if x ∈ A then u x else if x ∈ B then w x else σ x) = u x
  rw [if_pos hx]

omit [Fintype Var] in
theorem combine_eqOn_B (A B : Set Var) (u w σ : Var → Bool) (hAB : ∀ x, x ∈ A → x ∉ B) :
    Set.EqOn (combine A B u w σ) w B := by
  intro x hx
  have hA : x ∉ A := fun hxA => hAB x hxA hx
  show (if x ∈ A then u x else if x ∈ B then w x else σ x) = w x
  rw [if_neg hA, if_pos hx]

omit [Fintype Var] in
theorem combine_eqOn_S (A B S : Set Var) (u w σ : Var → Bool) (hAS : ∀ x, x ∈ A → x ∉ S)
    (hBS : ∀ x, x ∈ B → x ∉ S) : Set.EqOn (combine A B u w σ) σ S := by
  intro x hx
  have hA : x ∉ A := fun hxA => hAS x hxA hx
  have hB : x ∉ B := fun hxB => hBS x hxB hx
  show (if x ∈ A then u x else if x ∈ B then w x else σ x) = σ x
  rw [if_neg hA, if_neg hB]

omit [Fintype Var] in
lemma Ext_apply (A : Set Var) (u : {x // x ∈ A} → Bool) (x : Var) (h : x ∈ A) :
    Door4Network.Ext A u x = u ⟨x, h⟩ := dif_pos h

omit [Fintype Var] in
lemma mem_AsideF (cs : Set (Constraint Var)) (A S : Set Var) [Fintype {x // x ∈ A}]
    (σ : {x // x ∈ S} → Bool) (u : {x // x ∈ A} → Bool) :
    u ∈ AsideF cs A S σ ↔ Aside cs A S (Door4Network.Ext S σ) (Door4Network.Ext A u) := by
  simp [AsideF]

omit [Fintype Var] in
lemma mem_BsideF (cs : Set (Constraint Var)) (B S : Set Var) [Fintype {x // x ∈ B}]
    (σ : {x // x ∈ S} → Bool) (w : {x // x ∈ B} → Bool) :
    w ∈ BsideF cs B S σ ↔ Bside cs B S (Door4Network.Ext S σ) (Door4Network.Ext B w) := by
  simp [BsideF]

omit [Fintype Var] in
/-- If the combined assignments of two pairs agree, so do the pairs. -/
lemma pair_eq_of_combine_eq {A B : Set Var} (hAB : ∀ x, x ∈ A → x ∉ B)
    (u₁ u₂ : {x // x ∈ A} → Bool) (w₁ w₂ : {x // x ∈ B} → Bool) (σ : Var → Bool)
    (h : combine A B (Door4Network.Ext A u₁) (Door4Network.Ext B w₁) σ
        = combine A B (Door4Network.Ext A u₂) (Door4Network.Ext B w₂) σ) :
    u₁ = u₂ ∧ w₁ = w₂ := by
  refine ⟨?_, ?_⟩ <;> funext x <;> obtain ⟨v, hv⟩ := x
  · calc u₁ ⟨v, hv⟩ = Door4Network.Ext A u₁ v := (Ext_apply A u₁ v hv).symm
      _ = combine A B (Door4Network.Ext A u₁) (Door4Network.Ext B w₁) σ v :=
          (combine_eqOn_A A B _ _ _ hv).symm
      _ = combine A B (Door4Network.Ext A u₂) (Door4Network.Ext B w₂) σ v := by rw [h]
      _ = Door4Network.Ext A u₂ v := combine_eqOn_A A B _ _ _ hv
      _ = u₂ ⟨v, hv⟩ := Ext_apply A u₂ v hv
  · calc w₁ ⟨v, hv⟩ = Door4Network.Ext B w₁ v := (Ext_apply B w₁ v hv).symm
      _ = combine A B (Door4Network.Ext A u₁) (Door4Network.Ext B w₁) σ v :=
          (combine_eqOn_B A B _ _ _ hAB hv).symm
      _ = combine A B (Door4Network.Ext A u₂) (Door4Network.Ext B w₂) σ v := by rw [h]
      _ = Door4Network.Ext B w₂ v := combine_eqOn_B A B _ _ _ hAB hv
      _ = w₂ ⟨v, hv⟩ := Ext_apply B w₂ v hv

/-! ## 2. Networks: constraint systems with gate variables -/

/-- Variables of a network for `M_p`: the terminals and `g` gate variables. -/
def NetVar (b g : ℕ) : Type := MpModel.Var b ⊕ Fin g

instance {b g : ℕ} : Fintype (NetVar b g) := inferInstanceAs (Fintype (MpModel.Var b ⊕ Fin g))

/-- The x-bits of a network assignment. -/
def xpartN {b g : ℕ} (a : NetVar b g → Bool) : Fin b → Bool :=
  fun i => a (Sum.inl (Sum.inl i))

/-- The y-bits of a network assignment. -/
def ypartN {b g : ℕ} (a : NetVar b g → Bool) : Fin b → Bool :=
  fun i => a (Sum.inl (Sum.inr (Sum.inl i)))

/-- **The network computes `M_p`**: its solutions project onto the points of
`M_p`, and every point is the terminal part of a solution. -/
def Projects (b p g : ℕ) (ns : Set (Constraint (NetVar b g))) : Prop :=
  ∀ z : MpModel.Var b → Bool, IsMp p z ↔ ∃ u : Fin g → Bool, Sat ns (Sum.elim z u)

/-- **The network is deterministic**: a solution is determined by its input
bits. -/
def Determined (b g : ℕ) (ns : Set (Constraint (NetVar b g))) : Prop :=
  ∀ a a', Sat ns a → Sat ns a' → xpartN a = xpartN a' → ypartN a = ypartN a' → a = a'

/-- The solution with input pair `q`, for a network that computes `M_p`. -/
noncomputable def sol (b p g : ℕ) (ns : Set (Constraint (NetVar b g)))
    (hproj : Projects b p g ns) (q : (Fin b → Bool) × (Fin b → Bool)) : NetVar b g → Bool :=
  Sum.elim (mk p q.1 q.2) (Classical.choose ((hproj (mk p q.1 q.2)).mp (mk_isMp p q.1 q.2)))

lemma sol_sat (b p g : ℕ) (ns : Set (Constraint (NetVar b g))) (hproj : Projects b p g ns)
    (q : (Fin b → Bool) × (Fin b → Bool)) : Sat ns (sol b p g ns hproj q) :=
  Classical.choose_spec ((hproj (mk p q.1 q.2)).mp (mk_isMp p q.1 q.2))

lemma xpart_sol (b p g : ℕ) (ns : Set (Constraint (NetVar b g))) (hproj : Projects b p g ns)
    (q : (Fin b → Bool) × (Fin b → Bool)) : xpartN (sol b p g ns hproj q) = q.1 := rfl

lemma ypart_sol (b p g : ℕ) (ns : Set (Constraint (NetVar b g))) (hproj : Projects b p g ns)
    (q : (Fin b → Bool) × (Fin b → Bool)) : ypartN (sol b p g ns hproj q) = q.2 := rfl

/-- Every solution is the solution of its own input pair. -/
lemma sol_eq (b p g : ℕ) (ns : Set (Constraint (NetVar b g))) (hproj : Projects b p g ns)
    (hdet : Determined b g ns) {a : NetVar b g → Bool} (ha : Sat ns a) :
    a = sol b p g ns hproj (xpartN a, ypartN a) := by
  refine hdet _ _ ha (sol_sat b p g ns hproj _) ?_ ?_ <;> rfl

/-- **A network for `M_p` that is determined by its inputs has `2 ^ (2 * b)`
solutions**: one per pair of inputs. -/
theorem card_sat_of_net (b p g : ℕ) (ns : Set (Constraint (NetVar b g)))
    (hproj : Projects b p g ns) (hdet : Determined b g ns) :
    Fintype.card {a : NetVar b g → Bool // Sat ns a} = 2 ^ (2 * b) := by
  have e : {a : NetVar b g → Bool // Sat ns a} ≃ (Fin b → Bool) × (Fin b → Bool) :=
    { toFun := fun a => (xpartN a.1, ypartN a.1)
      invFun := fun q => ⟨sol b p g ns hproj q, sol_sat b p g ns hproj q⟩
      left_inv := fun a => Subtype.ext (sol_eq b p g ns hproj hdet a.2).symm
      right_inv := fun q => rfl }
  rw [Fintype.card_congr e, Fintype.card_prod, Fintype.card_fun, Fintype.card_fin,
    Fintype.card_bool, ← Nat.pow_add]
  congr 1
  omega

/-- **The chain's end for a network** — `Door4Except.door1_closed_of_mp_with_exceptions`
for a system with gate variables. The count is discharged by
`card_sat_of_net`; `hfib`, `hexc` and `hdisp` remain the inputs. -/
theorem door1_closed_of_mp_net (b p g : ℕ) (ns : Set (Constraint (NetVar b g)))
    (hproj : Projects b p g ns) (hdet : Determined b g ns)
    {Edge : NetVar b g → NetVar b g → Prop} {N : Type*} [Fintype N] [Nonempty N]
    {T : SimpleGraph N} {bag : N → Set (NetVar b g)}
    (D : TreeDecomposition T bag Edge)
    (hclique : ∀ c ∈ ns, ∀ x ∈ c.scope, ∀ y ∈ c.scope, Edge x y)
    (Good Exc : (A B S : Set (NetVar b g)) → Finset ({x // x ∈ A} → Bool) →
      Finset ({x // x ∈ B} → Bool) → Prop)
    (d l eps w R R' F F' : ℕ) (hl : d - l = b / 2)
    (heps : 4 * eps + 2 * loss (2 * b + 2) ≤ b) (hb : 8 ≤ b)
    (hEF : 2 ^ (d - l + eps) ≤ F)
    (hRF : R * F ≤ (2 * b + 1) * 2 ^ b) (hR'F' : R' * F' ≤ (2 * b + 1) * 2 ^ b)
    (hfib : ∀ (A B S : Set (NetVar b g)) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), Good A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf ns A B u v) →
        ((∀ u ∈ U, (completes (RelOf ns A B) u).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ v ∈ V, (completesLeft (RelOf ns A B) v).card ≤ 2 ^ (d - l + eps))))
    (hexc : ∀ (A B S : Set (NetVar b g)) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), Exc A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf ns A B u v) →
        ∃ D : Finset ({x // x ∈ A} → Bool), ∃ D' : Finset ({x // x ∈ B} → Bool),
          D.card ≤ R ∧ D'.card ≤ R' ∧
          (∀ u ∈ U, u ∉ D → (completes (RelOf ns A B) u).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ v ∈ V, v ∉ D' →
            (completesLeft (RelOf ns A B) v).card ≤ 2 ^ (d - l + eps)) ∧
          (∀ u ∈ U, (completes (RelOf ns A B) u).card ≤ F) ∧
          (∀ v ∈ V, (completesLeft (RelOf ns A B) v).card ≤ F'))
    (hdisp : ∀ (A B S : Set (NetVar b g)) [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}]
        [Fintype {x // x ∈ S}] (U V), ¬ Good A B S U V → ¬ Exc A B S U V →
        (∀ u ∈ U, ∀ v ∈ V, RelOf ns A B u v) → U.card * V.card ≤ 2 ^ (b + 2 * eps))
    (hwidth : ∀ c, Fintype.card {x // x ∈ bag c} ≤ w + 1) :
    ¬ (w ≤ b / 3) := by
  refine Door4Except.door1_closed_of_tree_decomposition_with_exceptions ns D hclique Good Exc
    b d l eps w R R' F F' hl heps hb ?_ hEF hRF hR'F' hfib hexc hdisp hwidth
  rw [card_sat_of_net b p g ns hproj hdet]

/-! ## 3. What a separator assignment counts -/

/-- **Per separator assignment, the rectangle of a covering, separated
split has as many points as there are input pairs whose solution has that
separator restriction.** The bridge completes every point of
`AsideF σ ×ˢ BsideF σ` to a solution agreeing with `σ` on S; the network
being determined, the input pair of that solution recovers the point; and
every input pair counted on the right comes from one point. -/
theorem card_rect_eq (b p g : ℕ) (ns : Set (Constraint (NetVar b g)))
    (hproj : Projects b p g ns) (hdet : Determined b g ns) {A B S : Set (NetVar b g)}
    [Fintype {x // x ∈ A}] [Fintype {x // x ∈ B}] [Fintype {x // x ∈ S}]
    (hsep : Separated ns A B S) (hAB : ∀ x, x ∈ A → x ∉ B)
    (hAS : ∀ x, x ∈ A → x ∉ S) (hBS : ∀ x, x ∈ B → x ∉ S)
    (hcover : ∀ x : NetVar b g, x ∈ A ∨ x ∈ B ∨ x ∈ S)
    (σ : {x // x ∈ S} → Bool) :
    ((AsideF ns A S σ) ×ˢ (BsideF ns B S σ)).card
      = (Finset.univ.filter fun q : (Fin b → Bool) × (Fin b → Bool) =>
          ∀ x : NetVar b g, x ∈ S →
            sol b p g ns hproj q x = Door4Network.Ext S σ x).card := by
  have hsat : ∀ u : {x // x ∈ A} → Bool, ∀ w : {x // x ∈ B} → Bool,
      u ∈ AsideF ns A S σ → w ∈ BsideF ns B S σ →
      Sat ns (combine A B (Door4Network.Ext A u) (Door4Network.Ext B w)
        (Door4Network.Ext S σ)) :=
    fun u w hu hw => combine_sat ns hsep hAB hAS hBS _ _ _ ((mem_AsideF ns A S σ u).mp hu)
      ((mem_BsideF ns B S σ w).mp hw)
  refine Finset.card_bij (i := fun uw _ =>
      (xpartN (combine A B (Door4Network.Ext A uw.1) (Door4Network.Ext B uw.2)
          (Door4Network.Ext S σ)),
        ypartN (combine A B (Door4Network.Ext A uw.1) (Door4Network.Ext B uw.2)
          (Door4Network.Ext S σ)))) ?_ ?_ ?_
  · rintro ⟨u, w⟩ hw
    simp only [Finset.mem_product] at hw
    have h1 := hsat u w hw.1 hw.2
    have h2 : Set.EqOn (combine A B (Door4Network.Ext A u) (Door4Network.Ext B w)
        (Door4Network.Ext S σ)) (Door4Network.Ext S σ) S :=
      combine_eqOn_S A B S _ _ _ hAS hBS
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    intro x hx
    rw [← sol_eq b p g ns hproj hdet h1]
    exact h2 hx
  · rintro ⟨u₁, w₁⟩ h₁ ⟨u₂, w₂⟩ h₂ heq
    simp only [Finset.mem_product] at h₁ h₂
    have hp := pair_eq_of_combine_eq hAB u₁ u₂ w₁ w₂ (Door4Network.Ext S σ)
      (hdet _ _ (hsat u₁ w₁ h₁.1 h₁.2) (hsat u₂ w₂ h₂.1 h₂.2)
        (congrArg Prod.fst heq) (congrArg Prod.snd heq))
    exact Prod.ext hp.1 hp.2
  · intro q hq
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hq
    refine ⟨(Restr A (sol b p g ns hproj q), Restr B (sol b p g ns hproj q)), ?_, ?_⟩
    · simp only [Finset.mem_product]
      exact ⟨(mem_AsideF ns A S σ _).mpr
          ⟨sol b p g ns hproj q, sol_sat b p g ns hproj q, hq, ext_restrict A _⟩,
        (mem_BsideF ns B S σ _).mpr
          ⟨sol b p g ns hproj q, sol_sat b p g ns hproj q, hq, ext_restrict B _⟩⟩
    · have hc : combine A B (Door4Network.Ext A (Restr A (sol b p g ns hproj q)))
          (Door4Network.Ext B (Restr B (sol b p g ns hproj q))) (Door4Network.Ext S σ)
          = sol b p g ns hproj q := by
        funext x
        rcases hcover x with hA | hB | hS
        · rw [combine_eqOn_A A B _ _ _ hA, (ext_restrict A _ hA).symm]
        · rw [combine_eqOn_B A B _ _ _ hAB hB, (ext_restrict B _ hB).symm]
        · rw [combine_eqOn_S A B S _ _ _ hAS hBS hS, ← hq x hS]
      show (xpartN (combine A B (Door4Network.Ext A (Restr A (sol b p g ns hproj q)))
            (Door4Network.Ext B (Restr B (sol b p g ns hproj q))) (Door4Network.Ext S σ)),
          ypartN (combine A B (Door4Network.Ext A (Restr A (sol b p g ns hproj q)))
            (Door4Network.Ext B (Restr B (sol b p g ns hproj q)))
            (Door4Network.Ext S σ))) = q
      rw [hc, xpart_sol, ypart_sol]

/-! ## 4. Toy: a one-gate network at `b = 1` -/

/-- The variables of the toy network: the x-bit, the y-bit, the z-bit, and
one gate. -/
def toyX : NetVar 1 1 := Sum.inl (Sum.inl 0)
def toyY : NetVar 1 1 := Sum.inl (Sum.inr (Sum.inl 0))
def toyZ : NetVar 1 1 := Sum.inl (Sum.inr (Sum.inr 0))
def toyG : NetVar 1 1 := Sum.inr 0

/-- The gate: `g = x ∧ y`. -/
def toyC1 : Constraint (NetVar 1 1) where
  scope := {toyX, toyY, toyG}
  pred a := a toyG = (a toyX && a toyY)
  dep v v' h := by
    have h1 : v toyG = v' toyG := h (by simp)
    have h2 : v toyX = v' toyX := h (by simp)
    have h3 : v toyY = v' toyY := h (by simp)
    simp only [h1, h2, h3]

/-- The output: `z = g`. -/
def toyC2 : Constraint (NetVar 1 1) where
  scope := {toyZ, toyG}
  pred a := a toyZ = a toyG
  dep v v' h := by
    have h1 : v toyZ = v' toyZ := h (by simp)
    have h2 : v toyG = v' toyG := h (by simp)
    simp only [h1, h2]

/-- The toy network. -/
def toyNs : Set (Constraint (NetVar 1 1)) := {toyC1, toyC2}

theorem sat_toyNs (a : NetVar 1 1 → Bool) :
    Sat toyNs a ↔ a toyG = (a toyX && a toyY) ∧ a toyZ = a toyG := by
  constructor
  · intro h
    exact ⟨h toyC1 (by simp [toyNs]), h toyC2 (by simp [toyNs])⟩
  · rintro ⟨h1, h2⟩ c hc
    have h : c = toyC1 ∨ c = toyC2 := by simpa [toyNs] using hc
    rcases h with rfl | rfl
    · exact h1
    · exact h2

/-- For 1-bit inputs and `p = 3` the product is `x ∧ y`, bit for bit. -/
theorem toy_arith : ∀ X Y : Bool,
    ((Nat.ofBits (fun _ : Fin 1 => X) * Nat.ofBits (fun _ : Fin 1 => Y) % 3).testBit 0 : Bool)
      = (X && Y) := by
  decide

/-- The toy network computes `M_3`. -/
theorem toyProjects : Projects 1 3 1 toyNs := by
  intro z
  have h0 : ∀ i : Fin 1, i = 0 := fun i => Subsingleton.elim i 0
  have hx : xpart z = fun _ => z (Sum.inl 0) := by
    funext i
    rw [h0 i]
    rfl
  have hy : ypart z = fun _ => z (Sum.inr (Sum.inl 0)) := by
    funext i
    rw [h0 i]
    rfl
  have hzp : ∀ i : Fin 1, zpart z i = z (Sum.inr (Sum.inr 0)) := by
    intro i
    rw [h0 i]
    rfl
  constructor
  · intro h
    have hi : zpart z 0 = (Nat.ofBits (xpart z) * Nat.ofBits (ypart z) % 3).testBit 0 := h 0
    rw [hx, hy, toy_arith, hzp 0] at hi
    refine ⟨fun _ => z (Sum.inl 0) && z (Sum.inr (Sum.inl 0)), ?_⟩
    rw [sat_toyNs]
    simp only [toyX, toyY, toyZ, toyG, Sum.elim_inl, Sum.elim_inr]
    exact ⟨trivial, hi⟩
  · rintro ⟨u, hu⟩
    rw [sat_toyNs] at hu
    simp only [toyX, toyY, toyZ, toyG, Sum.elim_inl, Sum.elim_inr] at hu
    intro i
    rw [hzp i, hx, hy, h0 i, Fin.val_zero, toy_arith, hu.2]
    exact hu.1

/-- The toy network is determined by its inputs. -/
theorem toyDetermined : Determined 1 1 toyNs := by
  intro a a' ha ha' hx hy
  rw [sat_toyNs] at ha ha'
  have hxy : a toyX = a' toyX ∧ a toyY = a' toyY := ⟨congrFun hx 0, congrFun hy 0⟩
  have hg : a toyG = a' toyG := by rw [ha.1, ha'.1, hxy.1, hxy.2]
  funext v
  have h0 : ∀ i : Fin 1, i = 0 := fun i => Subsingleton.elim i 0
  rcases v with (⟨i | i⟩ | i)
  · rw [h0 i]
    show a toyX = a' toyX
    exact hxy.1
  · rcases i with i | i
    · rw [h0 i]
      show a toyY = a' toyY
      exact hxy.2
    · rw [h0 i]
      show a toyZ = a' toyZ
      rw [ha.2, ha'.2, hg]
  · rw [h0 i]
    show a toyG = a' toyG
    exact hg

/-- **The toy network has four solutions**, as `card_sat_of_net` says. -/
theorem toy_card : Fintype.card {a : NetVar 1 1 → Bool // Sat toyNs a} = 4 := by
  rw [card_sat_of_net 1 3 1 toyNs toyProjects toyDetermined]
  norm_num

/-- A split of the toy network: `A = {x, y}`, `B = {z}`, `S = {g}`. -/
def toyA : Set (NetVar 1 1) := {toyX, toyY}
def toyB : Set (NetVar 1 1) := {toyZ}
def toyS : Set (NetVar 1 1) := {toyG}

namespace ToyFacts

/-- Equality of network variables is decidable by structure. The scope keeps
it to the finite checks of the toy: as a global instance it would change
the `Fintype` instances that the statements of the chain carry for
`{x // x ∈ A} → Bool`. -/
scoped instance decEqNetVar {b g : ℕ} : DecidableEq (NetVar b g) :=
  inferInstanceAs (DecidableEq ((Fin b ⊕ Fin b ⊕ Fin b) ⊕ Fin g))

theorem toy_hab : ∀ x : NetVar 1 1, x ∈ toyA → x ∉ toyB := by
  intro x hx
  simp only [toyA, Set.mem_insert_iff, Set.mem_singleton_iff] at hx
  rcases hx with rfl | rfl <;> simp only [toyB, Set.mem_singleton_iff] <;> decide

theorem toy_has : ∀ x : NetVar 1 1, x ∈ toyA → x ∉ toyS := by
  intro x hx
  simp only [toyA, Set.mem_insert_iff, Set.mem_singleton_iff] at hx
  rcases hx with rfl | rfl <;> simp only [toyS, Set.mem_singleton_iff] <;> decide

theorem toy_hbs : ∀ x : NetVar 1 1, x ∈ toyB → x ∉ toyS := by
  intro x hx
  simp only [toyB, Set.mem_singleton_iff] at hx
  rcases hx with rfl | rfl
  · simp only [toyS, Set.mem_singleton_iff]
    decide

theorem toy_hcover : ∀ x : NetVar 1 1, x ∈ toyA ∨ x ∈ toyB ∨ x ∈ toyS := by
  simp only [toyA, toyB, toyS, Set.mem_insert_iff, Set.mem_singleton_iff]
  decide

end ToyFacts

theorem toySeparated : Separated toyNs toyA toyB toyS := by
  intro c hc
  have h : c = toyC1 ∨ c = toyC2 := by simpa [toyNs] using hc
  rcases h with rfl | rfl
  · left
    intro x hx
    simp only [toyC1, Set.mem_insert_iff, Set.mem_singleton_iff] at hx
    rcases hx with rfl | rfl | rfl <;> simp [toyA, toyS]
  · right
    intro x hx
    simp only [toyC2, Set.mem_insert_iff, Set.mem_singleton_iff] at hx
    rcases hx with rfl | rfl <;> simp [toyB, toyS]

/-- The solution with input pair `q`, written out: the gate is `x ∧ y`. -/
def toySol (q : (Fin 1 → Bool) × (Fin 1 → Bool)) : NetVar 1 1 → Bool :=
  Sum.elim (mk 3 q.1 q.2) (fun _ => q.1 0 && q.2 0)

theorem sat_toySol (q : (Fin 1 → Bool) × (Fin 1 → Bool)) : Sat toyNs (toySol q) := by
  rw [sat_toyNs]
  have h0 : ∀ i : Fin 1, i = 0 := fun i => Subsingleton.elim i 0
  have e1 : q.1 = fun _ : Fin 1 => q.1 0 := funext fun i => by rw [h0 i]
  have e2 : q.2 = fun _ : Fin 1 => q.2 0 := funext fun i => by rw [h0 i]
  refine ⟨rfl, ?_⟩
  show (Nat.ofBits q.1 * Nat.ofBits q.2 % 3).testBit 0 = (q.1 0 && q.2 0)
  rw [e1, e2, toy_arith]

theorem toy_sol_eq (q : (Fin 1 → Bool) × (Fin 1 → Bool)) :
    sol 1 3 1 toyNs toyProjects q = toySol q :=
  toyDetermined _ _ (sol_sat 1 3 1 toyNs toyProjects q) (sat_toySol q) rfl rfl

lemma toy_ext_S0 (x : NetVar 1 1) : Door4Network.Ext toyS (fun _ => false) x = false := by
  show (if h : x ∈ toyS then (fun _ : {y // y ∈ toyS} => (false : Bool)) ⟨x, h⟩ else false)
    = false
  by_cases h : x ∈ toyS
  · rw [dif_pos h]
  · rw [dif_neg h]

/-- **The identity on the toy split.** With `σ = 0` the rectangle has `3`
points: the input pairs whose gate is `0`. -/
theorem toy_rect :
    ((AsideF toyNs toyA toyS (fun _ => false)) ×ˢ (BsideF toyNs toyB toyS (fun _ => false))).card
        = 3 := by
  rw [card_rect_eq 1 3 1 toyNs toyProjects toyDetermined toySeparated ToyFacts.toy_hab
    ToyFacts.toy_has ToyFacts.toy_hbs ToyFacts.toy_hcover]
  have hmem : ∀ q : (Fin 1 → Bool) × (Fin 1 → Bool),
      (∀ x : NetVar 1 1, x ∈ toyS →
        sol 1 3 1 toyNs toyProjects q x = Door4Network.Ext toyS (fun _ => false) x)
        ↔ (q.1 0 && q.2 0) = false := by
    intro q
    constructor
    · intro h
      have h1 := h toyG (by simp [toyS])
      rw [toy_sol_eq q] at h1
      simp only [toySol, toyG, Sum.elim_inr, toy_ext_S0] at h1
      exact h1
    · intro h x hx
      have hxG : x = toyG := by simpa [toyS] using hx
      rw [hxG, toy_sol_eq q]
      simp only [toySol, toyG, Sum.elim_inr, toy_ext_S0]
      exact h
  have hset : (Finset.univ.filter fun q : (Fin 1 → Bool) × (Fin 1 → Bool) =>
      ∀ x : NetVar 1 1, x ∈ toyS →
        sol 1 3 1 toyNs toyProjects q x = Door4Network.Ext toyS (fun _ => false) x)
      = Finset.univ.filter (fun q : (Fin 1 → Bool) × (Fin 1 → Bool) =>
          (q.1 0 && q.2 0) = false) := by
    ext q
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]
    exact hmem q
  rw [hset]
  decide

end MpNets
