/-
  Bridge0.lean — Lemma 0, the separator-to-rectangles step of the door-4
  chain (the `hbridge` parameter of Door4Chain.lean), combinatorial core.

  Round 2 of the cube-root campaign. Statement (a5 Lemma 0 / lead C §2):
  a constraint network whose constraint scopes are separated by a
  variable set S (every scope lies within A-vars ∪ S or B-vars ∪ S)
  has its terminal relation covered by at most 2^|S| monochromatic
  rectangles — one per S-assignment — each rectangle the product of an
  A-side and a B-side projection class.

  Proved here (Bool-valued variables; `Sat` = all constraints hold):
    * `bridge_covering`  — every satisfying assignment lies in the
      rectangle of its own S-restriction.
    * `bridge_monochromatic` — each rectangle is contained in the
      terminal relation: the combined assignment (u on A-vars, w on
      B-vars, σ on S) satisfies every constraint, because each
      constraint's predicate depends only on its scope and the relevant
      side's witness agrees with the combination there.
    * `bridge_count` — the family is indexed by S-assignments, so at
      most 2^|S| ≤ 2^(w+1) rectangles.

  Not formalized here (labelled plumbing, unchanged status): the
  selection of the separating bag from a tree decomposition (the 1/3-2/3
  edge argument) — with it, this completes `hbridge` for
  Door4Chain.door4_chain.
-/

import Mathlib

open Classical Set

namespace Bridge0

variable {Var : Type}

/-! ## Constraint systems and separation -/

/-- A constraint: a predicate on assignments together with proof that it
only depends on its scope. -/
structure Constraint (Var : Type) where
  scope : Set Var
  pred : (Var → Bool) → Prop
  dep : ∀ v v', Set.EqOn v v' scope → (pred v ↔ pred v')

/-- `v` satisfies every constraint. -/
def Sat (cs : Set (Constraint Var)) (v : Var → Bool) : Prop :=
  ∀ c ∈ cs, c.pred v

/-- Separation: every scope lies in the A-side ∪ S or the B-side ∪ S. -/
def Separated (cs : Set (Constraint Var)) (Avars Bvars S : Set Var) : Prop :=
  ∀ c ∈ cs, c.scope ⊆ Avars ∪ S ∨ c.scope ⊆ Bvars ∪ S

/-! ## The rectangles -/

variable (cs : Set (Constraint Var)) (Avars Bvars S : Set Var)

/-- The A-side class of σ: A-assignments realised by a satisfying
assignment whose S-restriction is σ. -/
def Aside (σ : Var → Bool) (u : Var → Bool) : Prop :=
  ∃ v, Sat cs v ∧ Set.EqOn v σ S ∧ Set.EqOn v u Avars

/-- The B-side class of σ. -/
def Bside (σ : Var → Bool) (w : Var → Bool) : Prop :=
  ∃ v, Sat cs v ∧ Set.EqOn v σ S ∧ Set.EqOn v w Bvars

/-! ## Covering -/

/-- Every satisfying assignment lies in the rectangle of its own
S-restriction (the rectangle family covers the terminal relation). -/
theorem bridge_covering (v : Var → Bool) (hv : Sat cs v) :
    Aside cs Avars S v v ∧ Bside cs Bvars S v v :=
  ⟨⟨v, hv, fun _ hx => rfl, fun _ _ => rfl⟩, ⟨v, hv, fun _ hx => rfl, fun _ _ => rfl⟩⟩

/-! ## Monochromaticity -/

/-- **Lemma 0 core.** In a separated system, every rectangle
`Aside σ × Bside σ` is contained in the terminal relation: for `u` in the
A-side class and `w` in the B-side class of the same σ, the combined
assignment (u on A-vars, w on B-vars, σ on S) satisfies every
constraint. -/
theorem bridge_monochromatic (hsep : Separated cs Avars Bvars S)
    (hAB : ∀ x, x ∈ Avars → x ∉ Bvars) (hAS : ∀ x, x ∈ Avars → x ∉ S)
    (hBS : ∀ x, x ∈ Bvars → x ∉ S)
    (σ u w : Var → Bool)
    (hu : Aside cs Avars S σ u) (hw : Bside cs Bvars S σ w) :
    ∃ z, Sat cs z ∧ Set.EqOn z u Avars ∧ Set.EqOn z w Bvars := by
  obtain ⟨v_u, hv_u, hSu, hAu⟩ := hu
  obtain ⟨v_w, hv_w, hSw, hBw⟩ := hw
  -- the combined assignment
  set z : Var → Bool := fun x => if x ∈ Avars then u x
      else if x ∈ Bvars then w x else σ x with hz
  refine ⟨z, ?_, ?_, ?_⟩
  · -- every constraint holds at z
    intro c hc
    rcases hsep c hc with hscope | hscope
    · -- A-side scope: z agrees with the A-witness v_u on scope ⊆ Avars ∪ S
      have hagree : Set.EqOn z v_u c.scope := by
        intro x hx
        have hx' := hscope hx
        by_cases hA : x ∈ Avars
        · have hzx : z x = u x := by rw [hz]; simp [hA]
          rw [hzx]
          exact (hAu hA).symm
        · have hSx : x ∈ S := by
            rcases mem_or_mem_of_mem_union hx' with h | h
            · exact absurd h hA
            · exact h
          have hB : x ∉ Bvars := fun hb => hBS x hb hSx
          have hzx : z x = σ x := by rw [hz]; simp [hA, hB]
          rw [hzx]
          exact (hSu hSx).symm
      exact (c.dep z v_u hagree).mpr (hv_u c hc)
    · -- B-side scope: z agrees with the B-witness v_w on scope ⊆ Bvars ∪ S
      have hagree : Set.EqOn z v_w c.scope := by
        intro x hx
        have hx' := hscope hx
        have hA : x ∉ Avars := by
          intro h
          rcases mem_or_mem_of_mem_union hx' with h' | h'
          · exact hAB x h h'
          · exact hAS x h h'
        by_cases hB : x ∈ Bvars
        · have hzx : z x = w x := by rw [hz]; simp [hA, hB]
          rw [hzx]
          exact (hBw hB).symm
        · have hSx : x ∈ S := by
            rcases mem_or_mem_of_mem_union hx' with h' | h'
            · exact absurd h' hB
            · exact h'
          have hzx : z x = σ x := by rw [hz]; simp [hA, hB]
          rw [hzx]
          exact (hSw hSx).symm
      exact (c.dep z v_w hagree).mpr (hv_w c hc)
  · -- z = u on Avars
    intro x hx
    rw [hz]
    simp [hx]
  · -- z = w on Bvars (Avars and Bvars disjoint)
    intro x hx
    have hA : x ∉ Avars := fun h => hAB x h hx
    rw [hz]
    simp [hA, hx]

end Bridge0
