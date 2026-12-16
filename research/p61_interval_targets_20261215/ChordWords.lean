import Rule
import Mathlib.Data.List.OfFn

namespace IntervalTarget
open WordEnergy
variable {α G X : Type} [Fintype α] [DecidableEq α] [AddCommGroup G] [DecidableEq X]
    (f : α → G) (x : G → X)

def block (n : ℕ) (w : Word α n) : Finset α :=
  Finset.univ.filter fun a => x (f a) = x (List.ofFn (f ∘ w)).sum

variable (opp : α → α)
    (same : ∀ a b, x (f a) = x (f b) → a = b ∨ a = opp b)

include same in
theorem block_card (n : ℕ) (w : Word α n) : (block f x n w).card ≤ 2 := by
  by_cases empty : block f x n w = ∅
  · simp [empty]
  obtain ⟨b, hb⟩ := Finset.nonempty_iff_ne_empty.mpr empty
  have sub : block f x n w ⊆ {b, opp b} := by
    intro a ha
    have eq := (Finset.mem_filter.mp ha).2.trans (Finset.mem_filter.mp hb).2.symm
    simpa only [Finset.mem_insert, Finset.mem_singleton] using same a b eq
  exact (Finset.card_le_card sub).trans (by
    simpa only [Finset.card_singleton] using Finset.card_insert_le b {opp b})

include same in
/-- For the second letter the two explicit exclusions already cover its
entire forbidden coordinate. Later the rule uses the block directly. -/
private theorem distinct (n : ℕ) (w : Word α n) (a : α)
    (allowed : a ∉ rule opp (block f x) n w) (pos : 0 < n) :
    x (List.ofFn (f ∘ w)).sum ≠ x (f a) := by
  intro h
  apply allowed
  rw [rule, Finset.mem_union]
  by_cases short : n ≤ 1
  · obtain rfl : n = 1 := by omega
    rw [ite_eq_left short]
    have eq : x (f a) = x (f (w 0)) := by
      simpa [List.ofFn_succ] using h.symm
    rcases same a (w 0) eq with rfl | rfl
    · exact Or.inr (Finset.mem_image.mpr ⟨0, Finset.mem_univ _, rfl⟩)
    · exact Or.inl (Finset.mem_image.mpr ⟨0, Finset.mem_univ _, rfl⟩)
  · rw [ite_eq_right short]
    exact Or.inr (Finset.mem_filter.mpr ⟨Finset.mem_univ _, h.symm⟩)

variable (leaf : ∀ a, f a ≠ 0) (neg : ∀ P, x (-P) = x P)

include same leaf neg in
private theorem prefixes (n : ℕ) (w : Word α n)
    (hw : w ∈ language (rule opp (block f x)) n) :
    (∀ k : Fin n, 0 < k.val → let S := ((List.ofFn (f ∘ w)).take k.val).sum
      S ≠ 0 ∧ x S ≠ x ((f ∘ w) k)) ∧
    (0 < n → (List.ofFn (f ∘ w)).sum ≠ 0) := by
  induction n with
  | zero => exact ⟨fun k => Fin.elim0 k, fun h => False.elim ((Nat.lt_irrefl _) h)⟩
  | succ n ih =>
    rw [language] at hw
    obtain ⟨⟨v,a⟩, hp, rfl⟩ := Finset.mem_map.mp hw
    obtain ⟨hv, ha⟩ := Finset.mem_sigma.mp hp
    obtain ⟨prior, nonzero⟩ := ih v hv
    have diff := distinct f x opp same n v a (Finset.mem_sdiff.mp ha).2
    let P := f ∘ Fin.snoc (α := fun _ => α) v a
    have append : List.ofFn P = List.ofFn (f ∘ v) ++ [f a] := by
      rw [List.ofFn_succ', List.concat_eq_append]
      simp only [P, Function.comp_apply, Fin.snoc_last, Fin.snoc_castSucc]
      rfl
    constructor
    · change ∀ k : Fin (n+1), 0 < k.val → let S := ((List.ofFn P).take k.val).sum
        S ≠ 0 ∧ x S ≠ x (P k)
      intro k pos
      rw [append, List.take_append_of_le_length (by rw [List.length_ofFn]; exact Nat.le_of_lt_succ k.isLt)]
      cases k using Fin.lastCases with
      | last =>
        simp only [Fin.val_last, P, Function.comp_apply, Fin.snoc_last,
          List.take_of_length_le (le_of_eq List.length_ofFn)]
        exact ⟨nonzero pos, diff pos⟩
      | cast j =>
        simp only [P, Function.comp_apply, Fin.snoc_castSucc, Fin.val_castSucc]
        exact prior j pos
    · intro _
      change (List.ofFn P).sum ≠ 0
      rw [append, List.sum_append, List.sum_singleton]
      by_cases pos : 0 < n
      · intro hz
        apply diff pos
        rw [eq_neg_of_add_eq_zero_left hz, neg]
      · obtain rfl : n = 0 := by omega
        simpa using leaf a

include same leaf neg in
theorem chordWords (w : Word α 7) (hw : w ∈ language (rule opp (block f x)) 7) :
    let P := f ∘ w
    (∀ k : Fin 7, 0 < k.val → let S := ((List.ofFn P).take k.val).sum
      S ≠ 0 ∧ x S ≠ x (P k)) ∧ (List.ofFn P).sum ≠ 0 := by
  obtain ⟨h, e⟩ := prefixes f x opp same leaf neg 7 w hw
  exact ⟨h, e (by decide)⟩

end IntervalTarget

#print axioms IntervalTarget.block_card
#print axioms IntervalTarget.chordWords
