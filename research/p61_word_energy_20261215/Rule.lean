import Growth

namespace WordEnergy
open Finset
variable {α : Type*} [Fintype α] [DecidableEq α]

/-- Exclude every opposite already encountered. At the second position
also exclude the first letter itself. Later use the supplied block. -/
def rule (opp : α → α) (block : ∀ k, Word α k → Finset α) (k : ℕ) (w : Word α k) :
    Finset α :=
  univ.image (opp ∘ w) ∪ (if k ≤ 1 then univ.image w else block k w)

/-- Repeated letters and overlapping exclusions can only shrink the union. -/
theorem count (opp : α → α) (block : ∀ k, Word α k → Finset α)
    (h : ∀ k w, (block k w).card ≤ 2) :
    J (Fintype.card α) ≤ (language (rule opp block) 7).card := by
  apply seven
  intro k _ w _
  have cap (f : Word α k) : (univ.image f).card ≤ k := by
    exact card_image_le.trans (by rw [card_univ, Fintype.card_fin])
  unfold rule
  refine (card_union_le _ _).trans ?_
  by_cases short : k ≤ 1
  · rw [ite_eq_left short]
    refine (Nat.add_le_add (cap _) (cap _)).trans ?_
    unfold budget
    split_ifs <;> omega
  · rw [ite_eq_right short]
    refine (Nat.add_le_add (cap _) (h k w)).trans ?_
    unfold budget
    split_ifs <;> omega

/-- The opposite exclusions alone guarantee cleanliness for any block. -/
theorem freeWords (opp : α → α) (block : ∀ k, Word α k → Finset α)
    (hi : Function.Involutive opp) (free : ∀ a, opp a ≠ a) :
    ∀ w ∈ language (rule opp block) 7, clean opp w := by
  apply language_clean _ _ hi free
  intro k _ w _ i
  exact mem_union.mpr (Or.inl (mem_image.mpr ⟨i, mem_univ _, rfl⟩))

end WordEnergy
#print axioms WordEnergy.count
#print axioms WordEnergy.freeWords
