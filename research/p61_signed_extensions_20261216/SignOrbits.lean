import MatchRoots

namespace SignedExtension
open LastCoordinate InvariantForm FixedResultant SplitOrder

private theorem reversal (b0 b : Slot → Bool) :
    (code (compareBits b0 (fun j => !(b j)))).1 = (code (compareBits b0 b)).1 := by
  have bit (u v : Bool) : decide ((!u) = v) = !(decide (u = v)) := by
    cases u <;> cases v <;> decide
  have flipped : compareBits b0 (fun j => !(b j)) = fun k => !(compareBits b0 b k) := by
    funext k
    refine Fin.addCases (m := 7) (n := 6) ?_ ?_ k
    · intro j
      simp only [compareBits, Fin.append_left, bit]
    · intro j
      simp only [compareBits, Fin.append_right, bit]
  rw [flipped, code_neg]

/-- Fix the first sign and enumerate every choice on the twelve further
positions. The resulting order differs from the relative sign indexing
by a permutation, independent of the final sign. -/
theorem reindex (b0 : Slot → Bool) (r : Fin 4096 → Slot → Bool)
    (anchor : ∀ i, r i (.inl 0) = true)
    (cover : ∀ b : Slot → Bool, ∃ i, ∀ j ∈ further, r i j = b j) :
    ∃ e : Fin 4096 ≃ Fin 4096, ∀ b : Slot → Bool, ∃ flip : Bool, ∀ j, j ≠ finalSlot →
      r (e (code (compareBits b0 b)).1) j = if flip then !(b j) else b j := by
  let f := fun i => (code (compareBits b0 (r i))).1
  have align (b : Slot → Bool) :
      ∃ i, f i = (code (compareBits b0 b)).1 ∧ ∃ flip : Bool, ∀ j, j ≠ finalSlot →
        r i j = if flip then !(b j) else b j := by
    let flip := !(b (.inl 0))
    let v := fun j => if flip then !(b j) else b j
    obtain ⟨i, hi⟩ := cover v
    have same (j : Slot) (hj : j ≠ finalSlot) : r i j = v j := by
      by_cases ha : j = .inl 0
      · subst j
        rw [anchor]
        unfold v flip
        cases b (.inl 0) <;> rfl
      · exact hi j (by simp [further, ha, hj])
    refine ⟨i, (sameIndex b0 v (r i) same).trans ?_, flip, same⟩
    unfold v
    cases flip
    · rfl
    · exact reversal b0 b
  have onto : Function.Surjective f := by
    intro k
    obtain ⟨b, rfl⟩ := represented b0 k
    obtain ⟨i, hi, _⟩ := align b
    exact ⟨i, hi⟩
  let g := Equiv.ofBijective f ((Fintype.bijective_iff_surjective_and_card f).mpr ⟨onto, rfl⟩)
  refine ⟨g.symm, ?_⟩
  intro b
  obtain ⟨i, hi, h⟩ := align b
  change g i = _ at hi
  rw [← hi, g.symm_apply_apply]
  exact h

end SignedExtension

#print axioms SignedExtension.reindex
