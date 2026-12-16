import LocalFactors

namespace SplitOrder
open InvariantForm LastCoordinate

/-- For each index choose a comparison word, then orient the slots relative
to the given reference so that the first thirteen comparisons read that word. -/
theorem represented (b0 : Slot → Bool) (k : Fin 4096) :
    ∃ b : Slot → Bool, (code (compareBits b0 b)).1 = k := by
  have bij : Function.Bijective code := by
    refine (Fintype.bijective_iff_injective_and_card code).mpr ⟨code_injective, ?_⟩
    rw [Fintype.card_fun, Fintype.card_prod, Fintype.card_fin, Fintype.card_fin,
      Fintype.card_bool]
    decide
  obtain ⟨bits, encoded⟩ := bij.2 (k, false)
  let padded : Slot → Bool := Sum.elim (fun j => bits (Fin.castAdd 6 j))
    (Fin.snoc (fun j : Fin 6 => bits (Fin.natAdd 7 j)) false)
  let b : Slot → Bool := fun j => if padded j then b0 j else !(b0 j)
  have orient : ∀ j, decide (b j = b0 j) = padded j := by
    intro j
    unfold b
    cases padded j <;> cases b0 j <;> decide
  have read : compareBits b0 b = bits := by
    funext i
    refine Fin.addCases (m := 7) (n := 6) ?_ ?_ i
    · intro j
      rw [compareBits, Fin.append_left, orient]
      rfl
    · intro j
      rw [compareBits, Fin.append_right, orient]
      simp only [padded, Sum.elim_inr, Fin.snoc_castSucc]
  exact ⟨b, by rw [read, encoded]⟩

/-- Changing only the last sign preserves the prefix index. -/
theorem sameIndex (b0 b b' : Slot → Bool) (same : ∀ j, j ≠ finalSlot → b' j = b j) :
    (code (compareBits b0 b')).1 = (code (compareBits b0 b)).1 := by
  apply congrArg (fun w => (code w).1)
  funext i
  refine Fin.addCases (m := 7) (n := 6) ?_ ?_ i
  · intro j
    simp only [compareBits, Fin.append_left, same (.inl j) (by simp [finalSlot])]
  · intro j
    simp only [compareBits, Fin.append_right, same (.inr j.castSucc)
      (fun e => Fin.castSucc_ne_last j (Sum.inr.inj e))]

end SplitOrder
#print axioms SplitOrder.represented
#print axioms SplitOrder.sameIndex
