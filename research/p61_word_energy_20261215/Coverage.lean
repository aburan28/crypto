import Words

namespace WordEnergy

/-- Collisions are ordered pairs. A fiber of size m contributes m², including
its diagonal. The covering set may include outputs with empty fibers. -/
theorem coverage {α β : Type*} {n : ℕ} [DecidableEq β]
    (W : Finset (Word α n)) (out : Word α n → β) (S : Finset β)
    (covers : ∀ w ∈ W, out w ∈ S) :
    W.card^2 ≤ S.card * (collisions W out).card := by
  let fiber := fun b => W.filter fun w => out w = b
  have words : W.card = ∑ b ∈ S, (fiber b).card :=
    Finset.card_eq_sum_card_fiberwise (fun w hw => covers w hw)
  have pairs : (collisions W out).card = ∑ b ∈ S, (fiber b).card ^ 2 := by
    have maps : (↑(collisions W out) : Set (Word α n × Word α n)).MapsTo (fun z => out z.1) S :=
      fun z hz => covers z.1 (Finset.mem_product.mp (Finset.mem_filter.mp hz).1).1
    rw [Finset.card_eq_sum_card_fiberwise maps]
    refine Finset.sum_congr rfl fun b _ => ?_
    have eq : ((collisions W out).filter fun z => out z.1 = b) = fiber b ×ˢ fiber b := by
      ext ⟨u,v⟩
      simp only [fiber, collisions, Finset.mem_filter, Finset.mem_product]
      constructor
      · rintro ⟨⟨⟨hu, hv⟩, h⟩, hb⟩
        exact ⟨⟨hu, hb⟩, hv, h.symm.trans hb⟩
      · rintro ⟨⟨hu, hb⟩, hv, hb'⟩
        exact ⟨⟨⟨hu, hv⟩, hb.trans hb'.symm⟩, hb⟩
    rw [eq, Finset.card_product, sq]
  rw [words, pairs]
  simpa using Finset.sum_mul_sq_le_sq_mul_sq S (fun _ => (1 : ℕ)) (fun b => (fiber b).card)

end WordEnergy

#print axioms WordEnergy.coverage
