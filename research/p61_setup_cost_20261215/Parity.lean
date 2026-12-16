import Assemble

namespace SetupCost
open Finset WordEnergy

/-- In any numbering of the elements, a fixed-point-free involution
interchanges the earlier and later members of its pairs. -/
theorem evenCard {α : Type*} [Fintype α] (f : α → α) (inv : Function.Involutive f)
    (free : ∀ x, f x ≠ x) : Even (Fintype.card α) := by
  let idx := Fintype.equivFin α
  let early (x : α) := idx x < idx (f x)
  have pair : (univ.filter early).card = (univ.filter fun x => ¬early x).card := by
    refine card_equiv (⟨f, f, inv, inv⟩ : α ≃ α) (fun x => ?_)
    change x ∈ univ.filter early ↔ f x ∈ univ.filter fun y => ¬early y
    simp only [mem_filter, mem_univ, true_and, early, inv x, not_lt]
    exact ⟨le_of_lt, fun h => lt_of_le_of_ne h (fun e => free x (idx.injective e.symm))⟩
  refine ⟨(univ.filter early).card, ?_⟩
  have total := card_filter_add_card_filter_not (s := univ) early
  rw [← pair, card_univ] at total
  exact total.symm

/-- Opposite letters pair the two signs. A binary zero-label indicator
therefore makes the row count a natural number in every model. -/
theorem integral {F β : Type*} [Field F] [Fintype F] [DecidableEq F] [DecidableEq β]
    {A B : F} {s : Finset F} {z : ℚ} (d : WordEnergy.Family A B s z β)
    (hz : z = 0 ∨ z = 1) (e : IntervalEnergy.Model (s.card : ℚ)) (he : e ∈ d.es) :
    ∃ n : ℕ, (n : ℚ) = e.n := by
  rw [(d.fit e he).2.1, IntervalClip.n]
  obtain ⟨u, _, rfl⟩ := List.mem_map.mp he
  obtain ⟨m, hm⟩ := evenCard opposite oppositeInv (d.free u)
  change ∃ n : ℕ, (n : ℚ) = (Fintype.card (Letter A B s u) : ℚ) / 2 + z + 1
  rw [hm, Nat.cast_add]
  rcases hz with h | h
  · refine ⟨m+1, ?_⟩
    rw [h, Nat.cast_add, Nat.cast_one]
    ring
  · refine ⟨m+1+1, ?_⟩
    rw [h, Nat.cast_add, Nat.cast_add, Nat.cast_one]
    ring

end SetupCost
#print axioms SetupCost.evenCard
#print axioms SetupCost.integral
