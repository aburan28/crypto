import Pairing

noncomputable section
namespace WordEnergy
variable {α β : Type*} {n : ℕ} [DecidableEq β]

/-- A paired pair of clean words is specified by its first word and a permutation.
Multiple permutations giving the same second word cause no extra charge. -/
theorem split (opp : α → α) (hi : Function.Involutive opp)
    (W : Finset (Word α n)) (out : Word α n → β) (hc : ∀ w ∈ W, clean opp w) :
    (collisions W out).card ≤ n.factorial * W.card + (residual opp W out).card := by
  classical
  let P := fun z : Word α n × Word α n => paired opp z.1 z.2
  let Ω := W ×ˢ (Finset.univ : Finset (Equiv.Perm (Fin n)))
  let emit := fun z : Word α n × Equiv.Perm (Fin n) => (z.1, z.1 ∘ z.2)
  have sub : (collisions W out).filter P ⊆ Ω.image emit := by
    rintro ⟨w,v⟩ hz
    obtain ⟨h, hp⟩ := Finset.mem_filter.mp hz
    obtain ⟨hw,hv⟩ := Finset.mem_product.mp (Finset.mem_filter.mp h).1
    obtain ⟨σ, rfl⟩ := pairedPermutation opp hi w v (hc w hw) (hc v hv) hp
    exact Finset.mem_image.mpr ⟨(w,σ), Finset.mem_product.mpr ⟨hw,Finset.mem_univ _⟩,rfl⟩
  have cap := (Finset.card_le_card sub).trans Finset.card_image_le
  simp only [Ω, Finset.card_product, Finset.card_univ, Fintype.card_perm,
    Fintype.card_fin, mul_comm W.card] at cap
  calc
    _ = ((collisions W out).filter P).card + (residual opp W out).card :=
      (Finset.card_filter_add_card_filter_not (s := collisions W out) P).symm
    _ ≤ _ := Nat.add_le_add_right cap _

theorem energy [Fintype α] (opp : α → α) (hi : Function.Involutive opp)
    (W : Finset (Word α 7)) (out : Word α 7 → β) (hc : ∀ w ∈ W, clean opp w) :
    (collisions W out).card ≤ 5040 * (Fintype.card α)^7 + (residual opp W out).card := by
  have h := Finset.card_le_univ W
  rw [Fintype.card_fun, Fintype.card_fin] at h
  exact (split opp hi W out hc).trans (Nat.add_le_add_right (Nat.mul_le_mul_left 5040 h) _)

end WordEnergy

#print axioms WordEnergy.split
#print axioms WordEnergy.energy
