import Words

namespace WordEnergy
variable {α : Type*} {n : ℕ}

/-- Cleanliness forces each paired position to cross to the other word.
The two directions of the involution give inverse maps on the positions. -/
theorem pairedPermutation (opp : α → α) (hi : Function.Involutive opp)
    (w v : Word α n) (hw : clean opp w) (hv : clean opp v) (hp : paired opp w v) :
    ∃ σ : Equiv.Perm (Fin n), v = w ∘ σ := by
  obtain ⟨τ, ht, _, flip⟩ := hp
  have right (i : Fin n) : ∃ j, τ (.inr i) = .inl j := by
    cases e : τ (.inr i) with
    | inl j => exact ⟨j, rfl⟩
    | inr j =>
      have h := flip (.inr i)
      rw [e] at h
      exact (hv j i (hi.injective h)).elim
  have left (i : Fin n) : ∃ j, τ (.inl i) = .inr j := by
    cases e : τ (.inl i) with
    | inl j =>
      have h := flip (.inl i)
      rw [e] at h
      exact (hw j i h).elim
    | inr j => exact ⟨j, rfl⟩
  let f i := Classical.choose (right i)
  let g i := Classical.choose (left i)
  have hf (i) : τ (.inr i) = .inl (f i) := Classical.choose_spec (right i)
  have hg (i) : τ (.inl i) = .inr (g i) := Classical.choose_spec (left i)
  have gf (i) : g (f i) = i := by
    have h := ht (.inr i)
    rw [hf, hg] at h
    exact Sum.inr.inj h
  have fg (i) : f (g i) = i := by
    have h := ht (.inl i)
    rw [hg, hf] at h
    exact Sum.inl.inj h
  refine ⟨⟨f, g, gf, fg⟩, ?_⟩
  funext i
  have h := flip (.inr i)
  rw [hf] at h
  exact (hi (v i)).symm.trans h.symm

/-- Reordering the positions always supplies a matching, including when
a word repeats letters or contains both a letter and its opposite. -/
theorem permutationPaired (opp : α → α) (hi : Function.Involutive opp)
    (w : Word α n) (σ : Equiv.Perm (Fin n)) : paired opp w (w ∘ σ) := by
  let τ : Fin n ⊕ Fin n → Fin n ⊕ Fin n :=
    Sum.elim (fun i => .inr (σ.symm i)) (fun i => .inl (σ i))
  refine ⟨τ, ?_, ?_, ?_⟩
  · intro i
    cases i <;> simp [τ]
  · intro i
    cases i <;> simp [τ]
  · intro i
    cases i <;> simp [τ, signs, hi _]

end WordEnergy
#print axioms WordEnergy.pairedPermutation
#print axioms WordEnergy.permutationPaired
