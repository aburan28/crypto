import Words

namespace WordEnergy

/-- On each fiber the key distinguishes events, and only two keys are possible.
If the two keys coincide, the same upper bound still applies. -/
theorem twice {U V K : Type*} [DecidableEq V] [DecidableEq K]
    (s : Finset U) (project : U → V) (key : U → K) (neg : K → K)
    (two : ∀ x ∈ s, ∀ y ∈ s, project y = project x → key y = key x ∨ key y = neg (key x))
    (inj : ∀ x ∈ s, ∀ y ∈ s, project y = project x → key y = key x → y = x) :
    s.card ≤ 2 * (s.image project).card := by
  rw [Finset.card_eq_sum_card_image project s]
  calc
    _ ≤ ∑ _ ∈ s.image project, 2 := by
      refine Finset.sum_le_sum fun v hv => ?_
      obtain ⟨x, hx, rfl⟩ := Finset.mem_image.mp hv
      let fiber := s.filter fun y => project y = project x
      have unique : Set.InjOn key (↑fiber : Set U) := by
        intro y hy z hz eq
        obtain ⟨ys, py⟩ := Finset.mem_filter.mp hy
        obtain ⟨zs, pz⟩ := Finset.mem_filter.mp hz
        exact inj z zs y ys (py.trans pz.symm) eq
      have cover : fiber.image key ⊆ {key x, neg (key x)} := by
        intro k hk
        obtain ⟨y, hy, rfl⟩ := Finset.mem_image.mp hk
        obtain ⟨ys, py⟩ := Finset.mem_filter.mp hy
        rw [Finset.mem_insert, Finset.mem_singleton]
        exact two x hx y ys py
      rw [← Finset.card_image_of_injOn unique]
      exact (Finset.card_le_card cover).trans Finset.card_le_two
    _ = _ := by rw [Finset.sum_const, nsmul_eq_mul, Nat.cast_id, Nat.mul_comm]

end WordEnergy
#print axioms WordEnergy.twice
