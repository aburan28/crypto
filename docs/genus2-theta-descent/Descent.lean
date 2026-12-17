import Std

namespace ThetaDescent

/-- The fixed points of the exchange action on the two axes.
    The two pointed sets may differ, as they do for conjugate equations. -/
theorem fixedAxes {X Y : Type} (o : X) (p : Y) (f : X → Y) (g : Y → X)
    (hf : f o = p) (hg : g p = o) (x : X) (y : Y) :
    ((g y, f x) = (x, y) ∧ (x = o ∨ y = p)) ↔ (x, y) = (o, p) := by
  simp only [Prod.mk.injEq]
  constructor
  · rintro ⟨⟨hx, hy⟩, h | h⟩
    · exact ⟨h, hy.symm.trans (by rw [h, hf])⟩
    · exact ⟨hx.symm.trans (by rw [h, hg]), h⟩
  · rintro ⟨rfl, rfl⟩
    exact ⟨⟨hg, hf⟩, Or.inl rfl⟩

theorem squareResidue (s : Int) : s*s % 4 = 0 ∨ s*s % 4 = 1 := by
  rw [Int.mul_emod]
  have h : s % 4 = 0 ∨ s % 4 = 1 ∨ s % 4 = 2 ∨ s % 4 = 3 := by omega
  rcases h with h | h | h | h <;> rw [h] <;> decide

/-- At least one of the two ordinary candidate traces avoids every base trace. -/
theorem traceChoice (q : Int) :
    ∃ t : Int, (t = -1 ∨ t = 1) ∧ ∀ s : Int, s*s ≠ 2*q + t := by
  by_cases h : ∃ s : Int, s*s = 2*q - 1
  · obtain ⟨s, hs⟩ := h
    refine ⟨1, Or.inr rfl, ?_⟩
    intro r hr
    have hr4 := squareResidue r
    have := squareResidue s
    omega
  · refine ⟨-1, Or.inl rfl, ?_⟩
    intro s hs
    exact h ⟨s, by omega⟩

end ThetaDescent
