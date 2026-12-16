import LocalFactors

namespace SplitOrder
open InvariantForm LiftMean IntervalTarget WeierstrassCurve.Affine

variable {K : Type} [Field K] [DecidableEq K] {U V : K}

private theorem oppositePoints (Q T : (primary U V).Point) (hq : Q ≠ 0) (ht : T ≠ 0)
    (hx : (xy Q).1 = (xy T).1) (hy : (xy Q).2 = -(xy T).2) : Q + T = 0 := by
  rcases Q with _ | ⟨x, y, h⟩
  · exact (hq rfl).elim
  rcases T with _ | ⟨z, w, g⟩
  · exact (ht rfl).elim
  apply Point.add_of_Y_eq hx
  simpa [primary, negY, xy] using hy

/-- The point at infinity is excluded before testing coordinates. Above the
last abscissa, one of the two signed affine points cancels the prefix. -/
theorem cancellation (P : Slot → Bool → (primary U V).Point) (x y : K)
    (nz : ∀ b, P finalSlot b ≠ 0)
    (coords : ∀ b, xy (P finalSlot b) = (x, if b then y else -y))
    (Q : (primary U V).Point) :
    (Q ≠ 0 ∧ (xy Q).1 = x) ↔ ∃ b, Q + P finalSlot b = 0 := by
  constructor
  · rintro ⟨hq, hx⟩
    have eq := onCurve Q hq
    have ref := onCurve (P finalSlot true) (nz true)
    rw [hx] at eq
    rw [coords] at ref
    have sq : (xy Q).2 ^ 2 = y^2 := eq.trans ref.symm
    rcases sq_eq_sq_iff_eq_or_eq_neg.mp sq with pos | neg
    · refine ⟨false, oppositePoints Q _ hq (nz false) ?_ ?_⟩
      · rw [coords, hx]
      · simp [coords, pos]
    · refine ⟨true, oppositePoints Q _ hq (nz true) ?_ ?_⟩
      · rw [coords, hx]
      · simp [coords, neg]
  · rintro ⟨b, cancel⟩
    rw [eq_neg_of_add_eq_zero_left cancel]
    exact ⟨neg_ne_zero.mpr (nz b), by rw [negX, coords]⟩

end SplitOrder

#print axioms SplitOrder.cancellation
