import Mean
import Words

namespace WordEnergy

variable {F : Type*} [Field F]

/-- A label together with one of its actual square roots. -/
abbrev Letter (A B : F) (s : Finset F) (u : F) :=
  Σ t : s, {y : F // y^2 = (t:F)^3 + u^4*A*(t:F) + u^6*B}

variable {A B : F} {s : Finset F} {u : F}

def opposite : Letter A B s u → Letter A B s u :=
  fun x => ⟨x.1, ⟨-x.2.1, (neg_sq x.2.1).trans x.2.2⟩⟩

theorem oppositeInv :
    Function.Involutive (opposite (A := A) (B := B) (s := s) (u := u)) := by
  rintro ⟨t, y, h⟩
  simp [opposite]

theorem oppositeFree (odd : ringChar F ≠ 2)
    (hnz : ∀ t ∈ s, t^3 + u^4*A*t + u^6*B ≠ 0)
    (x : Letter A B s u) : opposite x ≠ x := by
  intro e
  have h : -x.2.1 = x.2.1 := congrArg (fun z : Letter A B s u => z.2.1) e
  have zero := (Ring.eq_self_iff_eq_zero_of_char_ne_two odd).mp h
  apply hnz x.1 x.1.2
  rw [← x.2.2, zero, zero_pow (by decide : (2 : ℕ) ≠ 0)]

variable [Fintype F] [DecidableEq F]

theorem letterCount (A B : F) (s : Finset F) (u : F) :
    (Fintype.card (Letter A B s u) : ℤ) = LiftMean.volume A B s u := by
  rw [Fintype.card_sigma, Nat.cast_sum, LiftMean.volume,
    ← Finset.sum_attach s (fun t => LiftMean.lifts A B t u)]
  apply Finset.sum_congr rfl
  intro t _
  rw [LiftMean.lifts, Set.toFinset_card]
  rfl

private theorem rootCap (z : F) : Fintype.card {y : F // y^2 = z} ≤ 2 := by
  let r := {y : F | y^2 = z}.toFinset
  suffices r.card ≤ 2 by
    unfold r at this
    rw [Set.toFinset_card] at this
    exact this
  rcases r.eq_empty_or_nonempty with he | ⟨x, hx⟩
  · simp [he]
  refine le_trans (Finset.card_le_card (show r ⊆ {x, -x} from ?_)) Finset.card_le_two
  intro y hy
  simp only [r, Set.mem_toFinset, Set.mem_ofPred_eq] at hx hy
  exact Finset.mem_insert.mpr ((sq_eq_sq_iff_eq_or_eq_neg.mp (hy.trans hx.symm)).imp_right
    Finset.mem_singleton.mpr)

/-- At most two letters per label, including at the zero root. -/
theorem letterCap (A B : F) (s : Finset F) (u : F) :
    Fintype.card (Letter A B s u) ≤ 2*s.card := by
  rw [Fintype.card_sigma]
  refine le_trans (Finset.sum_le_sum (fun t _ => rootCap _)) ?_
  simp [Nat.mul_comm]

end WordEnergy
#print axioms WordEnergy.letterCount
#print axioms WordEnergy.letterCap
#print axioms WordEnergy.oppositeInv
#print axioms WordEnergy.oppositeFree
