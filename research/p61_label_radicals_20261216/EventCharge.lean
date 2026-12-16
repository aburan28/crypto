import Balance

noncomputable section
namespace LabelRadicals
open WordEnergy WordEnergy.Family LiftMean IntervalTarget LastCoordinate CommonCurve

variable {p h : ℕ} [Fact p.Prime]

/-- The left word followed by the negatives of the right word. -/
def entries (e : Event (interval p h)) := signs flipY e.2.1 e.2.2

def loc (e : Event (interval p h)) (j : Fin 7 ⊕ Fin 7) := (entries e j).1

variable {A B : ZMod p} [(primary A B).IsElliptic] (c : Inputs h A B)
    (i : Labels (interval p h)) (a : ZMod p) (e : Event (interval p h))
    (he : e ∈ sample c.family i a)

include he

theorem ordinateSq (j : Fin 7 ⊕ Fin 7) :
    (entries e j).2^2 = cubic A B (a * (loc e j : ZMod p)) := by
  obtain ⟨left, right⟩ := LastCoordinate.labels c.family i a e he
  obtain ⟨sqL, sqR⟩ := squares c.family i a e he
  cases j with
  | inl k =>
    change (e.2.1 k).2^2 = cubic A B (a * ((e.2.1 k).1 : ZMod p))
    rw [congrFun left k, sqL]
  | inr k =>
    change (-(e.2.2 k).2)^2 = cubic A B (a * ((e.2.2 k).1 : ZMod p))
    rw [neg_sq, congrFun right k, sqR]

/-- Choose an actual ordinate for each represented label and zero elsewhere.
Every signed position is a choice of sign for that label's ordinate. -/
theorem orient :
    ∃ r : (interval p h) → ZMod p, ∃ b : Fin 7 ⊕ Fin 7 → Bool,
      ∀ j, (entries e j).2 = if b j then r (loc e j) else -r (loc e j) := by
  classical
  let r (t : interval p h) := if ht : ∃ j, loc e j = t then
    (entries e (Classical.choose ht)).2 else 0
  refine ⟨r, fun j => decide ((entries e j).2 = r (loc e j)), ?_⟩
  intro j
  have used : ∃ k, loc e k = loc e j := ⟨j, rfl⟩
  have eq : (entries e j).2^2 = r (loc e j)^2 := by
    dsimp only [r]
    rw [dite_eq_left used, ordinateSq c i a e he, ordinateSq c i a e he,
      Classical.choose_spec used]
  by_cases pos : (entries e j).2 = r (loc e j)
  · simp [pos]
  · simpa [pos] using (sq_eq_sq_iff_eq_or_eq_neg.mp eq).resolve_left pos

/-- For any orientation, vanishing of all signed counts would yield a
pairing of the projected residual collision, which the sample excludes. -/
theorem unbalanced (r : (interval p h) → ZMod p) (b : Fin 7 ⊕ Fin 7 → Bool)
    (orientation : ∀ j, (entries e j).2 = if b j then r (loc e j) else -r (loc e j)) :
    ∃ t, net (loc e) b t ≠ 0 := by
  by_contra! balanced
  obtain ⟨τ, inv, free, spec⟩ := matchSigns (loc e) b balanced
  apply noMatching c i a e he
  refine ⟨τ, inv, free, fun j => Prod.ext (spec j).1 ?_⟩
  change (entries e (τ j)).2 = -(entries e j).2
  rw [orientation, orientation, (spec j).1, (spec j).2]
  cases b j <;> simp

end LabelRadicals
#print axioms LabelRadicals.ordinateSq
#print axioms LabelRadicals.orient
#print axioms LabelRadicals.unbalanced
