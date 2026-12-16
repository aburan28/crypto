import Mean
import PointTrace
import Population

noncomputable section
namespace LiftMean
variable {F : Type*} [Field F] [Fintype F] [DecidableEq F]

/-- The external estimate is expressed only in terms of the actual point count. -/
def hasse (W : WeierstrassCurve.Affine F) : Prop :=
  ((Fintype.card F : ℤ) + 1 - Nat.card W.Point)^2 ≤ 4 * (Fintype.card F : ℤ)

variable (odd : ringChar F ≠ 2) (A B : F) [(primary A B).IsElliptic] (hB : B ≠ 0)
  (s : Finset F) (hnz : ∀ t ∈ s, t ≠ 0)
  (hq : 32^7 ≤ (Fintype.card F : ℤ))
  (h₁ : hasse (primary A B)) (h₂ : hasse (secondary A B))
  (models : F → IntervalEnergy.Model (s.card : ℚ))
  (aligned : ∀ u ∈ nz F, (models u).f = (volume A B s u : ℚ))

include odd hB hnz hq h₁ h₂ aligned in
/-- The mean field of Population.Population for the full list, including repeats. -/
theorem modelMean :
    let es := (nz F).toList.map models
    119 * (s.card : ℚ) * es.length ≤ 120 * (es.map IntervalEnergy.Model.f).sum := by
  have m := total odd A B hB s hnz hq
    (by rw [primaryTrace A B odd]; exact h₁)
    (by rw [secondaryTrace A B odd hB]; exact h₂)
  have m' : 119 * (s.card : ℚ) * (nz F).card ≤
      120 * ∑ u ∈ nz F, (volume A B s u : ℚ) := by
    exact_mod_cast m
  simp only [List.length_map, Finset.length_toList, List.map_map, Finset.sum_map_toList]
  rw [Finset.sum_congr (s₁ := nz F) (s₂ := nz F) rfl
    (show ∀ u ∈ nz F, (IntervalEnergy.Model.f ∘ models) u =
      (volume A B s u : ℚ) from aligned)]
  exact m'

include odd hB hnz hq h₁ h₂ aligned in
theorem modelWeight (z : ℚ) (hz : 0 ≤ z) (hz' : z ≤ 1) (hh : 32 ≤ (s.card : ℚ))
    (fits : ∀ e ∈ (nz F).toList.map models, FirstMoment.Fits z e) :
    let es := (nz F).toList.map models
    (es.length : ℚ) * IntervalClip.W s.card z ≤ 12 * (es.map IntervalEnergy.Model.w).sum :=
  FirstMoment.acceptance _ hh hz (FirstMoment.weightFloor hh hz hz').1.le fits
    (modelMean odd A B hB s hnz hq h₁ h₂ models aligned)

end LiftMean

#print axioms LiftMean.labelSum
#print axioms LiftMean.total
#print axioms LiftMean.modelMean
#print axioms LiftMean.modelWeight
