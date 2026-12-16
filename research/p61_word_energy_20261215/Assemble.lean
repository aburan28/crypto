import Residual
import Model
import Lifts
import MeanPopulation

noncomputable section
namespace WordEnergy
open LiftMean
variable {F β : Type*} [Field F] [Fintype F] [DecidableEq F] [DecidableEq β]

structure Family (A B : F) (s : Finset F) (z : ℚ) (β : Type*) where
  odd : ringChar F ≠ 2
  nzB : B ≠ 0
  labels : ∀ t ∈ s, t ≠ 0
  noRoot : ∀ x : F, cubic A B x ≠ 0
  wide : 32 ≤ (s.card : ℚ)
  large : 32^7 ≤ (Fintype.card F : ℤ)
  zero : 0 ≤ z ∧ z ≤ 1
  tab : ∀ u : F, Table (Letter A B s u) β opposite

namespace Family
variable {A B : F} {s : Finset F} {z : ℚ} (d : Family A B s z β)

omit [DecidableEq β] in
include d in
theorem free (u : F) (x : Letter A B s u) : opposite x ≠ x := by
  apply oppositeFree d.odd _ x
  intro t ht
  by_cases zero : u = 0
  · simpa [zero] using pow_ne_zero 3 (d.labels t ht)
  have e : t^3 + u^4*A*t + u^6*B = (u^3)^2 * cubic A B (t / u^2) := by
    unfold cubic
    field_simp
  rw [e]
  exact mul_ne_zero (pow_ne_zero _ (pow_ne_zero _ zero)) (d.noRoot _)

def model (u : F) := (d.tab u).record oppositeInv (d.free u) d.wide d.zero.1
def es := (nz F).toList.map d.model

theorem aligned (u : F) : (d.model u).f = (volume A B s u : ℚ) := by
  change (Fintype.card (Letter A B s u) : ℚ) = _
  exact_mod_cast letterCount A B s u

theorem fit : ∀ e ∈ d.es, FirstMoment.Fits z e := by
  intro e he
  obtain ⟨u,_,rfl⟩ := List.mem_map.mp he
  apply Table.fits
  exact_mod_cast letterCap A B s u

theorem cap : ∀ e ∈ d.es, e.w ≤ IntervalClip.W s.card z := by
  intro e he
  obtain ⟨u,_,rfl⟩ := List.mem_map.mp he
  apply Table.cap

theorem len : d.es.length = Fintype.card F - 1 := by
  simp only [es, List.length_map, Finset.length_toList, nz,
    Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ]

def remaining (u : F) : ℕ :=
  (residual opposite (d.tab u).words (d.tab u).out).card

def counts := (nz F).toList.map d.remaining

theorem bind : d.es.map IntervalEnergy.Model.R = d.counts.map (fun n : ℕ => (n : ℚ)) := by
  rw [es, counts, List.map_map, List.map_map]
  rfl

variable [(primary A B).IsElliptic] (h₁ : hasse (primary A B)) (h₂ : hasse (secondary A B))

include h₁ h₂ in
theorem mean : 119*(s.card : ℚ)*d.es.length ≤ 120*(d.es.map IntervalEnergy.Model.f).sum :=
  modelMean d.odd A B d.nzB s d.labels d.large h₁ h₂ d.model fun u _ => d.aligned u

include h₁ h₂ in
theorem mass : (d.es.length : ℚ)*IntervalClip.W s.card z ≤
    12*(d.es.map IntervalEnergy.Model.w).sum :=
  modelWeight d.odd A B d.nzB s d.labels d.large h₁ h₂ d.model
    (fun u _ => d.aligned u) z d.zero.1 d.zero.2 d.wide d.fit

end Family
end WordEnergy

#print axioms WordEnergy.Family.mass
