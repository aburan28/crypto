import Slots

noncomputable section
namespace LastCoordinate
open WordEnergy WordEnergy.Family LiftMean Polynomial

variable {F β G : Type*} [Field F] [Fintype F] [DecidableEq F] [DecidableEq β]
    [AddCommGroup G] {A B : F} {s : Finset F} {z : ℚ} (d : Family A B s z β)
    (f : Labels s → Prefix F) (g : F → s × F → G)
    (geometry : ∀ i a, (sample d i a).Nonempty → Nonempty (Splitting d i a (f i) (g a)))

include g geometry in
theorem projectedBound (i : Labels s) :
    d.projected i ≤ 2 * (57344 - (f i).k (i.2 (Fin.last 6) : F)) ∧
    d.projected i ≤ 114688 := by
  apply fourteen (f i) (i.2 (Fin.last 6) : F) ((d.selected i).image project) Prod.fst
  intro a ha
  obtain ⟨e,he,rfl⟩ := Finset.mem_image.mp ha
  obtain ⟨c⟩ := geometry i e.1 ⟨e, Finset.mem_filter.mpr ⟨he,rfl⟩⟩
  exact ⟨chart d i _ _ _ c⟩

include g geometry in
theorem population [(primary A B).IsElliptic]
    (h₁ : hasse (primary A B)) (h₂ : hasse (secondary A B))
    (gap : s.card^7 ≤ Fintype.card F - 1)
    (a : Flow.Setup) (r : ℚ) (hr : 0 < r) (ord : r ≤ 256*(s.card : ℚ)^7)
    (accept : a.accept.val * ((d.es.length : ℚ)*IntervalClip.W s.card z) =
      Population.weight d.es)
    (support : Population.Correspond s.card r (Population.weight d.es) d.es a.models) :
    Population.Population a s.card r z (14*4^7*(s.card : ℚ)^7) d.es :=
  d.fromBound h₁ h₂ gap (fun i => (projectedBound d f g geometry i).2)
    a r hr ord accept support

end LastCoordinate

#print axioms LastCoordinate.projectedBound
#print axioms LastCoordinate.population
