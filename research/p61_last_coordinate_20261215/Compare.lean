import Projection

noncomputable section
namespace LastCoordinate
open WordEnergy.Family
variable {F β : Type*} [Field F] [Fintype F] [DecidableEq F] [DecidableEq β]
  {A B : F} {s : Finset F} {z : ℚ} (d : WordEnergy.Family A B s z β)

/-- Projected signed events for a single label tuple and parameter. -/
def sample (i : Labels s) (a : F) :=
  ((d.selected i).image project).filter fun e => e.1 = a

theorem fixed (i : Labels s) (a : F) : ∀ e ∈ sample d i a, e.1 = a :=
  fun _ he => (Finset.mem_filter.mp he).2

theorem labels (i : Labels s) (a : F) : ∀ e ∈ sample d i a,
    (fun k => (e.2.1 k).1) = i.1 ∧ (fun k => (e.2.2 k).1) = i.2 := by
  intro e he
  obtain ⟨⟨u,p⟩, hp, rfl⟩ := Finset.mem_image.mp (Finset.mem_filter.mp he).1
  have eq : labelsOf u p = i := (Finset.mem_filter.mp (Finset.mem_sigma.mp hp).2).2
  exact ⟨congrArg Prod.fst eq, congrArg Prod.snd eq⟩

/-- Each normalized ordinate squares to the cubic evaluated at its own
label multiplied by the common parameter. -/
theorem squares (i : Labels s) (a : F) : ∀ e ∈ sample d i a,
    (∀ k, (e.2.1 k).2^2 = LiftMean.cubic A B (a * (i.1 k : F))) ∧
    (∀ k, (e.2.2 k).2^2 = LiftMean.cubic A B (a * (i.2 k : F))) := by
  intro e he
  obtain ⟨⟨u,p⟩, hp, rfl⟩ := Finset.mem_image.mp (Finset.mem_filter.mp he).1
  have hu : u ≠ 0 := (Finset.mem_erase.mp (Finset.mem_sigma.mp hp).1).1
  have hi : labelsOf u p = i := (Finset.mem_filter.mp (Finset.mem_sigma.mp hp).2).2
  have ha : (u^2)⁻¹ = a := fixed d i a _ he
  subst i a
  exact ⟨fun k => onCurve u hu (p.1 k), fun k => onCurve u hu (p.2 k)⟩

end LastCoordinate
#print axioms LastCoordinate.fixed
#print axioms LastCoordinate.labels
#print axioms LastCoordinate.squares
