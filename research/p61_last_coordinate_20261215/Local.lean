import Order
import Mathlib.Data.Fintype.Prod
import Mathlib.Algebra.Polynomial.Degree.TrailingDegree

noncomputable section
namespace LastCoordinate
open Polynomial
variable {F E : Type*} [Field F] [DecidableEq F]

/-- A local splitting modulo (X - a)^d. Here X is the parameter, and
P is an outer polynomial in the displacement of the last coordinate.
The origin of the linear factors is left to the geometric application. -/
structure Chart (d : ℕ) (P : Polynomial (F[X])) (a : F) (events : Finset E) where
  u : Fin d → F[X]
  v : Fin d → F[X]
  splitAt : ∀ j, (X - C a)^d ∣ P.coeff j - (∏ i, line (u i) (v i)).coeff j
  fixed : Finset (Fin d)
  count : fixed.card = P.natTrailingDegree
  stays : ∀ i ∈ fixed, u i = 0
  tag : E → Fin d × Bool
  hits : ∀ e ∈ events, (u (tag e).1).eval a = 0
  fresh : ∀ e ∈ events, (tag e).1 ∉ fixed
  unique : Set.InjOn tag (events : Set E)

namespace Chart
variable {d : ℕ} {P : Polynomial (F[X])} {a : F} {events : Finset E}
    (c : Chart d P a events)

def vanishing : Finset (Fin d) := Finset.univ.filter fun i => (c.u i).eval a = 0

theorem fixedSubset : c.fixed ⊆ c.vanishing := by
  intro i hi
  simp [vanishing, c.stays i hi]

theorem pairs : events.card ≤ 2 * (c.vanishing.card - P.natTrailingDegree) := by
  let T : Finset (Fin d × Bool) := (c.vanishing \ c.fixed) ×ˢ Finset.univ
  have m : Set.MapsTo c.tag (events : Set E) (T : Set (Fin d × Bool)) := by
    intro e he
    exact Finset.mem_product.mpr ⟨Finset.mem_sdiff.mpr
      ⟨Finset.mem_filter.mpr ⟨Finset.mem_univ _, c.hits e he⟩, c.fresh e he⟩, Finset.mem_univ _⟩
  have b := Finset.card_le_card_of_injOn c.tag m c.unique
  unfold T at b
  rw [Finset.card_product, Finset.card_sdiff_of_subset c.fixedSubset, c.count,
      Finset.card_univ, Fintype.card_bool, mul_comm] at b
  exact b

/-- Congruence through degree d-1 suffices, even for a fully coalesced fiber. -/
theorem multiplicity (hp : P ≠ 0) :
    c.vanishing.card - P.natTrailingDegree ≤
      (P.coeff P.natTrailingDegree).rootMultiplicity a := by
  have h : c.vanishing.card ≤ d := by
    simpa using (Finset.card_le_univ c.vanishing)
  rw [le_rootMultiplicity_iff (coeff_natTrailingDegree_ne_zero.mpr hp)]
  have g := dvd_trans (pow_dvd_pow (X - C a)
    ((Nat.sub_le c.vanishing.card P.natTrailingDegree).trans h)) (c.splitAt P.natTrailingDegree)
  have m := order Finset.univ c.u c.v a P.natTrailingDegree
  simpa only [sub_add_cancel] using dvd_add g m

end Chart
end LastCoordinate

#print axioms LastCoordinate.Chart.pairs
#print axioms LastCoordinate.Chart.multiplicity
