import Parity
import OrderSize
import Preparation
import ChargesSplit
import PopulationLink

noncomputable section
namespace SetupCost
open WordEnergy WordEnergy.Family LiftMean LastCoordinate
open Population (Fees weight)

variable {F G : Type*} [Field F] [Fintype F] [DecidableEq F]
    {A B : F} [(primary A B).IsElliptic] {s : Finset F} {z : ℚ}
    (d : Family A B s z (Target A B))

/-- The order is the cardinality of the original group including infinity. -/
def groupSize (A B : F) : ℚ := Nat.card (primary A B).Point

theorem positiveOrder (A B : F) [(primary A B).IsElliptic] : 0 < groupSize A B := by
  rw [groupSize, order]
  positivity

theorem targetLimit : ∀ e ∈ d.es, e.S + 1 ≤ groupSize A B := by
  intro e he
  obtain ⟨u,_,rfl⟩ := List.mem_map.mp he
  change ((d.tab u).targets.card : ℚ) + 1 ≤ groupSize A B
  rw [groupSize, order]
  exact_mod_cast Nat.add_le_add_right (Finset.card_le_univ (d.tab u).targets) 1

variable (h₁ : hasse (primary A B)) (h₂ : hasse (secondary A B))
    (p : Rates (s.card : ℚ)) (hz : z = 0 ∨ z = 1)

include h₁ h₂ in
theorem positiveWeight : 0 < weight d.es := by
  have many : 0 < d.es.length := by
    rw [d.len]
    have far := d.large
    omega
  have L : (0 : ℚ) < d.es.length := by exact_mod_cast many
  have W := (FirstMoment.weightFloor d.wide d.zero.1 d.zero.2).1
  have b := (mul_pos L W).trans_le (d.mass h₁ h₂)
  unfold weight
  linarith

include h₁ h₂ hz in
theorem construct : ∃ a, Prepared p (groupSize A B) z d.es a := by
  refine prepare p _ z (positiveOrder A B) d.es (positiveWeight d h₁ h₂)
    d.cap (integral d hz) ?_
  intro e he
  linarith [targetLimit d e he]

/-- Compute the mean directly on raw occurrences. In particular the
setup denominator includes the rejected occurrences. -/
def rawSetup {h : ℚ} (es : List (IntervalEnergy.Model h)) (z : ℚ) (u : Fees) :=
  u.once + u.test * capacityWeight es z / weight es

def rawOnline {h : ℚ} (es : List (IntervalEnergy.Model h)) (r : ℚ) (p : Rates h) (u : Fees) :=
  (es.map (bill p r u)).sum / weight es

theorem phases {h r z : ℚ} {p : Rates h} {es : List (IntervalEnergy.Model h)}
    {a : Flow.Setup} (data : Prepared p r z es a) (pos : 0 < weight es) (u : Fees) :
    coldSetup a u = rawSetup es z u ∧ online a u = rawOnline es r p u ∧
    u.once + u.event.reserve a .setup = rawSetup es z u + rawOnline es r p u := by
  have s : coldSetup a u = rawSetup es z u := by
    have ha := a.accept.pos
    have hw : 0 < capacityWeight es z := by
      have hh := data.accept
      by_contra! neg
      exact pos.not_ge (hh ▸ mul_nonpos_of_nonneg_of_nonpos ha.le neg)
    rw [coldSetup, rawSetup, ← data.accept]
    field_simp
  have o : online a u = rawOnline es r p u := by
    have b := split a u
    rw [Flow.Price.reserve, data.online] at b
    simp only [coldSetup, Fees.event] at b
    unfold rawOnline
    linarith
  exact ⟨s,o,by rw [split, s, o]⟩

variable [AddCommGroup G] (f : Labels s → LastCoordinate.Prefix F)
    (g : F → s × F → G)
    (geo : ∀ i a, (sample d i a).Nonempty → Nonempty (Splitting d i a (f i) (g a)))
    (gap : s.card^7 ≤ Fintype.card F - 1)
    (top : Fintype.card F < (s.card+1)^7)

include hz h₁ h₂ geo gap top in
theorem population :
    ∃ a, Prepared p (groupSize A B) z d.es a ∧
      Population.Population a s.card (groupSize A B) z (14*4^7*(s.card : ℚ)^7) d.es := by
  obtain ⟨a,prep⟩ := construct d h₁ h₂ p hz
  have large : 32 ≤ s.card := by exact_mod_cast d.wide
  have cap : groupSize A B ≤ 256*(s.card : ℚ)^7 := by
    unfold groupSize
    exact_mod_cast orderCap A B s.card large top
  exact ⟨a, prep, LastCoordinate.population d f g geo h₁ h₂ gap a _
    (positiveOrder A B) cap prep.accept prep.matched.support⟩

end SetupCost
#print axioms SetupCost.targetLimit
#print axioms SetupCost.construct
#print axioms SetupCost.phases
#print axioms SetupCost.population
