import Transfer

noncomputable section
namespace CommonCurve
open WordEnergy WordEnergy.Family LiftMean LastCoordinate IntervalTarget SetupCost Polynomial

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B)

/-- The first thirteen relative signs together with the orientation of
the first determine the entire event at a fixed parameter. -/
theorem tagInj (i : Labels (interval p h)) (a : ZMod p) (e : Event (interval p h))
    (he : e ∈ sample c.family i a) :
    Set.InjOn (tag head13 (head13 e)) (sample c.family i a : Set (Event (interval p h))) :=
  tag_injOn _ _ _ (sameSquares c.family i a e he)
    (head_inj _ i a (normalized A B a) (faithful c.family i a) (fixed c.family i a)
      (LastCoordinate.labels c.family i a) (commonSums c i a))

/-- No prefix polynomial, local expansion or Hasse estimate is needed
for a single label tuple at one parameter. -/
theorem fiberCap (i : Labels (interval p h)) (a : ZMod p) :
    (sample c.family i a).card ≤ 8192 := by
  by_cases empty : sample c.family i a = ∅
  · simp [empty]
  obtain ⟨e,he⟩ := Finset.nonempty_iff_ne_empty.mpr empty
  have b := Finset.card_le_card_of_injOn (tag head13 (head13 e))
    (t := Finset.univ) (fun _ _ => Finset.mem_univ _) (tagInj c i a e he)
  simpa only [Finset.card_univ, Fintype.card_prod, Fintype.card_fin, Fintype.card_bool] using b

/-- Reveals the remaining loss if one only bounds individual fibers. -/
theorem supportCap (i : Labels (interval p h)) :
    c.family.projected i ≤ 8192 * (((c.family.selected i).image project).image Prod.fst).card := by
  let T := (c.family.selected i).image project
  calc
    T.card = ∑ a ∈ T.image Prod.fst, (sample c.family i a).card :=
      Finset.card_eq_sum_card_image Prod.fst T
    _ ≤ ∑ _a ∈ T.image Prod.fst, 8192 := Finset.sum_le_sum fun a _ => fiberCap c i a
    _ = _ := by rw [Finset.sum_const, smul_eq_mul, mul_comm]

/-- Only the local polynomial data remain to be supplied at a nonempty
sample. Neither the equality of sums nor faithfulness is a field. -/
structure Factors (i : Labels (interval p h)) (a : ZMod p)
    (f : LastCoordinate.Prefix (ZMod p)) where
  reference : Event (interval p h)
  present : reference ∈ sample c.family i a
  u : Fin 4096 → (ZMod p)[X]
  v : Fin 4096 → (ZMod p)[X]
  expansion : expansionAt 4096 a (shift (i.2 (Fin.last 6) : ZMod p) f.entries) u v
  permanent : Finset (Fin 4096)
  count : permanent.card = f.k (i.2 (Fin.last 6) : ZMod p)
  zero : ∀ j ∈ permanent, u j = 0
  hits : ∀ e ∈ sample c.family i a, (u (tag head13 (head13 reference) e).1).eval a = 0
  fresh : ∀ e ∈ sample c.family i a, (tag head13 (head13 reference) e).1 ∉ permanent

def assemble (i : Labels (interval p h)) (a : ZMod p) (f : LastCoordinate.Prefix (ZMod p))
    (b : Factors c i a f) : Splitting c.family i a f (normalized A B a) where
  reference := b.reference
  present := b.present
  faithful := faithful c.family i a
  sums := commonSums c i a
  u := b.u
  v := b.v
  expansion := b.expansion
  permanent := b.permanent
  count := b.count
  zero := b.zero
  hits := b.hits
  fresh := b.fresh

variable (f : Labels (interval p h) → LastCoordinate.Prefix (ZMod p))
    (locals : ∀ i a, (sample c.family i a).Nonempty → Nonempty (Factors c i a (f i)))

include locals in
theorem geometry : ∀ i a, (sample c.family i a).Nonempty →
    Nonempty (Splitting c.family i a (f i) (normalized A B a)) := by
  intro i a ha
  obtain ⟨b⟩ := locals i a ha
  exact ⟨assemble c i a (f i) b⟩

include locals in
theorem bound (i : Labels (interval p h)) :
    c.family.projected i ≤ 2 * (57344 - (f i).k (i.2 (Fin.last 6) : ZMod p)) ∧
    c.family.projected i ≤ 114688 :=
  projectedBound c.family f (normalized A B) (geometry c f locals) i

include locals in
theorem population (h₁ : hasse (primary A B)) (h₂ : hasse (secondary A B))
    (r : Rates ((interval p h).card : ℚ)) :
    ∃ a, Prepared r (groupSize A B) (zeroLabel B) c.family.es a ∧
      Population.Population a (interval p h).card (groupSize A B) (zeroLabel B)
        (14*4^7*((interval p h).card : ℚ)^7) c.family.es :=
  SetupCost.population c.family h₁ h₂ r (binary B)
    f (normalized A B) (geometry c f locals)
    (by rw [intervalCard c.lo, ZMod.card]; exact c.lo)
    (by rw [intervalCard c.lo, ZMod.card]; exact c.hi)

end CommonCurve
#print axioms CommonCurve.tagInj
#print axioms CommonCurve.fiberCap
#print axioms CommonCurve.supportCap
#print axioms CommonCurve.assemble
#print axioms CommonCurve.geometry
#print axioms CommonCurve.bound
#print axioms CommonCurve.population
