import ClassifySigns

noncomputable section
namespace InvariantForm
open WordEnergy.Family IntervalTarget LiftMean LabelRadicals LastCoordinate Polynomial

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B)

/-- The permanent set is determined by the labels and reference signs.
Only the remaining polynomial conditions are requested for these choices. -/
structure LocalFactors (i : Labels (interval p h)) (a : ZMod p)
    (f : LastCoordinate.Prefix (ZMod p)) where
  reference : Event (interval p h)
  present : reference ∈ sample c.family i a
  r : (interval p h) → ZMod p
  b : Slot → Bool
  orientation : ∀ j, (entries reference j).2 =
    if b j then r (loc reference j) else -r (loc reference j)
  u : Fin 4096 → (ZMod p)[X]
  v : Fin 4096 → (ZMod p)[X]
  expansion : expansionAt 4096 a (shift (i.2 (Fin.last 6) : ZMod p) f.entries) u v
  count : (balancedClasses (loc reference) b).card = f.k (i.2 (Fin.last 6) : ZMod p)
  zero : ∀ j ∈ balancedClasses (loc reference) b, u j = 0
  hits : ∀ e ∈ sample c.family i a, (u (tag head13 (head13 reference) e).1).eval a = 0

def toFactors (i : Labels (interval p h)) (a : ZMod p) (f : LastCoordinate.Prefix (ZMod p))
    (z : LocalFactors c i a f) : CommonCurve.Factors c i a f where
  reference := z.reference
  present := z.present
  u := z.u
  v := z.v
  expansion := z.expansion
  permanent := balancedClasses (loc z.reference) z.b
  count := z.count
  zero := z.zero
  hits := z.hits
  fresh := avoidsBalanced c i a z.reference z.present z.r z.b z.orientation

variable (f : Labels (interval p h) → LastCoordinate.Prefix (ZMod p))
    (data : ∀ i a, (sample c.family i a).Nonempty → Nonempty (LocalFactors c i a (f i)))

include data in
theorem factors : ∀ i a, (sample c.family i a).Nonempty →
    Nonempty (CommonCurve.Factors c i a (f i)) := by
  intro i a ha
  obtain ⟨z⟩ := data i a ha
  exact ⟨toFactors c i a (f i) z⟩

include data in
theorem bound (i : Labels (interval p h)) :
    c.family.projected i ≤ 2 * (57344 - (f i).k (i.2 (Fin.last 6) : ZMod p)) ∧
    c.family.projected i ≤ 114688 :=
  CommonCurve.bound c f (factors c f data) i

end InvariantForm
#print axioms InvariantForm.toFactors
#print axioms InvariantForm.factors
#print axioms InvariantForm.bound
