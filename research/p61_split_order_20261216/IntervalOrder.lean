import GenericOrder
import SeriesPoints
import SamplePoints
import ResidueOrder

noncomputable section
namespace SplitOrder
open Polynomial LastCoordinate InvariantForm LiftMean IntervalTarget LabelRadicals WordEnergy.Family

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B) (i : Labels (interval p h))

set_option maxRecDepth 8192 in
/-- Use the same field identity three times. No comparison of individual
line factors between the three fields is needed. -/
theorem multiplicity (D : Polynomial (ZMod p)[X]) (law : Law A B (labelsAt i) D)
    (ne : D.coeff D.natTrailingDegree ≠ 0)
    (a : ZMod p) (e : Event (interval p h)) (he : e ∈ sample c.family i a) :
    (sample c.family i a).card ≤ 2 * (D.coeff D.natTrailingDegree).rootMultiplicity a := by
  classical
  rw [← locAt c i a e he] at law
  obtain ⟨r,b0,orientation⟩ := LabelRadicals.orient c i a e he
  let w := fun j => r (loc e j)
  obtain ⟨sq,simple,P,nz,coords,good⟩ := samplePoints c i a e he r b0 orientation
  obtain ⟨z⟩ := law (ZMod p) (evalRingHom a) A B (eval_C) (eval_C) b0 w P nz coords
  have count := specialCount c i a e he r b0 orientation P good
  rw [← genericOrder c (loc e) b0 D law,
    ← fieldOrder z (w finalSlot) (nz finalSlot) (coords finalSlot)] at count
  let L := FractionRing (PowerSeries (ZMod p))
  let φ := (algebraMap (PowerSeries (ZMod p)) L).comp (around a)
  obtain ⟨s,Q,aff,xyQ⟩ := seriesPoints a (loc e) w sq simple
  obtain ⟨localProduct⟩ := law L φ _ _ rfl rfl b0 s Q aff xyQ
  exact count.trans (Nat.mul_le_mul_left _ (rootJump a D z.ne localProduct.scalar
    localProduct.u localProduct.v localProduct.prod D.natTrailingDegree ne))

/-- The only additional hypothesis on the bounded prefix form is its
geometric product formula over fields. -/
theorem bound (f : LastCoordinate.Prefix (ZMod p))
    (law : Law A B (labelsAt i) (shift (i.2 (Fin.last 6) : ZMod p) f.entries)) :
    c.family.projected i ≤ 2 * (57344 - f.k (i.2 (Fin.last 6) : ZMod p)) ∧
    c.family.projected i ≤ 114688 := by
  let t : ZMod p := i.2 (Fin.last 6)
  suffices z : c.family.projected i ≤ 2 * (57344 - f.k t) from ⟨z, z.trans (by omega)⟩
  refine le_trans (sumRoots ((c.family.selected i).image project) Prod.fst
    (f.first t) (f.nonzero t) ?_) (Nat.mul_le_mul_left _ (f.degree t))
  intro a ha
  obtain ⟨e,he,rfl⟩ := Finset.mem_image.mp ha
  exact multiplicity c i _ law (f.nonzero t) e.1 e (Finset.mem_filter.mpr ⟨he,rfl⟩)

end SplitOrder
#print axioms SplitOrder.multiplicity
#print axioms SplitOrder.bound
