import TargetFamily

noncomputable section
namespace IntervalTarget
open WordEnergy LiftMean SetupCost

theorem xyInj {F : Type} [Field F] {A B : F}
    {P Q : (primary A B).Point} (pp : P ≠ 0) (qq : Q ≠ 0)
    (e : xy P = xy Q) : P = Q := by
  cases P with
  | zero => exact (pp rfl).elim
  | some x y _ =>
    cases Q with
    | zero => exact (qq rfl).elim
    | some v w _ =>
      obtain ⟨rfl,rfl⟩ := Prod.mk.inj e
      rfl

namespace Inputs
variable {p h : ℕ} [Fact p.Prime] {A B u : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B)

theorem outputIff (hu : u ≠ 0)
    {w v : Word (Letter A B (interval p h) u) 7}
    (hw : w ∈ (c.family.tab u).words) (hv : v ∈ (c.family.tab u).words) :
    letI := scaledElliptic A B u hu
    (c.family.tab u).out w = (c.family.tab u).out v ↔ total w = total v := by
  have := scaledElliptic A B u hu
  obtain ⟨pw,ew⟩ := c.targetSum hu w hw
  obtain ⟨pv,ev⟩ := c.targetSum hu v hv
  constructor
  · intro he
    apply xyInj pw pv
    rw [← ew,← ev,he]
  · intro he
    apply (scale A B u hu).injective
    apply Subtype.ext
    rw [ew,ev,he]

/-- The full collision set agrees, including repeated outputs and diagonal pairs. -/
theorem collisionSet (hu : u ≠ 0) :
    letI := scaledElliptic A B u hu
    letI := Classical.decEq (primary (u^4*A) (u^6*B)).Point
    let t := c.family.tab u
    collisions t.words t.out = collisions t.words total := by
  have := scaledElliptic A B u hu
  dsimp only
  unfold collisions
  ext z
  simp only [Finset.mem_filter,Finset.mem_product]
  exact and_congr_right fun hz => c.outputIff hu hz.1 hz.2

theorem residualSet (hu : u ≠ 0) :
    letI := scaledElliptic A B u hu
    letI := Classical.decEq (primary (u^4*A) (u^6*B)).Point
    let t := c.family.tab u
    residual opposite t.words t.out = residual opposite t.words total := by
  dsimp only
  unfold residual
  rw [c.collisionSet hu]

end Inputs
end IntervalTarget
#print axioms IntervalTarget.xyInj
#print axioms IntervalTarget.Inputs.outputIff
#print axioms IntervalTarget.Inputs.collisionSet
#print axioms IntervalTarget.Inputs.residualSet
