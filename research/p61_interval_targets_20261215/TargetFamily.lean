import TargetTable
import RangeLabels
import Families

noncomputable section
namespace IntervalTarget
open LiftMean SetupCost WordEnergy
variable {p h : ℕ} [Fact p.Prime] {A B u : ZMod p}

/-- One affine point is used only for default values off the support. -/
structure Inputs (h : ℕ) (A B : ZMod p) where
  seed : Target A B
  lo : h^7 ≤ p-1
  hi : p < (h+1)^7
  wide : 32 ≤ h
  nzB : B ≠ 0
  noRoot : ∀ x, cubic A B x ≠ 0

open scoped Classical in
def zeroLabel (B : ZMod p) : ℚ := if ∃ y : ZMod p, y^2 = B then 1 else 0

theorem binary (B : ZMod p) : zeroLabel B = 0 ∨ zeroLabel B = 1 := by
  unfold zeroLabel
  split <;> simp

theorem fixedZero (B : ZMod p) (hu : u ≠ 0) :
    zeroLabel (u^6*B) = zeroLabel B := by
  have e : (∃ y : ZMod p, y^2 = u^6*B) ↔ ∃ y : ZMod p, y^2 = B := by
    constructor
    · rintro ⟨y,hy⟩
      exact ⟨y/u^3,by rw [div_pow,hy]; field_simp⟩
    · rintro ⟨y,hy⟩
      exact ⟨u^3*y,by rw [mul_pow,hy];ring⟩
  simp only [zeroLabel,e]

namespace Inputs
variable (c : Inputs h A B)

include c in
theorem large : 32^7 ≤ p := (Nat.pow_le_pow_left c.wide 7).trans (c.lo.trans (Nat.sub_le ..))

include c in
theorem labels (t : ZMod p) (ht : t ∈ interval p h) :
    t ≠ 0 ∧ t.val < (interval p h).card + 1 := by
  obtain ⟨x,y⟩ := (intervalMem c.lo t).mp ht
  refine ⟨?_,by rwa [intervalCard c.lo]⟩
  intro z
  simp [z] at x

variable [(primary A B).IsElliptic]

/-- The zero scale is never sampled. Its singleton-valued table only
fills the total data field required by WordEnergy.Family. -/
def tables (u : ZMod p) : Table (Letter A B (interval p h) u) (Target A B) opposite :=
  if hu : u ≠ 0 then
    haveI := scaledElliptic A B u hu
    table (fun t ht => (c.labels t ht).2) (by rw [intervalCard c.lo]; exact c.lo)
      (by rw [intervalCard c.lo]; exact c.hi) hu c.seed
  else
    { block := fun _ _ => ∅
      small := by simp
      out := fun _ => c.seed
      targets := {c.seed}
      covers := by simp }

def family : Family A B (interval p h) (zeroLabel B) (Target A B) where
  odd := by rw [ZMod.ringChar_zmod_n]; have := c.large; omega
  nzB := c.nzB
  labels := fun t ht => (c.labels t ht).1
  noRoot := c.noRoot
  wide := by rw [intervalCard c.lo]; exact_mod_cast c.wide
  large := by rw [ZMod.card]; exact_mod_cast c.large
  zero := by rcases binary B with z|z <;> rw [z] <;> norm_num
  tab := c.tables

theorem targetSet (hu : u ≠ 0) :
    (c.family.tab u).targets = hits h A B u hu := by
  change (c.tables u).targets = _
  rw [tables,dite_eq_left hu]
  change hits (interval p h).card A B u hu = _
  rw [intervalCard c.lo]

theorem targetCount (hu : u ≠ 0) : (c.family.model u).S =
    ((Finset.univ.filter fun t : Target A B =>
      0 < ECDLP109.count 7 (query h u hu t).input).card : ℚ) := by
  change ((c.family.tab u).targets.card : ℚ) = _
  rw [c.targetSet hu]
  rfl

theorem targetSum (hu : u ≠ 0) (w : Word (Letter A B (interval p h) u) 7)
    (hw : w ∈ (c.family.tab u).words) :
    letI := scaledElliptic A B u hu
    total w ≠ 0 ∧ (scale A B u hu ((c.family.tab u).out w)).val = xy (total w) := by
  have := scaledElliptic A B u hu
  change w ∈ (c.tables u).words at hw
  change total w ≠ 0 ∧ (scale A B u hu ((c.tables u).out w)).val = xy (total w)
  rw [tables,dite_eq_left hu] at hw ⊢
  exact actual hu c.seed w hw

end Inputs
end IntervalTarget
#print axioms IntervalTarget.fixedZero
#print axioms IntervalTarget.Inputs.targetSet
#print axioms IntervalTarget.Inputs.targetCount
#print axioms IntervalTarget.Inputs.targetSum
