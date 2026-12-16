import ScaleTotals
import FiberBound

noncomputable section
namespace IntervalDensity
open LiftMean IntervalTarget WordEnergy

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p}

/-- Each affine target of the original model contributes either zero or
one at a fixed scale. The value at zero is unused. -/
def support (h : ℕ) (A B u : ZMod p) : ℕ :=
  if hu : u ≠ 0 then (hits h A B u hu).card else 0

theorem supportEq (h : ℕ) (A B u : ZMod p) (hu : u ≠ 0) :
    support h A B u =
      (Finset.univ.filter fun t : SetupCost.Target A B =>
        0 < ECDLP109.count 7 (query h u hu t).input).card := by
  rw [support, dite_eq_left hu, hits]

/-- A target that is positive at two scales contributes twice. -/
def total (h : ℕ) (A B : ZMod p) := ∑ u ∈ nz (ZMod p), support h A B u

variable [(primary A B).IsElliptic] (c : Inputs h A B)

/-- Scales whose support contains at least one d-th of the whole group.
The numerator omits infinity. The denominator includes it. -/
def many (h : ℕ) (A B : ZMod p) (d : ℕ) :=
  (nz (ZMod p)).filter fun u => Nat.card (primary A B).Point ≤ d * support h A B u

theorem scaleSize (p : ℕ) [Fact p.Prime] : (nz (ZMod p)).card = p-1 := by
  rw [nz, Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ, ZMod.card]

include c in
theorem pointwise (k : ℕ) (hk : 5040 ≤ 2*k) (u : ZMod p) (hu : u ∈ nz (ZMod p)) :
    (2*k-5040)*J (letters h A B u) ≤ k^2 * support h A B u + c.family.remaining u := by
  have nzU := (Finset.mem_erase.mp hu).1
  rw [support, dite_eq_left nzU, ← c.targetSet nzU]
  exact fiberBound (c.family.tab u) oppositeInv (c.family.free u) k hk

theorem sumResidual :
    ∑ u ∈ nz (ZMod p), c.family.remaining u = c.family.counts.sum := by
  rw [Family.counts, Finset.sum_map_toList]

omit [(primary A B).IsElliptic] in
include c in
theorem upper (u : ZMod p) : letters h A B u ≤ 2*h := by
  have le := letterCap A B (interval p h) u
  rw [intervalCard c.lo] at le
  exact le

end IntervalDensity
#print axioms IntervalDensity.supportEq
#print axioms IntervalDensity.scaleSize
#print axioms IntervalDensity.pointwise
#print axioms IntervalDensity.sumResidual
#print axioms IntervalDensity.upper
