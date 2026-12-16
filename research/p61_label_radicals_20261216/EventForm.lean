import EventCharge
import GenericSum
import Mathlib.FieldTheory.IsAlgClosed.AlgebraicClosure
import Mathlib.RingTheory.Localization.FractionRing

noncomputable section
namespace LabelRadicals
open Polynomial WordEnergy WordEnergy.Family LiftMean IntervalTarget LastCoordinate

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p}

/-- The generic variable is transcendental over the prime field. -/
abbrev Generic (p : ℕ) [Fact p.Prime] :=
  AlgebraicClosure (FractionRing (ZMod p)[X])

theorem faithfulBase (p : ℕ) [Fact p.Prime] :
    Function.Injective (algebraMap (ZMod p)[X] (Generic p)) := by
  let L := FractionRing (ZMod p)[X]
  intro x y eq
  rw [IsScalarTower.algebraMap_apply (ZMod p)[X] L (Generic p),
    IsScalarTower.algebraMap_apply (ZMod p)[X] L (Generic p)] at eq
  exact IsFractionRing.injective (ZMod p)[X] L ((algebraMap L (Generic p)).injective eq)

/-- There is a simultaneous choice of radicals over the generic variable.
No specialization of this algebraic closure is assumed. -/
theorem roots (h : ℕ) (A B : ZMod p) :
    ∃ y : (interval p h) → Generic p,
      ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] (Generic p) (rad A B t.val) := by
  have chooseRoots {K : Type} [Field K] [IsAlgClosed K] (v : (interval p h) → K) :
      ∃ f : (interval p h) → K, ∀ t, f t ^ 2 = v t := by
    apply Classical.axiomOfChoice (β := fun _ => K) (r := fun t z => z ^ 2 = v t)
    intro t
    exact IsAlgClosed.exists_pow_nat_eq (v t) (by decide : 0 < 2)
  exact chooseRoots (fun t => algebraMap (ZMod p)[X] (Generic p) (rad A B t.val))

variable [(primary A B).IsElliptic] (c : Inputs h A B)
    (i : Labels (interval p h)) (a : ZMod p) (e : Event (interval p h))
    (he : e ∈ sample c.family i a)

include he in
/-- For any orientation consistent with the actual event and any choice
of generic square roots, the signed coefficient cannot vanish. -/
theorem nonzero {K : Type} [Field K] [Algebra (ZMod p)[X] K]
    (y : (interval p h) → K) (inj : Function.Injective (algebraMap (ZMod p)[X] K))
    (square : ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] K (rad A B t.val))
    (r : (interval p h) → ZMod p) (b : Fin 7 ⊕ Fin 7 → Bool)
    (orientation : ∀ j, (entries e j).2 = if b j then r (loc e j) else -r (loc e j)) :
    form y (net (loc e) b) ≠ 0 := by
  obtain ⟨t, ht⟩ := unbalanced c i a e he r b orientation
  have bound (j : interval p h) : |net (loc e) b j| ≤ 14 := by
    have m := netSmall (loc e) b j
    rw [Fintype.card_sum, Fintype.card_fin] at m
    omega
  intro zero
  exact ht (smallCounts c y inj square _ bound zero t)

include he in
/-- Both kinds of choices are realized for every occupied event. -/
theorem witness :
    ∃ (r : (interval p h) → ZMod p) (b : Fin 7 ⊕ Fin 7 → Bool) (y : (interval p h) → Generic p),
      (∀ j, (entries e j).2 = if b j then r (loc e j) else -r (loc e j)) ∧
      (∀ t, y t ^ 2 = algebraMap (ZMod p)[X] (Generic p) (rad A B t.val)) ∧
      form y (net (loc e) b) ≠ 0 := by
  obtain ⟨r, b, signs⟩ := orient c i a e he
  obtain ⟨y, sq⟩ := roots h A B
  exact ⟨r, b, y, signs, sq, nonzero c i a e he y (faithfulBase p) sq r b signs⟩

end LabelRadicals
#print axioms LabelRadicals.faithfulBase
#print axioms LabelRadicals.roots
#print axioms LabelRadicals.nonzero
#print axioms LabelRadicals.witness
