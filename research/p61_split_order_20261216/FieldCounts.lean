import IndexCover
import Cancellation
import LinearOrder
import SpecialSigns

noncomputable section
namespace SplitOrder
open Polynomial LastCoordinate InvariantForm LiftMean IntervalTarget LabelRadicals WordEnergy.Family

variable {K : Type} [Field K] [DecidableEq K] {U V : K}

def prefixPoint (P : Slot → Bool → (primary U V).Point) (b : Slot → Bool) :=
  ∑ j ∈ Finset.univ.erase finalSlot, P j (b j)

open scoped Classical in
/-- After setting the last abscissa to x + T, a finite prefix gives
T + x - x(prefix). Infinity contributes a constant line. -/
def linePair (x : K) (Q : (primary U V).Point) : K × K :=
  if Q = 0 then (1, 0) else (x - (xy Q).1, 1)

theorem lineZero (x : K) (Q : (primary U V).Point) :
    (linePair x Q).1 = 0 ↔ Q ≠ 0 ∧ (xy Q).1 = x := by
  classical
  unfold linePair
  split
  · next h => simp [h]
  · next h => simp [h, sub_eq_zero, eq_comm]

set_option maxRecDepth 8192 in
/-- A field identity up to a scalar, with every line specified by a group
sum. This is an input to the reduction. No events occur in this definition. -/
structure ProductAt (f : K[X]) (x : K) (b0 : Slot → Bool)
    (P : Slot → Bool → (primary U V).Point) where
  ne : f ≠ 0
  scalar : K
  u : Fin 4096 → K
  v : Fin 4096 → K
  prod : f = C scalar * ∏ i, (C (u i) + C (v i) * X)
  geometric : ∀ b : Slot → Bool,
    (u (code (compareBits b0 b)).1, v (code (compareBits b0 b)).1) =
      linePair x (prefixPoint P b)

variable {f : K[X]} {x : K} {b0 : Slot → Bool}
    {P : Slot → Bool → (primary U V).Point}

theorem fieldOrder (z : ProductAt f x b0 P) (y : K) (nz : ∀ b, P finalSlot b ≠ 0)
    (coords : ∀ b, xy (P finalSlot b) = (x, if b then y else -y)) :
    f.natTrailingDegree = (zeroClasses b0 P).card := by
  classical
  rw [lineCount _ _ _ _ z.ne z.prod]
  apply congrArg Finset.card
  ext k
  simp only [zeroClasses, Finset.mem_filter, Finset.mem_univ, true_and]
  have eq (b : Slot → Bool) : z.u (code (compareBits b0 b)).1 = 0 ↔
      ∃ s, prefixPoint P b + P finalSlot s = 0 := by
    have h := congrArg Prod.fst (z.geometric b)
    change z.u _ = _ at h
    rw [h, lineZero, cancellation P x y nz coords]
  constructor
  · intro hit
    obtain ⟨b,hb⟩ := represented b0 k
    obtain ⟨s,zero⟩ := (eq b).mp (by rwa [hb])
    let b' := Function.update b finalSlot s
    have same (j) (hj : j ≠ finalSlot) : b' j = b j := Function.update_of_ne hj _ _
    refine ⟨b', (sameIndex b0 b b' same).trans hb, ?_⟩
    rw [← Finset.sum_erase_add _ _ (Finset.mem_univ finalSlot)]
    have prior : prefixPoint P b' = prefixPoint P b :=
      Finset.sum_congr rfl (fun j hj => by rw [same j (Finset.mem_erase.mp hj).1])
    change prefixPoint P b' + P finalSlot (b' finalSlot) = 0
    rw [prior, show b' finalSlot = s from Function.update_self ..]
    exact zero
  · rintro ⟨b, rfl, zero⟩
    rw [← Finset.sum_erase_add _ _ (Finset.mem_univ finalSlot)] at zero
    exact (eq b).mpr ⟨b finalSlot, zero⟩

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p}

/-- One identity over fields, without a choice of local charts or an
association between factors in different fields. -/
def Law (A B : ZMod p) (t : Slot → interval p h) (D : Polynomial (ZMod p)[X]) : Prop :=
  ∀ (L : Type) [Field L] [DecidableEq L] (φ : (ZMod p)[X] →+* L)
    (A' B' : L), φ (C A) = A' → φ (C B) = B' →
    ∀ (b0 : Slot → Bool) (r : Slot → L) (points : Slot → Bool → (primary A' B').Point),
    (∀ j b, points j b ≠ 0) →
    (∀ j b, xy (points j b) = (φ (C (t j).val * X), if b then r j else -r j)) →
    Nonempty (ProductAt (D.map φ) (φ (C (t finalSlot).val * X)) b0 points)

end SplitOrder
#print axioms SplitOrder.lineZero
#print axioms SplitOrder.fieldOrder
#print axioms SplitOrder.Law
