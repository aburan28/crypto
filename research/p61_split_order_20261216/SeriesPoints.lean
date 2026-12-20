import SeriesShift

noncomputable section
namespace SplitOrder
open Polynomial InvariantForm LabelRadicals LiftMean IntervalTarget

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]

private theorem signedPoints {K : Type} [Field K] (φ : (ZMod p)[X] →+* K)
    (t : Slot → interval p h) (r : Slot → K)
    (square : ∀ j, r j ^ 2 = φ (rad A B (t j).val)) :
    ∃ points : Slot → Bool → (primary (φ (C A)) (φ (C B))).Point,
      (∀ j b, points j b ≠ 0) ∧
      ∀ j b, xy (points j b) = (φ (C (t j).val * X), if b then r j else -r j) := by
  have : (primary (φ (C A)) (φ (C B))).IsElliptic := by
    simpa [primary, WeierstrassCurve.map] using
      (inferInstance : (WeierstrassCurve.map (primary A B) (φ.comp C)).IsElliptic)
  refine ⟨fun j b => .some (φ (C (t j).val * X)) (if b then r j else -r j) ?_,
    fun _ _ => WeierstrassCurve.Affine.Point.some_ne_zero _, fun _ _ => rfl⟩
  rw [← WeierstrassCurve.Affine.equation_iff_nonsingular]
  cases b <;> simp [WeierstrassCurve.Affine.equation_iff, primary, square, rad]

variable (a : ZMod p) (t : Slot → interval p h) (w : Slot → ZMod p)
    (sq : ∀ j, w j ^ 2 = cubic A B (a * (t j).val)) (simple : ∀ j, 2 * w j ≠ 0)

include sq simple in
/-- Lift the chosen ordinates with their prescribed constant terms. Both
signed points are then affine over the fraction field of the series ring. -/
theorem seriesPointsAt :
    let S := PowerSeries (ZMod p)
    let K := FractionRing S
    let ι := algebraMap S K
    let φ := ι.comp (around a)
    ∃ (v : Slot → S) (points : Slot → Bool → (primary (φ (C A)) (φ (C B))).Point),
      (∀ j, v j ^ 2 = around a (rad A B (t j).val) ∧ PowerSeries.constantCoeff (v j) = w j) ∧
      (∀ j b, points j b ≠ 0) ∧
      ∀ j b, xy (points j b) = (φ (C (t j).val * X), if b then ι (v j) else -ι (v j)) := by
  let S := PowerSeries (ZMod p)
  let K := FractionRing S
  let ι := algebraMap S K
  let φ := ι.comp (around a)
  have roots (j : Slot) := liftRoot a (rad A B (t j).val) (w j)
    (by simpa [rad, cubic, mul_comm a] using sq j) (simple j)
  obtain ⟨v, hv⟩ := Classical.axiomOfChoice roots
  have square (j : Slot) : ι (v j) ^ 2 = φ (rad A B (t j).val) := by
    rw [← map_pow, (hv j).1]
    rfl
  obtain ⟨points, nz, coord⟩ := signedPoints φ t (fun j => ι (v j)) square
  exact ⟨v, points, hv, nz, coord⟩

include sq simple in
theorem seriesPoints :
    let K := FractionRing (PowerSeries (ZMod p))
    let φ := (algebraMap (PowerSeries (ZMod p)) K).comp (around a)
    ∃ (r : Slot → K) (points : Slot → Bool → (primary (φ (C A)) (φ (C B))).Point),
      (∀ j b, points j b ≠ 0) ∧
      ∀ j b, xy (points j b) = (φ (C (t j).val * X), if b then r j else -r j) := by
  obtain ⟨v, points, _, nz, coord⟩ := seriesPointsAt a t w sq simple
  exact ⟨fun j => algebraMap (PowerSeries (ZMod p)) _ (v j), points, nz, coord⟩

end SplitOrder
#print axioms SplitOrder.seriesPointsAt
#print axioms SplitOrder.seriesPoints
