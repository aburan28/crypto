import SpecialSigns

noncomputable section
namespace SplitOrder
open InvariantForm LabelRadicals LastCoordinate LiftMean IntervalTarget CommonCurve
open WordEnergy.Family Polynomial

variable {p h : ℕ} [Fact p.Prime]

def labelsAt (i : Labels (interval p h)) : Slot → interval p h := Sum.elim i.1 i.2

variable {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B) (i : Labels (interval p h)) (a : ZMod p)
    (e0 : Event (interval p h)) (he0 : e0 ∈ sample c.family i a)

include he0

theorem locAt : loc e0 = labelsAt i := by
  obtain ⟨left, right⟩ := LastCoordinate.labels c.family i a e0 he0
  funext j
  cases j with
  | inl k => exact congrFun left k
  | inr k => exact congrFun right k

/-- Each label appearing in the reference has two affine lifts. The
chosen ordinate is a simple root and both signs use the same abscissa. -/
theorem samplePoints (r : (interval p h) → ZMod p) (b0 : Slot → Bool)
    (orientation : ∀ j, (entries e0 j).2 =
      if b0 j then r (loc e0 j) else -r (loc e0 j)) :
    let w := fun j => r (loc e0 j)
    (∀ j, w j ^ 2 = cubic A B (a * (loc e0 j).val)) ∧
    (∀ j, 2 * w j ≠ 0) ∧
    ∃ points : Slot → Bool → (primary A B).Point,
      (∀ j b, points j b ≠ 0) ∧
      (∀ j b, xy (points j b) =
        (evalRingHom a (C (loc e0 j).val * X), if b then w j else -w j)) ∧
      ∀ j b, points j b =
        normalized A B a (loc e0 j, if b then r (loc e0 j) else -r (loc e0 j)) := by
  intro w
  have sq (j) : w j ^ 2 = cubic A B (a * (loc e0 j).val) := by
    have eq := ordinateSq c i a e0 he0 j
    rw [orientation] at eq
    cases hb : b0 j <;> simpa [hb, w] using eq
  have simple (j) : 2 * w j ≠ 0 := by
    intro zero
    have neg : -w j = w j := neg_eq_iff_add_eq_zero.mpr (by rwa [← two_mul])
    have vanishes := (Ring.eq_self_iff_eq_zero_of_char_ne_two c.family.odd).mp neg
    apply c.noRoot (a * (loc e0 j).val)
    rw [← sq, vanishes, zero_pow (by decide : (2 : ℕ) ≠ 0)]
  let signed (j : Slot) (b : Bool) := (loc e0 j, if b then w j else -w j)
  have ok (j b) : (signed j b).2^2 = cubic A B (a * (signed j b).1.val) := by
    cases b <;> simp [signed, sq]
  refine ⟨sq, simple, fun j b => normalized A B a (signed j b),
    fun j b => normalNe A B a _ (ok j b), ?_, fun _ _ => rfl⟩
  intro j b
  rw [normalXY A B a _ (ok j b)]
  refine Prod.ext ?_ rfl
  change a * (loc e0 j).val = eval a (C (loc e0 j).val * X)
  rw [eval_mul, eval_C, eval_X, mul_comm]

end SplitOrder
#print axioms SplitOrder.locAt
#print axioms SplitOrder.samplePoints
