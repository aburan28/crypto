import SumRate
import SlopeRate

noncomputable section
namespace InvariantForm
open LiftMean IntervalTarget WeierstrassCurve.Affine

variable {F K : Type} [Field F] [Field K] [Algebra F K] (D : Derivation F K K)
    (A B : K)

def value (P : (primary A B).Point) : K := speed D (xy P).1 (xy P).2

theorem valueZero : value D A B 0 = 0 := by
  change D 0 / 0 = 0
  exact div_zero _

theorem valueNeg (P : (primary A B).Point) : value D A B (-P) = -value D A B P := by
  cases P with
  | zero =>
    change value D A B 0 = -value D A B 0
    rw [valueZero, neg_zero]
  | some x y h =>
    rw [Point.neg_some]
    change D x / (primary A B).negY x y = -(D x / y)
    simp [primary, negY, div_neg]

variable [DecidableEq K] (dA : D A = 0) (dB : D B = 0) (two : (2 : K) ≠ 0)

include dA dB two in
private theorem valueAddOfNe (P Q : (primary A B).Point) (hn : value D A B (P+Q) ≠ 0) :
    value D A B (P+Q) = value D A B P + value D A B Q := by
  rcases P with _ | ⟨x, y, h⟩
  · exact (zero_add _).symm.trans (congrArg (· + value D A B Q) (valueZero D A B).symm)
  rcases Q with _ | ⟨z, w, g⟩
  · exact (add_zero _).symm.trans (congrArg (value D A B _ + ·) (valueZero D A B).symm)
  by_cases opp : x = z ∧ y = (primary A B).negY z w
  · rw [Point.add_of_Y_eq opp.1 opp.2, valueZero] at hn
    exact (hn rfl).elim
  rw [Point.add_some opp] at hn ⊢
  let m := (primary A B).slope x z y w
  have hx : y^2 = x^3 + A*x + B := by simpa [primary, equation_iff] using h.1
  have hz : w^2 = z^3 + A*z + B := by simpa [primary, equation_iff] using g.1
  have nv : ¬ (x = z ∧ y = -w) := by simpa [primary, negY] using opp
  have line : (x-z)*m = y-w := by
    by_cases same : x = z
    · subst z
      have eq := (sq_eq_sq_iff_eq_or_eq_neg.mp (hx.trans hz.symm)).resolve_right
        (fun e => nv ⟨rfl,e⟩)
      rw [sub_self,zero_mul,eq,sub_self]
    · dsimp only [m]
      rw [slope_of_X_ne same, mul_div_cancel₀ _ (sub_ne_zero.mpr same)]
  obtain ⟨dx,dy⟩ := velocity D A B dA dB h
  obtain ⟨dz,dw⟩ := velocity D A B dA dB g
  have dm := slopeRate D A B dA two x z y w _ _ hx hz nv dx dy dz dw
  change speed D ((primary A B).addX x z m) ((primary A B).addY x z y m) ≠ 0 at hn
  change speed D ((primary A B).addX x z m) ((primary A B).addY x z y m) =
    speed D x y + speed D z w
  simp only [addY, negY, negAddY, addX, primary, zero_mul, add_zero, sub_zero] at hn ⊢
  apply chordRate D x z y w m _ _ line dx dz dm
  intro zero
  exact hn (by rw [speed, zero, div_zero])

variable [(primary A B).IsElliptic]

/-- The invariant form is scaled by two so each affine contribution is
the derivative of the abscissa divided by the ordinate. -/
def invariant : (primary A B).Point →+ K where
  toFun := value D A B
  map_zero' := valueZero D A B
  map_add' := recover (value D A B) (valueNeg D A B) (valueAddOfNe D A B dA dB two)

end InvariantForm
#print axioms InvariantForm.valueNeg
#print axioms InvariantForm.invariant
