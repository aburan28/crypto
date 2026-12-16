import WeightedJets
import LeadingDegrees
import Constraints
import DistinctSum
import CharacterCount
import JetOrder

noncomputable section
namespace CubicBias
open Polynomial

variable {p A B : ℕ} [Fact p.Prime]

/-- The small polynomial left after evaluation on one character class. -/
def column (f : (ZMod p)[X]) (s : ZMod p) (i : Idx A B) (k : ℕ) :=
  C (if i.1 then s else 1) * jet f (if i.1 then (p-1)/2 else 0) i.2.1.val k *
    X^i.2.2.val

theorem colDegree (f : (ZMod p)[X]) (deg : f.natDegree = 3) (s : ZMod p)
    (i : Idx A B) (k T : ℕ) (hk : k < T) :
    (column f s i k).natDegree < A+B+2*T := by
  unfold column
  refine lt_of_le_of_lt natDegree_mul_le ?_
  rw [natDegree_X_pow]
  have b := (natDegree_C_mul_le (if i.1 then s else 1)
    (jet f (if i.1 then (p-1)/2 else 0) i.2.1.val k)).trans (jetDegree f deg _ _ _)
  omega

theorem colValue (f : (ZMod p)[X]) (s : ZMod p) (i : Idx A B) (k : ℕ)
    (x : ZMod p) (hx : f.eval x ^ ((p-1)/2) = s) :
    (f^k * derivative^[k] (atom f i)).eval x = (column f s i k).eval x := by
  rw [atom, jetFormula, column]
  simp only [eval_mul, eval_pow, eval_C, eval_X, pow_mul, ZMod.pow_card]
  cases i.1 <;> simp [hx]

private theorem combine (f : (ZMod p)[X]) (c : Idx A B → ZMod p) (k : ℕ) :
    derivative^[k] (∑ i, C (c i) * atom f i) =
      ∑ i, C (c i) * derivative^[k] (atom f i) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [Function.iterate_succ_apply', ih, map_sum]
    simp only [Function.iterate_succ_apply', derivative_C_mul]

theorem vanish (f : (ZMod p)[X]) (c : Idx A B → ZMod p)
    (odd : ringChar (ZMod p) ≠ 2) (e : ℤ) (ne : e ≠ 0) (k : ℕ)
    (eq : (∑ i, C (c i) * column f (e : ZMod p) i k) = 0)
    (x : ZMod p) (hx : x ∈ signs f e) :
    (derivative^[k] (∑ i, C (c i) * atom f i)).eval x = 0 := by
  apply (mul_eq_zero.mp (show f.eval x ^ k *
    (derivative^[k] (∑ i, C (c i) * atom f i)).eval x = 0 from ?_)).resolve_left
    (pow_ne_zero _ (signsNe f e ne x hx))
  rw [← eval_pow, ← eval_mul, combine, Finset.mul_sum]
  have goal := congrArg (eval x) eq
  rw [eval_zero] at goal
  refine Eq.trans ?_ goal
  rw [eval_finsetSum, eval_finsetSum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [mul_left_comm, eval_mul, colValue f _ i k x (signsPower f e odd x hx), eval_mul]

/-- Allocate one separate polynomial for each requested nonzero sign.
There are T rows of W coefficients each. -/
theorem signBound (f : (ZMod p)[X]) (deg : f.natDegree = 3)
    (odd : ringChar (ZMod p) ≠ 2) (e : ℤ) (ne : e ≠ 0) (A B T : ℕ)
    (small : 2*A + 3 ≤ p) (lo : 0 < T) (hi : T < p)
    (budget : T*(A+B+2*T) < 2*(A*B)) :
    T * (signs f e).card ≤ A-1 + p*(B-1) + 3*((p-1)/2) := by
  have big : T*(A+B+2*T) < Fintype.card (Idx A B) := by
    simpa only [Idx, Fintype.card_prod, Fintype.card_bool, Fintype.card_fin] using budget
  obtain ⟨c,neC,eq⟩ := annihilate T (A+B+2*T) (column f (A := A) (B := B) e)
    (fun i k hk => colDegree f deg _ i k T hk) big
  have nz := sumNe (atom f) (leadingDistinct f deg A B small) (atomNe f deg) c neC
  exact (countOrder _ nz T lo hi (signs f e)
      (fun x hx k hk => vanish f c odd e ne k (eq k hk) x hx)).trans
    (sumDegree (atom f) c _ (atomDegree f deg))

end CubicBias
#print axioms CubicBias.colDegree
#print axioms CubicBias.colValue
#print axioms CubicBias.vanish
#print axioms CubicBias.signBound
