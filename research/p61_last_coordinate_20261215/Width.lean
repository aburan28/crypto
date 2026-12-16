import Mathlib.Algebra.Polynomial.Degree.Operations
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Algebra.Field.Defs

noncomputable section
namespace LastCoordinate
open Polynomial
variable {F : Type*} [Field F]

/-- Horner evaluation at tX + Y, with the constant coefficient first.
The outer polynomial variable is Y and the inner one is X. -/
def shift (t : F) (l : List F[X]) : Polynomial (F[X]) :=
  match l with
  | [] => 0
  | p :: ps => C p + (C (C t * X) + X) * shift t ps

private theorem outer (t : F) (l : List F[X]) (d : ℕ) (len : l.length ≤ d+1) :
    (shift t l).natDegree ≤ d := by
  induction l generalizing d with
  | nil => simp [shift]
  | cons p ps ih =>
    rw [List.length_cons] at len
    cases d with
    | zero =>
      have empty : ps = [] := List.length_eq_zero_iff.mp (by omega)
      simp [empty, shift]
    | succ d =>
      rw [shift]
      refine natDegree_add_le_of_degree_le (by simp) ?_
      rw [Nat.add_comm d]
      exact natDegree_mul_le_of_le
        (natDegree_add_le_of_degree_le (by rw [natDegree_C]; exact Nat.zero_le _) (by simp)) (ih d (by omega))

/-- Extracting the coefficient of Y^k reduces the available X-degree by k. -/
theorem width (t : F) (l : List F[X]) (b d k : ℕ) (len : l.length ≤ d+1)
    (cap : ∀ p ∈ l, p.natDegree ≤ b) :
    ((shift t l).coeff k).natDegree ≤ b + d - k := by
  induction l generalizing d k with
  | nil => simp [shift]
  | cons p ps ih =>
    rw [List.length_cons] at len
    have hp := cap p List.mem_cons_self
    have tail : ∀ q ∈ ps, q.natDegree ≤ b := fun q h => cap q (List.mem_cons_of_mem _ h)
    cases d with
    | zero =>
      have empty : ps = [] := List.length_eq_zero_iff.mp (by omega)
      cases k <;> simp [empty, shift, hp]
    | succ d =>
      have short : ps.length ≤ d+1 := by omega
      have scale (j : ℕ) :
          (C t * X * (shift t ps).coeff j).natDegree ≤ b + (d+1) - j := by
        by_cases hj : j ≤ d
        · refine natDegree_mul_le.trans ?_
          have linear : (C t * X).natDegree ≤ 1 :=
            natDegree_mul_le.trans (by simp)
          have bound := ih d j short tail
          omega
        · rw [coeff_eq_zero_of_natDegree_lt ((outer t ps d short).trans_lt (by omega))]
          simp
      rw [shift, add_mul, coeff_add, coeff_add, coeff_C_mul]
      cases k with
      | zero =>
        rw [coeff_C_zero, coeff_X_mul_zero, add_zero]
        exact natDegree_add_le_of_degree_le (by omega) (scale 0)
      | succ k =>
        rw [coeff_C_succ, zero_add, coeff_X_mul]
        exact natDegree_add_le_of_degree_le (scale _) ((ih d k short tail).trans (by omega))

/-- Evaluation at Y = −tX recovers the head. If it is zero, the remaining
factor Y + tX is nonzero and the argument continues with the tail. -/
theorem shift_ne (t : F) (l : List F[X]) (hn : ∃ p ∈ l, p ≠ 0) : shift t l ≠ 0 := by
  induction l with
  | nil => simp at hn
  | cons p ps ih =>
    intro hz
    rw [shift] at hz
    have hp := congrArg (eval (-(C t * X))) hz
    simp only [eval_add, eval_C, eval_mul, eval_X, add_neg_cancel, zero_mul, add_zero,
      eval_zero] at hp
    rw [hp, map_zero, zero_add, add_comm] at hz
    have tail := (mul_eq_zero.mp hz).resolve_left (X_add_C_ne_zero _)
    obtain ⟨q, hq, ne⟩ := hn
    rcases List.mem_cons.mp hq with eq | mem
    · exact ne (eq.trans hp)
    · exact ih ⟨q, mem, ne⟩ tail

end LastCoordinate
#print axioms LastCoordinate.width
#print axioms LastCoordinate.shift_ne
