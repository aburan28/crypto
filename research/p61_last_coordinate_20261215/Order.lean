import Mathlib.Algebra.Polynomial.Div

noncomputable section
namespace LastCoordinate
open Polynomial

variable {F I : Type*} [Field F] [DecidableEq F]

def line (u v : F[X]) : Polynomial (F[X]) := C u + C v * X

/-- In coefficient k, at most k vanishing constant factors can be replaced
by linear terms. This also covers k above the number of vanishing factors. -/
theorem order (s : Finset I) (u v : I → F[X]) (a : F) (k : ℕ) :
    (X - C a) ^ ((s.filter fun i => (u i).eval a = 0).card - k) ∣
      (∏ i ∈ s, line (u i) (v i)).coeff k := by
  classical
  induction s using Finset.induction_on generalizing k with
  | empty => simp
  | @insert i s hi ih =>
    let m := (s.filter fun j => (u j).eval a = 0).card
    let e : ℕ := if (u i).eval a = 0 then 1 else 0
    have size : ((insert i s).filter fun j => (u j).eval a = 0).card = m + e := by
      have fresh : i ∉ (s.filter fun j => (u j).eval a = 0) :=
        fun h => hi (Finset.mem_filter.mp h).1
      rw [Finset.filter_insert]
      by_cases hit : (u i).eval a = 0
      · rw [ite_eq_left hit, Finset.card_insert_of_notMem fresh]
        simp only [e, ite_eq_left hit, m]
      · rw [ite_eq_right hit]
        simp only [e, ite_eq_right hit, Nat.add_zero, m]
    have factor : (X - C a)^e ∣ u i := by
      unfold e
      split
      · next h => rw [pow_one]; exact dvd_iff_isRoot.mpr h
      · simp
    rw [size, Finset.prod_insert hi, line, add_mul, mul_assoc, coeff_add,
      coeff_C_mul, coeff_C_mul]
    refine dvd_add ?_ ?_
    · refine dvd_trans (pow_dvd_pow _ (show m + e - k ≤ e + (m - k) by omega)) ?_
      rw [pow_add]
      exact mul_dvd_mul factor (ih k)
    · cases k with
      | zero => rw [coeff_X_mul_zero, mul_zero]; exact dvd_zero _
      | succ j =>
        rw [coeff_X_mul]
        have small : e ≤ 1 := by unfold e; split <;> decide
        refine dvd_mul_of_dvd_right ?_ _
        exact dvd_trans (pow_dvd_pow _ (show m + e - (j+1) ≤ m - j by omega)) (ih j)

end LastCoordinate
#print axioms LastCoordinate.order
