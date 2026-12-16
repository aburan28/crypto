import Mathlib.Algebra.Polynomial.FieldDivision
import Mathlib.NumberTheory.LegendreSymbol.QuadraticChar.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

noncomputable section
namespace CubicBias
open Polynomial

variable {p : ℕ} [Fact p.Prime] (f : (ZMod p)[X])

def signs (e : ℤ) : Finset (ZMod p) :=
  Finset.univ.filter fun x => quadraticChar (ZMod p) (f.eval x) = e

theorem signsNe (e : ℤ) (nz : e ≠ 0) (x : ZMod p) (hx : x ∈ signs f e) :
    f.eval x ≠ 0 := by
  intro h
  exact nz ((Finset.mem_filter.mp hx).2.symm.trans (quadraticChar_eq_zero_iff.mpr h))

theorem signsPower (e : ℤ) (odd : ringChar (ZMod p) ≠ 2)
    (x : ZMod p) (hx : x ∈ signs f e) : f.eval x ^ ((p-1)/2) = (e : ZMod p) := by
  have eq := quadraticChar_eq_pow_of_char_ne_two' odd (f.eval x)
  have hp := FiniteField.odd_card_of_char_ne_two odd
  rw [ZMod.card] at hp eq
  rw [(Finset.mem_filter.mp hx).2, show p/2 = (p-1)/2 by omega] at eq
  exact eq.symm

/-- The larger of the two nonzero classes determines the absolute trace,
provided the zero class is counted separately. -/
theorem traceExact :
    |∑ x, quadraticChar (ZMod p) (f.eval x)| + (p : ℤ) =
      2 * ((max (signs f 1).card (signs f (-1)).card : ℕ) : ℤ) + (signs f 0).card := by
  let χ := fun x => quadraticChar (ZMod p) (f.eval x)
  have cases (x) : χ x = 0 ∨ χ x = 1 ∨ χ x = -1 := by
    by_cases h : f.eval x = 0
    · exact Or.inl (quadraticChar_eq_zero_iff.mpr h)
    · exact Or.inr (quadraticChar_dichotomy h)
  have trace : ∑ x, χ x = ((signs f 1).card : ℤ) - (signs f (-1)).card := by
    unfold signs
    rw [← Finset.sum_boole, ← Finset.sum_boole, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun x _ => ?_
    change χ x = (if χ x = 1 then 1 else 0) - (if χ x = -1 then 1 else 0)
    rcases cases x with h|h|h <;> simp [h]
  have total : (p : ℤ) = ((signs f 1).card : ℤ) + (signs f (-1)).card + (signs f 0).card := by
    unfold signs
    rw [← Finset.sum_boole, ← Finset.sum_boole, ← Finset.sum_boole,
      ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    calc
      (p : ℤ) = ∑ _x : ZMod p, (1 : ℤ) := by simp [ZMod.card]
      _ = _ := by
        refine Finset.sum_congr rfl fun x _ => ?_
        change (1 : ℤ) = (if χ x = 1 then 1 else 0) + (if χ x = -1 then 1 else 0) +
          (if χ x = 0 then 1 else 0)
        rcases cases x with h|h|h <;> simp [h]
  change |∑ x, χ x| + _ = _
  rw [trace, abs_eq_max_neg]
  omega

theorem traceCounts (deg : f.natDegree = 3) :
    |∑ x, quadraticChar (ZMod p) (f.eval x)| + (p : ℤ) ≤
      2 * ((max (signs f 1).card (signs f (-1)).card : ℕ) : ℤ) + 3 := by
  have nz : f ≠ 0 := by
    intro h
    simp [h] at deg
  have roots : (signs f 0).card ≤ f.natDegree := by
    apply card_le_degree_of_subset_roots
    intro x hx
    exact (mem_roots nz).mpr (quadraticChar_eq_zero_iff.mp (Finset.mem_filter.mp hx).2)
  rw [traceExact]
  omega

end CubicBias
#print axioms CubicBias.signsNe
#print axioms CubicBias.signsPower
#print axioms CubicBias.traceExact
#print axioms CubicBias.traceCounts
