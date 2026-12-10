import Mathlib

/-! Abstract finite-sum check; no elliptic curve or solver is constructed. -/
open Finset

theorem shifted_rows_inconsistent {ι K : Type*} [Fintype ι] [DecidableEq ι]
    [Ring K] (T : ι → ι → K) (r : ι → K) (m : K)
    (hT : ∀ i, ∑ j, T i j = m) (hr : ∑ j, r j = m) (hm : m ≠ 0) :
    ¬ ∃ x : ι → K, ∀ j, (∑ i, x i * (T i j - if i = j then m else 0)) = -r j := by
  intro ⟨x, hx⟩
  have hrows : ∀ i, (∑ j, (T i j - if i = j then m else 0)) = 0 := by
    intro i
    simp [Finset.sum_sub_distrib, hT]
  have hzero : (∑ j, ∑ i, x i * (T i j - if i = j then m else 0)) = 0 := by
    calc
      (∑ j, ∑ i, x i * (T i j - if i = j then m else 0)) =
          ∑ i, ∑ j, x i * (T i j - if i = j then m else 0) := Finset.sum_comm
      _ = ∑ i, x i * (∑ j, (T i j - if i = j then m else 0)) := by
        simp only [Finset.mul_sum]
      _ = 0 := by simp [hrows]
  have hneg : (∑ j, ∑ i, x i * (T i j - if i = j then m else 0)) = -m := by
    simp [hx, hr]
  exact hm (neg_eq_zero.mp (hneg.symm.trans hzero))

#print axioms shifted_rows_inconsistent
