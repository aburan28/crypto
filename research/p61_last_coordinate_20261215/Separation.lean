import Mathlib.Algebra.BigOperators.GroupWithZero.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.CharP.Basic
import Mathlib.Algebra.Field.Defs
import Mathlib.Algebra.Order.Ring.Int
import Mathlib.Data.Fintype.Basic

namespace LastCoordinate

/-- In the cleared differential identity, specialization at a branch of
one radical annihilates all terms except the one omitting that radical. -/
theorem separation {I R K : Type*} [Fintype I] [DecidableEq I] [CommRing R] [Field K]
    (c : I → ℤ) (t y : I → R) (small : ∀ i, |c i| ≤ 14) (large : 14 < ringChar K)
    (branch : ∀ i, ∃ φ : R →+* K, φ (t i) ≠ 0 ∧ φ (y i) = 0 ∧ ∀ j, j ≠ i → φ (y j) ≠ 0)
    (cleared : ∑ i, (c i : R) * t i * (∏ j ∈ Finset.univ.erase i, y j) = 0) :
    ∀ i, c i = 0 := by
  intro i
  obtain ⟨φ, ht, hy, others⟩ := branch i
  have h := congrArg φ cleared
  simp only [map_sum, map_mul, map_prod, map_intCast, map_zero] at h
  rw [Finset.sum_eq_single_of_mem i (Finset.mem_univ _) (by
    intro j _ hji
    have hmem : i ∈ Finset.univ.erase j := Finset.mem_erase.mpr ⟨hji.symm, Finset.mem_univ _⟩
    rw [Finset.prod_eq_zero hmem hy, mul_zero])] at h
  have nonzero : (∏ j ∈ Finset.univ.erase i, φ (y j)) ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr fun j hj => others j (Finset.mem_erase.mp hj).1
  have zero : (c i : K) = 0 :=
    (mul_eq_zero.mp ((mul_eq_zero.mp h).resolve_right nonzero)).resolve_right ht
  have dvd := (CharP.intCast_eq_zero_iff K (ringChar K) (c i)).mp zero
  apply Int.eq_zero_of_dvd_of_natAbs_lt_natAbs dvd
  have bound := small i
  rw [Int.abs_eq_natAbs] at bound
  omega

end LastCoordinate

#print axioms LastCoordinate.separation
