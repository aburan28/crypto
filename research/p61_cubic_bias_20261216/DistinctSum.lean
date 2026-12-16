import Mathlib.Algebra.Polynomial.FieldDivision
import Mathlib.NumberTheory.LegendreSymbol.QuadraticChar.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CubicBias
open Polynomial

variable {p : ℕ} [Fact p.Prime] {I : Type} [Fintype I]

/-- Among the nonzero scalar terms, only the one of greatest degree
can contribute to the coefficient at that degree. -/
theorem sumNe (w : I → (ZMod p)[X])
    (distinct : Function.Injective fun i => (w i).natDegree)
    (nz : ∀ i, w i ≠ 0) (c : I → ZMod p) (ne : c ≠ 0) :
    ∑ i, C (c i) * w i ≠ 0 := by
  classical
  let S := Finset.univ.filter fun i => c i ≠ 0
  obtain ⟨i,hi⟩ := Function.ne_iff.mp ne
  have inhabited : S.Nonempty :=
    ⟨i, Finset.mem_filter.mpr ⟨Finset.mem_univ i, hi⟩⟩
  obtain ⟨m,hm,top⟩ := S.exists_max_image (fun j => (w j).natDegree) inhabited
  have cm : c m ≠ 0 := (Finset.mem_filter.mp hm).2
  intro zero
  have eq := congrArg (fun q : (ZMod p)[X] => q.coeff (w m).natDegree) zero
  rw [finsetSum_coeff, coeff_zero, Finset.sum_eq_single_of_mem m (Finset.mem_univ m),
    coeff_C_mul] at eq
  · exact mul_ne_zero cm (leadingCoeff_ne_zero.mpr (nz m)) eq
  · intro j hj h
    rw [coeff_C_mul]
    by_cases cj : c j = 0
    · rw [cj, zero_mul]
    · have lt : (w j).natDegree < (w m).natDegree :=
        lt_of_le_of_ne (top j (Finset.mem_filter.mpr ⟨hj, cj⟩)) (fun e => h (distinct e))
      rw [coeff_eq_zero_of_natDegree_lt lt, mul_zero]

theorem sumDegree (w : I → (ZMod p)[X]) (c : I → ZMod p) (D : ℕ)
    (b : ∀ i, (w i).natDegree ≤ D) :
    (∑ i, C (c i) * w i).natDegree ≤ D :=
  natDegree_sum_le_of_forall_le _ _ fun i _ => (natDegree_C_mul_le _ _).trans (b i)

end CubicBias
#print axioms CubicBias.sumNe
#print axioms CubicBias.sumDegree
