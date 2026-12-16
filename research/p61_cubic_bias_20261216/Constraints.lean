import Mathlib.Algebra.Polynomial.FieldDivision
import Mathlib.NumberTheory.LegendreSymbol.QuadraticChar.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CubicBias
open Polynomial

/-- The T polynomials of degree below W are determined by T·W coefficients.
Two input vectors producing the same array give a nonzero solution by subtraction. -/
theorem annihilate {p : ℕ} [Fact p.Prime] {I : Type} [Fintype I] (T W : ℕ)
    (q : I → ℕ → (ZMod p)[X]) (bounds : ∀ i k, k < T → (q i k).natDegree < W)
    (big : T*W < Fintype.card I) :
    ∃ c : I → ZMod p, c ≠ 0 ∧ ∀ k < T, (∑ i, C (c i) * q i k) = 0 := by
  classical
  let out (v : I → ZMod p) (k : Fin T) (j : Fin W) :=
    ∑ i, v i * (q i k).coeff j
  have few : Fintype.card (Fin T → Fin W → ZMod p) < Fintype.card (I → ZMod p) := by
    simp only [Fintype.card_fun, Fintype.card_fin, ZMod.card, ← Nat.pow_mul]
    rw [Nat.mul_comm W T]
    exact Nat.pow_lt_pow_right (Fact.out : p.Prime).one_lt big
  obtain ⟨v,w,ne,eq⟩ := Fintype.exists_ne_map_eq_of_card_lt out few
  refine ⟨v-w, sub_ne_zero.mpr ne, ?_⟩
  intro k hk
  ext j
  simp only [finsetSum_coeff, coeff_C_mul, coeff_zero]
  by_cases hj : j < W
  · simp only [Pi.sub_apply, sub_mul, Finset.sum_sub_distrib]
    exact sub_eq_zero.mpr (congrFun (congrFun eq ⟨k,hk⟩) ⟨j,hj⟩)
  · refine Finset.sum_eq_zero fun i _ => ?_
    rw [coeff_eq_zero_of_natDegree_lt ((bounds i k hk).trans_le (le_of_not_gt hj)), mul_zero]

end CubicBias
#print axioms CubicBias.annihilate
