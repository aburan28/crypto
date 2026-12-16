import Mathlib.Algebra.Polynomial.FieldDivision
import Mathlib.NumberTheory.LegendreSymbol.QuadraticChar.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace CubicBias
open Polynomial

/-- Each point costs at least T roots with multiplicity. The cutoff T < p
ensures that the positive integers in the derivative test remain nonzero. -/
theorem countOrder {p : ℕ} [Fact p.Prime] (P : (ZMod p)[X]) (ne : P ≠ 0)
    (T : ℕ) (lo : 0 < T) (hi : T < p) (s : Finset (ZMod p))
    (vanish : ∀ x ∈ s, ∀ k < T, (derivative^[k] P).eval x = 0) :
    T * s.card ≤ P.natDegree := by
  have each (x) (hx : x ∈ s) : T ≤ P.roots.count x := by
    rw [count_roots]
    have h : T - 1 < P.rootMultiplicity x := by
      apply lt_rootMultiplicity_of_isRoot_iterate_derivative_of_mem_nonZeroDivisors' ne
      · exact fun k hk => vanish x hx k (by omega)
      · intro k hk pos
        apply mem_nonZeroDivisors_of_ne_zero
        rw [Ne, ZMod.natCast_eq_zero_iff]
        exact Nat.not_dvd_of_pos_of_lt (by omega) (by omega)
    omega
  calc
    T * s.card = ∑ _x ∈ s, T := by simp [Nat.mul_comm]
    _ ≤ ∑ x ∈ s, P.roots.count x := Finset.sum_le_sum each
    _ ≤ ∑ x : ZMod p, P.roots.count x := Finset.sum_le_sum_of_subset (Finset.subset_univ _)
    _ = P.roots.card := Multiset.sum_count_eq_card (fun _ _ => Finset.mem_univ _)
    _ ≤ P.natDegree := P.card_roots'

end CubicBias
#print axioms CubicBias.countOrder
