import Mathlib.Data.Nat.Size
import Mathlib.Tactic

/-! Source-execution cost contracts. Input representation and scheduling premises remain explicit; adaptive input generation and complete bit execution are separate obligations. -/

namespace Nat
open scoped BigOperators
theorem two_pow_size_succ_le_four (B : ℕ) :
    2^(Nat.size B+1) ≤ 4*(B+1) := by
  by_cases hz : B=0
  · subst B
    norm_num
  have hs : 0 < Nat.size B := Nat.size_pos.mpr (by omega)
  have hp : 2^(Nat.size B-1) ≤ B := Nat.lt_size.mp (by omega)
  have he : Nat.size B+1 = (Nat.size B-1)+2 := by omega
  rw [he, pow_add]
  norm_num
  omega
end Nat

namespace TensorBoundaryBounds
open scoped BigOperators
theorem parser_uniform_sum_budget (B n N E : ℕ) (len : ℕ → ℕ)
    (hE : ∀ j < N, len j ≤ E) :
    (∑ j ∈ Finset.range N,
      ((n+1)*(105+(Nat.size B+1)*(10*2^(Nat.size B+1)+2*(Nat.size B+1)+59+4*(n+1))+1)+
        98+31*(n+1)+2*(Nat.size B+1)*(2*(n+1)+6)+4*(len j-1)+14*(len j+1)+31))+11*N+25 ≤
    N*((n+1)*(105+(Nat.size B+1)*(40*(B+1)+2*(Nat.size B+1)+59+4*(n+1))+1)+
        98+31*(n+1)+2*(Nat.size B+1)*(2*(n+1)+6)+18*E+45)+11*N+25 := by
  have hw := Nat.two_pow_size_succ_le_four B
  have hs : (∑ j ∈ Finset.range N,
      ((n+1)*(105+(Nat.size B+1)*(10*2^(Nat.size B+1)+2*(Nat.size B+1)+59+4*(n+1))+1)+
        98+31*(n+1)+2*(Nat.size B+1)*(2*(n+1)+6)+4*(len j-1)+14*(len j+1)+31)) ≤
    ∑ j ∈ Finset.range N,
      ((n+1)*(105+(Nat.size B+1)*(40*(B+1)+2*(Nat.size B+1)+59+4*(n+1))+1)+
        98+31*(n+1)+2*(Nat.size B+1)*(2*(n+1)+6)+18*E+45) := by
    apply Finset.sum_le_sum
    intro j hj
    have he := hE j (Finset.mem_range.mp hj)
    have hp : (n+1)*(105+(Nat.size B+1)*(10*2^(Nat.size B+1)+2*(Nat.size B+1)+59+4*(n+1))+1) ≤
        (n+1)*(105+(Nat.size B+1)*(40*(B+1)+2*(Nat.size B+1)+59+4*(n+1))+1) := by
      have hz : 10*2^(Nat.size B+1)+2*(Nat.size B+1)+59+4*(n+1) ≤
          40*(B+1)+2*(Nat.size B+1)+59+4*(n+1) := by omega
      exact Nat.mul_le_mul_left (n+1) (Nat.add_le_add_right
        (Nat.add_le_add_left (Nat.mul_le_mul_left (Nat.size B+1) hz) 105) 1)
    omega
  simpa using Nat.add_le_add_right (Nat.add_le_add_right hs (11*N)) 25
end TensorBoundaryBounds

