import ECDLPDriverOutputLength

namespace ECDLP.L61
theorem producer_step_budget (m L oldL M T ell : ℕ)
    (hL : L ≤ M) (hold : oldL ≤ M) (hell : ell ≤ m*(L+1)+1) :
    14*(L+1)+6*(oldL+1)+11*L+62+
      (drvBound m L T+14*(ell+1)+40)+1 ≤
        2*drvBound m L T+31*M+83 := by
  have h := driver_append_bound_le_twice m L T ell hell
  omega
end ECDLP.L61

open scoped BigOperators
namespace ECDLP.L61
theorem producer_uniform_sum_budget (m M N D : ℕ) (L oldL T ell : ℕ → ℕ)
    (hL : ∀ j < N, L j ≤ M) (hold : ∀ j < N, oldL j ≤ M)
    (hell : ∀ j < N, ell j ≤ m*(L j+1)+1)
    (hdriver : ∀ j < N, drvBound m (L j) (T j) ≤ D) :
    (∑ j ∈ Finset.range N,
      (14*(L j+1)+6*(oldL j+1)+11*L j+62+
        (drvBound m (L j) (T j)+14*(ell j+1)+40)+1))+11 ≤
      N*(2*D+31*M+83)+11 := by
  apply Nat.add_le_add_right
  calc
    _ ≤ ∑ j ∈ Finset.range N, (2*D+31*M+83) := by
      apply Finset.sum_le_sum
      intro j hj
      have hjn := Finset.mem_range.mp hj
      exact (producer_step_budget m (L j) (oldL j) M (T j) (ell j)
        (hL j hjn) (hold j hjn) (hell j hjn)).trans (by
          have hd := hdriver j hjn
          omega)
    _ = _ := by simp [Nat.mul_comm]
end ECDLP.L61
