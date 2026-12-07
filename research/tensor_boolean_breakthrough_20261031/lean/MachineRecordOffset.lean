import MachineHistoryRecordLoader
import Mathlib.Algebra.Order.SuccPred

open scoped BigOperators

namespace Nat
theorem record_cell_lt_later_offset (offset len : ℕ → ℕ) (N i j b : ℕ)
    (hoff : ∀ t < N, offset (t+1) = offset t + (len t+1))
    (hij : i < j) (hj : j ≤ N) (hb : b ≤ len i) :
    offset i+b < offset j := by
  have hm : MonotoneOn offset (Set.Iic N) :=
    monotoneOn_of_le_add_one Set.ordConnected_Iic (by
      intro t _ ht ht1
      have htN : t < N := by change t+1 ≤ N at ht1; omega
      rw [hoff t htN]
      omega)
  have hle := hm (show i+1 ∈ Set.Iic N by simp only [Set.mem_Iic]; omega)
    (show j ∈ Set.Iic N from hj) (show i+1 ≤ j by omega)
  rw [hoff i (by omega)] at hle
  omega
end Nat

