import Mathlib.Algebra.Polynomial.Roots
import Mathlib.Algebra.Order.BigOperators.Group.Finset

namespace LastCoordinate
open Polynomial

/-- Count each fiber once, then bound the sum by the degree including multiplicity. -/
theorem sumRoots {F E : Type*} [Field F] [DecidableEq F]
    (s : Finset E) (x : E → F) (H : F[X]) (hne : H ≠ 0)
    (per : ∀ a ∈ s.image x, (s.filter fun e => x e = a).card ≤ 2 * H.rootMultiplicity a) :
    s.card ≤ 2 * H.natDegree := by
  have bound : H.roots.card ≤ H.natDegree :=
    WithBot.coe_le_coe.mp ((H.card_roots hne).trans_eq (degree_eq_natDegree hne))
  have total : (∑ a ∈ s.image x, H.roots.count a) ≤ H.roots.card := by
    calc
      _ ≤ ∑ a ∈ s.image x ∪ H.roots.toFinset, H.roots.count a :=
        Finset.sum_le_sum_of_subset_of_nonneg Finset.subset_union_left
          (fun _ _ _ => Nat.zero_le _)
      _ = _ := Multiset.sum_count_eq_card fun _ h =>
        Finset.mem_union_right _ (Multiset.mem_toFinset.mpr h)
  calc
    s.card = ∑ a ∈ s.image x, (s.filter fun e => x e = a).card :=
      Finset.card_eq_sum_card_image x s
    _ ≤ ∑ a ∈ s.image x, 2 * H.rootMultiplicity a := Finset.sum_le_sum per
    _ = 2 * ∑ a ∈ s.image x, H.roots.count a := by
      simp only [Finset.mul_sum, count_roots]
    _ ≤ 2 * H.natDegree := Nat.mul_le_mul_left 2 (total.trans bound)

end LastCoordinate

#print axioms LastCoordinate.sumRoots
