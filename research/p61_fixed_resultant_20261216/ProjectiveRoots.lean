import FixedProduct

noncomputable section
namespace FixedResultant
open Polynomial

variable {K : Type} [Field K]

private theorem enumerate (m : Multiset (Option K)) (d : ℕ) (size : m.card = d) :
    ∃ z : Fin d → Option K, ∏ i, factor (z i) = (m.map factor).prod := by
  have len : m.toList.length = d := (Multiset.length_toList m).trans size
  rw [← len]
  refine ⟨fun i => m.toList[i.val], ?_⟩
  rw [← Fin.prod_ofFn, List.ofFn_getElem_eq_map, ← Multiset.prod_coe,
    ← Multiset.map_coe, Multiset.coe_toList]

/-- List the affine roots with multiplicity and place the remaining
roots at infinity. The scalar is the leading coefficient of the actual
polynomial, even when its coefficient at the prescribed degree vanishes. -/
theorem allRoots [IsAlgClosed K] (f : K[X]) (d : ℕ) (nz : f ≠ 0) (deg : f.natDegree ≤ d) :
    ∃ (z : Fin d → Option K) (c : K), c ≠ 0 ∧ f = C c * ∏ i, factor (z i) := by
  have split := IsAlgClosed.splits f
  let m := f.roots.map some + Multiset.replicate (d - f.natDegree) none
  have size : m.card = d := by
    unfold m
    rw [Multiset.card_add, Multiset.card_map, Multiset.card_replicate,
      ← split.natDegree_eq_card_roots, Nat.add_sub_of_le deg]
  obtain ⟨z, prod⟩ := enumerate m d size
  refine ⟨z, f.leadingCoeff, leadingCoeff_ne_zero.mpr nz, ?_⟩
  rw [prod]
  unfold m
  rw [Multiset.map_add, Multiset.prod_add, Multiset.map_replicate, Multiset.prod_replicate,
    show factor (none : Option K) = 1 from rfl, one_pow, mul_one, Multiset.map_map]
  exact split.eq_prod_roots

end FixedResultant
#print axioms FixedResultant.allRoots
