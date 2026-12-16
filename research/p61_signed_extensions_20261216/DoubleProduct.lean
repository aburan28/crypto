import MatchRoots

noncomputable section
namespace SignedExtension
open Polynomial FixedResultant

/-- Each new index selects a sign and one old index. -/
def doubleIndex (d : ℕ) : Fin (2*d) ≃ Bool × Fin d :=
  Fintype.equivOfCardEq (by rw [Fintype.card_prod, Fintype.card_bool,
    Fintype.card_fin, Fintype.card_fin])

/-- Multiply the two extensions of each old factor, keeping both indices
even when their projective roots coincide. -/
theorem doubleProduct {K : Type} [Field K] {d : ℕ} (a b x : K) (f : K[X])
    (z : Fin d → Option K) (w : Bool → Fin d → Option K)
    (old : ∃ c : K, f = C c * ∏ i, factor (z i))
    (extend : ∀ i, ∃ c : K, stepFactor a b x (z i) =
      C c * (factor (w true i) * factor (w false i))) :
    ∃ c : K, step a b x f d = C c *
      ∏ i : Fin (2*d), factor (w (doubleIndex d i).1 (doubleIndex d i).2) := by
  obtain ⟨c, rfl⟩ := old
  choose u hu using extend
  refine ⟨c^2 * ∏ i, u i, ?_⟩
  have reindex := (doubleIndex d).prod_comp (fun j => factor (w j.1 j.2))
  rw [Fintype.prod_prod_type, Fintype.prod_bool] at reindex
  rw [stepProduct, reindex, _root_.map_mul C, _root_.map_prod C, mul_assoc]
  simp_rw [hu]
  rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib]

end SignedExtension
#print axioms SignedExtension.doubleIndex
#print axioms SignedExtension.doubleProduct
