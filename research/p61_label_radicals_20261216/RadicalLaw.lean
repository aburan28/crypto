import Mathlib.RingTheory.IntegralClosure.IsIntegralClosure.Basic
import Mathlib.RingTheory.Coprime.Lemmas

noncomputable section
namespace LabelRadicals

variable {I R K : Type} [Fintype I] [DecidableEq I] [CommRing R] [CommRing K]
    [Algebra R K]

/-- In a vanishing cleared sum, the i-th radical divides its own summand
because it divides every other one. -/
theorem ownTerm (v y : I → K)
    (zero : ∑ i, v i * ∏ j ∈ Finset.univ.erase i, y j = 0) (i : I) :
    y i ∣ v i * ∏ j ∈ Finset.univ.erase i, y j := by
  let term (k : I) := v k * ∏ j ∈ Finset.univ.erase k, y j
  have d : y i ∣ ∑ k ∈ Finset.univ.erase i, term k := by
    refine Finset.dvd_sum fun k hk => dvd_mul_of_dvd_right (Finset.dvd_prod_of_mem y ?_) _
    exact Finset.mem_erase.mpr ⟨(Finset.mem_erase.mp hk).1.symm, Finset.mem_univ _⟩
  have eq := (Finset.add_sum_erase Finset.univ term (Finset.mem_univ i)).trans zero
  change y i ∣ term i
  rw [eq_neg_of_add_eq_zero_left eq, dvd_neg]
  exact d

/-- A unit coefficient would make the corresponding radicand a unit
in any overring where the cleared identity holds. -/
theorem unitImage (f w : I → R) (y : I → K)
    (square : ∀ i, y i ^ 2 = algebraMap R K (f i))
    (cop : ∀ i j, i ≠ j → IsCoprime (f i) (f j))
    (zero : ∑ i, algebraMap R K (w i) * ∏ j ∈ Finset.univ.erase i, y j = 0)
    (i : I) (unit : IsUnit (w i)) : IsUnit (algebraMap R K (f i)) := by
  have d := (unit.map (algebraMap R K)).dvd_mul_left.mp
    (ownTerm (fun j => algebraMap R K (w j)) y zero i)
  have ds := pow_dvd_pow_of_dvd d 2
  rw [← Finset.prod_pow, square] at ds
  simp_rw [square] at ds
  exact (IsCoprime.prod_right fun j hj =>
    (cop i j (Finset.mem_erase.mp hj).1.symm).map (algebraMap R K)).isUnit_of_dvd ds

/-- Work in the integral closure to reflect units even if K is a field.
No choice of a place or independent square-root sign changes is needed. -/
theorem separate (f w : I → R) (y : I → K)
    (inj : Function.Injective (algebraMap R K))
    (square : ∀ i, y i ^ 2 = algebraMap R K (f i))
    (cop : ∀ i j, i ≠ j → IsCoprime (f i) (f j))
    (proper : ∀ i, ¬ IsUnit (f i))
    (units : ∀ i, w i ≠ 0 → IsUnit (w i))
    (zero : ∑ i, algebraMap R K (w i) * ∏ j ∈ Finset.univ.erase i, y j = 0) :
    ∀ i, w i = 0 := by
  let S := integralClosure R K
  let z (i : I) : S := ⟨y i, (mem_integralClosure_iff R K).mpr
    (IsIntegral.of_pow (by decide : 0 < 2) (by rw [square]; exact isIntegral_algebraMap))⟩
  have embed : Function.Injective (algebraMap R S) := fun x x' h =>
    inj (by simpa only [AlgHom.commutes] using congrArg S.val h)
  have : IsLocalHom (algebraMap R S) :=
    (algebraMap_isIntegral_iff.mpr (by unfold S; infer_instance)).isLocalHom embed
  have sq (i : I) : z i ^ 2 = algebraMap R S (f i) := by
    apply Subtype.ext
    exact square i
  have vanish : ∑ i, algebraMap R S (w i) * ∏ j ∈ Finset.univ.erase i, z j = 0 := by
    apply (show Function.Injective S.val from fun _ _ => Subtype.ext)
    rw [map_sum, map_zero]
    simp only [map_mul, map_prod, AlgHom.commutes]
    exact zero
  intro i
  by_contra hn
  exact proper i (isUnit_of_map_unit (algebraMap R S) _
    (unitImage f w z sq cop vanish i (units i hn)))

end LabelRadicals
#print axioms LabelRadicals.ownTerm
#print axioms LabelRadicals.unitImage
#print axioms LabelRadicals.separate
