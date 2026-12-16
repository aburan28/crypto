import Cubics

namespace LiftMean
open Finset
variable {F : Type*} [Field F] [Fintype F] [DecidableEq F]

/-- For nonzero labels, the fiber consists of every square root of t/x. -/
private theorem multiplicity (odd : ringChar F ≠ 2) {t x : F} (ht : t ≠ 0) (hx : x ≠ 0) :
    (#{u ∈ nz F | t / u^2 = x} : ℤ) = quadraticChar F t * quadraticChar F x + 1 := by
  have eq : {u ∈ nz F | t / u^2 = x} = {u : F | u^2 = t/x}.toFinset := by
    ext u
    by_cases hu : u = 0
    · simp [hu, nz, (div_ne_zero ht hx).symm]
    · simp only [mem_filter, nz, mem_erase, hu, ne_eq, not_false_eq_true, mem_univ,
        and_self, true_and, Set.mem_toFinset, Set.mem_ofPred_eq,
        div_eq_iff_mul_eq (pow_ne_zero 2 hu), eq_div_iff hx, mul_comm x]
  have ratio : t / x = (x⁻¹)^2 * (t * x) := by field_simp
  rw [eq, quadraticChar_card_sqrts odd, ratio, map_mul, quadraticChar_sq_one' (inv_ne_zero hx),
    one_mul, map_mul]

/-- Group the scaled labels by the abscissa on the original model. -/
theorem fibers (odd : ringChar F ≠ 2) (t : F) (ht : t ≠ 0) (f : F → ℤ) :
    (∑ u ∈ nz F, f (t / u^2)) = (∑ x ∈ nz F, f x) +
      quadraticChar F t * (∑ x ∈ nz F, quadraticChar F x * f x) := by
  have maps : ∀ u ∈ nz F, t / u^2 ∈ nz F := by
    intro u hu
    exact mem_erase.mpr ⟨div_ne_zero ht (pow_ne_zero 2 (mem_erase.mp hu).1), mem_univ _⟩
  rw [← sum_fiberwise_of_maps_to' (g := fun u => t / u^2) maps f, mul_sum, ← sum_add_distrib]
  refine sum_congr rfl fun x hx => ?_
  rw [sum_const, nsmul_eq_mul, multiplicity odd ht (mem_erase.mp hx).1]
  ring

/-- Scaling the cubic multiplies its value by the square of the nonzero
factor u^3, so its number of square roots is unchanged. -/
theorem scaled (odd : ringChar F ≠ 2) (A B t u : F) (hu : u ≠ 0) :
    lifts A B t u = quadraticChar F (cubic A B (t / u^2)) + 1 := by
  have eq : t^3 + u^4*A*t + u^6*B = (u^3)^2 * cubic A B (t / u^2) := by
    unfold cubic
    field_simp
  rw [lifts, quadraticChar_card_sqrts odd, eq, map_mul,
    quadraticChar_sq_one' (pow_ne_zero 3 hu), one_mul]

end LiftMean
#print axioms LiftMean.fibers
#print axioms LiftMean.scaled
