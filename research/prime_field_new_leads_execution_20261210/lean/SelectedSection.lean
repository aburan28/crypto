import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination

namespace PrimeLeadSelectedSection

/-- The first local-frame coefficient equation determines `v`. -/
theorem selected_v {K : Type*} [Field K] {r alpha v : K}
    (hr : r ≠ 0) (h : r * v + alpha = 0) : v = -alpha / r := by
  rw [eq_div_iff hr]
  linear_combination h

/-- The two local-frame coefficient equations determine `u` as implemented. -/
theorem selected_u {K : Type*} [Field K] {r alpha beta u v xR : K}
    (hr : r ≠ 0) (h2 : (2 : K) ≠ 0)
    (h_first : r * v + alpha = 0)
    (h_second : r * (u + xR) + r * v * alpha + r * (r - 1) / 2 * v ^ 2 + beta = 0) :
    u = -xR - beta / r + (r + 1) / (2 * r ^ 2) * alpha ^ 2 := by
  have hv : v = -alpha / r := selected_v hr h_first
  rw [hv] at h_second
  field_simp [hr, h2] at h_second ⊢
  linear_combination h_second

#print axioms selected_v
#print axioms selected_u

end PrimeLeadSelectedSection
