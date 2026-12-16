import Mathlib.Algebra.Polynomial.Div
import Mathlib.Tactic.Ring

namespace LastCoordinate
open Polynomial

/-- Lift a simple square root at a to any prescribed finite precision. -/
theorem liftRoot {F : Type*} [Field F] (a y : F) (p : F[X])
    (root : p.eval a = y^2) (unit : 2*y ≠ 0) (n : ℕ) :
    ∃ r : F[X], r.eval a = y ∧ (X - C a)^n ∣ p - r^2 := by
  cases n with
  | zero => exact ⟨C y, eval_C, by simp⟩
  | succ n =>
    induction n with
    | zero =>
      refine ⟨C y, eval_C, ?_⟩
      rw [pow_one, dvd_iff_isRoot, IsRoot, eval_sub, eval_pow, eval_C, root, sub_self]
    | succ k ih =>
      obtain ⟨r, hr, q, hq⟩ := ih
      let t := X - C a
      let c := q.eval a / (2*y)
      have vanishes : (t^(k+1)).eval a = 0 := by simp [t, eval_pow]
      -- The linear coefficient determines the correction. Its square only
      -- contributes above the precision already achieved.
      have extra : t ∣ q - (r + r + t^(k+1) * C c) * C c := by
        apply dvd_iff_isRoot.mpr
        simp only [IsRoot, eval_sub, eval_mul, eval_add, eval_C, hr, vanishes, zero_mul,
          add_zero]
        rw [← two_mul]
        exact sub_eq_zero.mpr (mul_div_cancel₀ _ unit).symm
      refine ⟨r + t^(k+1) * C c, ?_, ?_⟩
      · rw [eval_add, eval_mul, hr, vanishes, zero_mul, add_zero]
      · have eq : p - (r + t^(k+1) * C c)^2 =
            t^(k+1) * (q - (r + r + t^(k+1) * C c) * C c) := by
          rw [sub_eq_iff_eq_add.mp hq]
          dsimp only [t]
          ring
        rw [eq, pow_succ _ (k+1)]
        exact mul_dvd_mul_left _ extra

end LastCoordinate

#print axioms LastCoordinate.liftRoot
