import Mathlib

/-!
Polynomial identity boundary for Protocol 017.

These theorems certify the evaluated quotient, signed-curve, and two affine
section-chart implications. They do not certify the empirical solver, divisor
class argument, factor-base construction, or complexity.
-/

namespace SignedMumfordLift

variable {K : Type*} [Field K]

theorem quotient_root_is_nth_root
    (qz hz z : K) (n : ℕ)
    (hq : qz = 0) (hprod : qz * hz = z ^ n - 1) :
    z ^ n = 1 := by
  calc
    z ^ n = (z ^ n - 1) + 1 := by ring
    _ = qz * hz + 1 := by rw [hprod]
    _ = 1 := by rw [hq]; ring

theorem signed_curve_at_root
    (qz kz yz fz : K)
    (hq : qz = 0) (hmumford : yz ^ 2 - fz = qz * kz) :
    yz ^ 2 = fz := by
  calc
    yz ^ 2 = (yz ^ 2 - fz) + fz := by ring
    _ = qz * kz + fz := by rw [hmumford]
    _ = fz := by rw [hq]; ring

theorem main_chart_target
    (c0 c1 c2 r s b0 : K)
    (htarget : c0 + r * c1 + r ^ 2 * c2 + s * (r + b0) = 0) :
    -(c0 + c1 * r + c2 * r ^ 2) + (r + b0) * (-s) = 0 := by
  linear_combination -htarget

theorem main_chart_point
    (q0 q1 q2 q3 y0 y1 y2 y3 b0 c0 c1 c2 c3 z : K)
    (hc0 : c0 = b0 * y0 - y3 * q0)
    (hc1 : c1 = y0 + b0 * y1 - y3 * q1)
    (hc2 : c2 = y1 + b0 * y2 - y3 * q2)
    (hc3 : c3 = y2 + b0 * y3 - y3 * q3)
    (hcubic : c3 = 0)
    (hq : q0 + q1 * z + q2 * z ^ 2 + q3 * z ^ 3 + z ^ 4 = 0) :
    -(c0 + c1 * z + c2 * z ^ 2) +
      (z + b0) * (y0 + y1 * z + y2 * z ^ 2 + y3 * z ^ 3) = 0 := by
  have hidentity :
      c0 + c1 * z + c2 * z ^ 2 + c3 * z ^ 3 =
        (z + b0) * (y0 + y1 * z + y2 * z ^ 2 + y3 * z ^ 3) -
          y3 * (q0 + q1 * z + q2 * z ^ 2 + q3 * z ^ 3 + z ^ 4) := by
    rw [hc0, hc1, hc2, hc3]
    ring
  calc
    -(c0 + c1 * z + c2 * z ^ 2) +
        (z + b0) * (y0 + y1 * z + y2 * z ^ 2 + y3 * z ^ 3) =
      c3 * z ^ 3 + y3 * (q0 + q1 * z + q2 * z ^ 2 + q3 * z ^ 3 + z ^ 4) := by
        rw [← hidentity]
        ring
    _ = 0 := by rw [hcubic, hq]; ring

theorem boundary_chart_target
    (y0 y1 y2 y3 r s : K)
    (hy3 : y3 = 0)
    (htarget : y0 + r * y1 + r ^ 2 * y2 + r ^ 3 * y3 + s = 0) :
    -(y0 + y1 * r + y2 * r ^ 2) - s = 0 := by
  rw [hy3] at htarget
  linear_combination -htarget

theorem boundary_chart_point
    (y0 y1 y2 y3 z : K) (hy3 : y3 = 0) :
    -(y0 + y1 * z + y2 * z ^ 2) +
      (y0 + y1 * z + y2 * z ^ 2 + y3 * z ^ 3) = 0 := by
  rw [hy3]
  ring

end SignedMumfordLift
