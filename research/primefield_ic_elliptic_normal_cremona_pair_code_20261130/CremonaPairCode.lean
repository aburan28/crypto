import Mathlib

/-!
Local algebraic obligations for Protocol 015.  This file proves the five
quadrics, the abstract polarization step, the cleared polar formulas, and the
cleared projective sum identities.  It does not formalize the experiment.
-/

namespace CremonaPairCode

variable {K : Type*} [Field K]

theorem q0_vanish (x : K) : x ^ 2 - 1 * x ^ 2 = 0 := by ring

theorem q1_vanish (x y : K) : x * y - 1 * (x * y) = 0 := by ring

theorem q2_vanish (a b x y : K) (hcurve : y ^ 2 = x ^ 3 + a * x + b) :
    y ^ 2 - x * x ^ 2 - a * 1 * x - b * 1 ^ 2 = 0 := by
  rw [hcurve]
  ring

theorem q3_vanish (x y : K) : y * x ^ 2 - x * (x * y) = 0 := by ring

theorem q4_vanish (a b x y : K) (hcurve : y ^ 2 = x ^ 3 + a * x + b) :
    y * (x * y) - (x ^ 2) ^ 2 - a * 1 * x ^ 2 - b * 1 * x = 0 := by
  calc
    y * (x * y) - (x ^ 2) ^ 2 - a * 1 * x ^ 2 - b * 1 * x =
        x * (y ^ 2 - x ^ 3 - a * x - b) := by ring
    _ = 0 := by rw [hcurve]; ring

theorem secant_contraction
    (s t qU qV polar observed : K)
    (hexpand : observed = s ^ 2 * qU + s * t * polar + t ^ 2 * qV)
    (hU : qU = 0) (hV : qV = 0) :
    observed = s * t * polar := by
  rw [hexpand, hU, hV]
  ring

theorem polar_c0 (x u : K) :
    2 * x * u - x ^ 2 - u ^ 2 = -(x - u) ^ 2 := by ring

theorem polar_c1 (x y u v : K) :
    x * v + u * y - u * v - x * y = (x - u) * (v - y) := by ring

theorem polar_c2
    (a b x y u v : K)
    (hP : y ^ 2 = x ^ 3 + a * x + b)
    (hQ : v ^ 2 = u ^ 3 + a * u + b) :
    2 * y * v - x * u ^ 2 - u * x ^ 2 - a * (x + u) - 2 * b =
      -(v - y) ^ 2 + (x - u) ^ 2 * (x + u) := by
  nlinarith [hP, hQ]

theorem polar_c3 (x y u v : K) :
    y * u ^ 2 + v * x ^ 2 - x * u * v - u * x * y =
      (x - u) * (x * v - u * y) := by ring

theorem sigma_x_cleared
    (d e c0 c2 xs x u : K)
    (h0 : c0 = -(d ^ 2))
    (h2 : c2 = -(e ^ 2) + d ^ 2 * (x + u))
    (hxs : xs * d ^ 2 = e ^ 2 - (x + u) * d ^ 2) :
    c0 * c2 = xs * c0 ^ 2 := by
  rw [h0, h2]
  nlinarith

theorem sigma_y_cleared
    (d e c0 c1 c2 c3 xs ys x y u v : K)
    (hd : d = x - u)
    (he : e = v - y)
    (h0 : c0 = -(d ^ 2))
    (h1 : c1 = d * e)
    (h2 : c2 = c0 * xs)
    (h3 : c3 = d * (x * v - u * y))
    (hys : ys * d = e * (xs - x) - d * y) :
    c0 * c3 - c1 * c2 = ys * c0 ^ 2 := by
  rw [hd] at he h0 h1 h2 h3 hys ⊢
  rw [he] at h0 h1 h2 h3 hys ⊢
  rw [h0, h1, h2, h3]
  nlinarith

theorem sigma_z_cleared (c0 : K) : c0 ^ 2 = 1 * c0 ^ 2 := by ring

end CremonaPairCode
