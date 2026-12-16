import MatchRoots

namespace SignedExtension
open Polynomial FixedResultant

variable {K : Type} [Field K]

private theorem secantCoordinate (a b x z y w : K) (hx : y^2 = x^3+a*x+b)
    (hz : w^2 = z^3+a*z+b) (diff : x ≠ z) :
    (x-z)^2 * (((y-w)/(x-z))^2-x-z) = (x*z+a)*(x+z)+2*b - 2*y*w := by
  rw [mul_sub, mul_sub, div_pow, mul_div_cancel₀ _ (pow_ne_zero _ (sub_ne_zero.mpr diff)),
    sub_sq, hx, hz]
  ring

/-- Both choices of ordinate contribute a factor, even if they agree. -/
theorem secantPair (a b x z y w : K) (hx : y^2 = x^3+a*x+b)
    (hz : w^2 = z^3+a*z+b) (diff : x ≠ z) :
    tri a b x z = C ((x-z)^2) *
      ((X - C (((y-w)/(x-z))^2-x-z)) * (X - C (((y- -w)/(x-z))^2-x-z))) := by
  let d := (x-z)^2
  let m := (x*z+a)*(x+z)+2*b
  let r := ((y-w)/(x-z))^2-x-z
  let s := ((y- -w)/(x-z))^2-x-z
  have dr : d*r = m - 2*y*w := secantCoordinate a b x z y w hx hz diff
  have ds : d*s = m + 2*y*w := by
    simpa only [s, mul_neg, sub_neg_eq_add] using
      secantCoordinate a b x z y (-w) hx (by rwa [neg_sq]) diff
  have lin : -2*m = -(d*r + d*s) := by rw [dr, ds]; ring
  have prod : (x*z-a)^2 - 4*b*(x+z) = d*r*s := by
    apply mul_left_cancel₀ (show d ≠ 0 from pow_ne_zero _ (sub_ne_zero.mpr diff))
    rw [show d * (d*r*s) = (d*r)*(d*s) by ring, dr, ds,
      show (m-2*y*w)*(m+2*y*w) = m^2-4*y^2*w^2 by ring, hx, hz]
    unfold m d
    ring
  rw [tri, prod, lin]
  simp only [_root_.map_mul, _root_.map_add, _root_.map_neg]
  change C d * C r * C s + -(C d * C r + C d * C s) * X + C d * X^2 =
    C d * ((X-C r) * (X-C s))
  ring

private theorem diagonal (a b x y : K) (hx : y^2 = x^3+a*x+b) :
    tri a b x x = C ((3*x^2+a)^2 - (2*y)^2*(x+x)) + C (-(2*y)^2)*X := by
  have constant : (x*x-a)^2-4*b*(x+x) = (3*x^2+a)^2-(2*y)^2*(x+x) := by
    rw [mul_pow, hx]
    ring
  have linear : -2*((x*x+a)*(x+x)+2*b) = -(2*y)^2 := by
    rw [mul_pow, hx]
    ring
  rw [tri, constant, linear, sub_self, zero_pow (by decide : (2:ℕ) ≠ 0), map_zero,
    zero_mul, add_zero]

/-- At coincidence the quadratic loses its leading term. The one remaining
finite root is the tangent abscissa. -/
theorem tangentPair (a b x y : K) (hx : y^2 = x^3+a*x+b) (nv : y ≠ -y) :
    tri a b x x = C (-(2*y)^2) * (X - C (((3*x^2+a)/(y- -y))^2-x-x)) := by
  have two : y - -y = 2*y := by ring
  have nz : 2*y ≠ 0 := two ▸ sub_ne_zero.mpr nv
  have eq : (3*x^2+a)^2 - (2*y)^2*(x+x) =
      (2*y)^2 * (((3*x^2+a)/(y- -y))^2-x-x) := by
    rw [two, mul_sub, mul_sub, div_pow, mul_div_cancel₀ _ (pow_ne_zero _ nz)]
    ring
  rw [diagonal a b x y hx, eq, _root_.map_mul C, _root_.map_neg C]
  ring

/-- Both factors move to infinity when the tangent is vertical. -/
theorem verticalPair (a b x y : K) (hx : y^2 = x^3+a*x+b) (nv : y = -y) :
    tri a b x x = C ((3*x^2+a)^2) := by
  have zero : 2*y = 0 := by rw [two_mul]; exact add_eq_zero_iff_eq_neg.mpr nv
  simp [diagonal a b x y hx, zero]

end SignedExtension
#print axioms SignedExtension.secantPair
#print axioms SignedExtension.tangentPair
#print axioms SignedExtension.verticalPair
