import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum

namespace EllipticRank.Transport

section
variable {R : Type} [CommRing R]

def line (u a b d x y z : R) := b*x+a*y-2*u*d*z

theorem tangentRatio (u a b d x y z : R)
    (hr : a*b=u*d^2) (hz : x*y=u*z^2) :
    a*x*line u a b d x y z = u*(d*x-a*z)^2 := by
  unfold line
  linear_combination x^2*hr + a^2*hz

theorem vertical (u b x y z : R) : line u 0 b 0 x y z = b*x := by
  unfold line; ring

theorem changeCoordinates (a s c z : R) (h : a*s^2=c) :
    a*(s*z)^2 = c*z^2 := by rw [mul_pow, ← mul_assoc, h]

theorem rootPrecision (a s c b : R) (h : a*s^2=c+16*b) (r : R) :
    a*(s+8*r)^2 = c+16*(b+a*s*r+4*a*r^2) := by linear_combination h

theorem normCover (d n v : R) (h : v=d*n^2) : (d*n)^2=d*v := by
  rw [h]; ring

def g (t : R) := t^4+4*t^2+12*t+8
def first (t : R) := 2*t^3-2*t^2+11*t+13

theorem firstPairing (t e : R) (h : g t=0) (he : e*(-t-1)=1) :
    4*(t+2)=e*t^4 := by
  unfold g at h
  linear_combination -e*h - 4*(t+2)*he

theorem productA (t : R) (h : g t=0) :
    first t*(2*t^2-3) = -17*t-7 := by
  unfold g at h
  unfold first
  linear_combination (4*t-4)*h

theorem productB (t : R) (h : g t=0) :
    first t*(t^3+t^2+3*t+3) = -4*t^2-12*t-17 := by
  unfold g at h
  unfold first
  linear_combination (2*t^2+7)*h

end

theorem ratioSquare {K : Type} [Field K] (u a b d x y z : K)
    (hr : a*b=u*d^2) (hz : x*y=u*z^2) (ha : a≠0) (hx : x≠0) :
    line u a b d x y z / x = u/a*((d*x-a*z)/x)^2 := by
  rw [div_pow, div_mul_div_comm, div_eq_div_iff hx (mul_ne_zero ha (pow_ne_zero _ hx))]
  calc
    _ = (a*x*line u a b d x y z)*x := by ring
    _ = _ := by rw [tangentRatio u a b d x y z hr hz]

theorem rationalPoint :
    (7:ℤ)^4+4*7^2*17^2-12*7*17^3+8*17^4=409*769 := by norm_num

theorem nonmultiplicative (f : ℕ → ℤ)
    (h : f 409=1) (k : f 457=1) (l : f (409*457)= -1) :
    f (409*457) ≠ f 409*f 457 := by rw [l,h,k]; decide

theorem twistParity (r s : ℕ) (h : r+s≤2) (hp : 0<r) : s≤1 := by omega

theorem orderBound (m : ℕ) (lower : 2 ≤ m)
    (notDouble : ¬ (∃ k : ℕ, 2^m=8*k)) : m=2 := by
  by_contra h
  have hm : m=3+(m-3) := by omega
  apply notDouble
  exact ⟨2^(m-3), by
    calc
      _ = 2^(3+(m-3)) := congrArg (fun n : ℕ => (2:ℕ)^n) hm
      _ = _ := by rw [pow_add]; rfl⟩

end EllipticRank.Transport
