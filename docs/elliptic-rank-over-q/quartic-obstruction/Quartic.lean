import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace EllipticRank.Quartic

section
variable {R : Type} [CommRing R]

def g (t : R) := t^4+4*t^2+12*t+8

theorem unit (t : R) (h : g t = 0) :
    (t^3-t^2+5*t+7)*(-t-1) = 1 := by
  calc
    _ = 1 - g t := by unfold g; ring
    _ = 1 := by rw [h, sub_zero]

theorem generators (t : R) (h : g t = 0) :
    (t^3-t^2+5*t+7)*(2*t^2-3) = -t^3+t^2-7*t-5 := by
  calc
    _ = -t^3+t^2-7*t-5+(2*t-2)*g t := by unfold g; ring
    _ = _ := by rw [h, mul_zero, add_zero]

theorem normExpansion (x z : R) :
    x*(x*(x*x+4*z*z)+12*z*z*z)+8*z*z*z*z =
    x^4 + 4*x^2*z^2 + 12*x*z^3 + 8*z^4 := by ring

theorem kernel (t : R) (h : g t = 0) :
    (t^3+4*t+12)*t = -8 := by
  calc
    _ = g t - 8 := by unfold g; ring
    _ = _ := by rw [h, zero_sub]

theorem interpolation (x t : R) :
    g x - g t = (x-t)*(x^3+t*x^2+(4+t^2)*x+(12+4*t+t^3)) := by
  unfold g; ring

theorem sign (t : R) : g (-t) - g t = -24*t := by unfold g; ring

-- Entries of the top triangle in row order. Expand by the first row.
def det4 (a b c d e f h i j k : R) :=
  a*(e*(i*k-j*j)-f*(f*k-j*h)+h*(f*j-i*h)) -
  b*(b*(i*k-j*j)-f*(c*k-j*d)+h*(c*j-i*d)) +
  c*(b*(f*k-j*h)-e*(c*k-j*d)+h*(c*h-f*d)) -
  d*(b*(f*j-i*h)-e*(c*j-i*d)+f*(c*h-f*d))

theorem pencilOne (t : R) :
    det4 8 (8-3*t) (-2+6*t) (2+2*t) (14+3*t) (-14+5*t) (-2+3*t)
      (-8-8*t) (-8+6*t) (-20-4*t) = 3076*g t := by
  unfold det4 g; ring

theorem pencilTwo (t : R) :
    det4 (4+4*t) (-4-t) (-2-8*t) (14+12*t) (-2-5*t) (14+9*t)
      (-10-13*t) (-16-8*t) (12+6*t) (4+8*t) = 3076*g t := by
  unfold det4 g; ring

theorem reflect (a b c : R) :
    (2*b)^2*a - 2*(2*b)*a*b + a^2*c = a^2*c := by ring

theorem tangent (x y z u : R) (h : 2*x*y+u*z^2 = 0) :
    2*x*y = -u*z^2 := by rw [neg_mul, eq_neg_iff_add_eq_zero]; exact h

end

theorem evenOrder (x y z : ℕ) (h : x+y=2*z)
    (prim : x=0 ∨ y=0 ∨ z=0) : ∃ n, x=2*n := by
  rcases prim with hx | hy | hz
  · exact ⟨0, by omega⟩
  · exact ⟨z, by omega⟩
  · exact ⟨0, by omega⟩

theorem dyadic (e v : ℕ) (hv : v<e) : 2*e+v<3*e := by omega

theorem parity (x y : ℕ) (h : (x+y)%2=0) :
    ∃ b : ℕ, b ≤ 1 ∧ (x+3*b)%2=0 ∧ (y+b)%2=0 := by
  exact ⟨y%2, by omega, by omega, by omega⟩

theorem contradiction (d o : ℤ) (reciprocity : d*o=1)
    (away : o=1) (localTest : d= -1) : False := by rw [away, mul_one, localTest] at reciprocity; omega

theorem cyclic {A B : Type} [AddCommGroup A] [AddCommGroup B]
    (pair : A → A → B) (alt : ∀ a, pair a a = 0)
    (bilin : ∀ (m n : ℕ) a, pair (m • a) (n • a) = (m*n) • pair a a)
    (x y a : A) (m n : ℕ) (hx : x=m • a) (hy : y=n • a) :
    pair x y = 0 := by rw [hx, hy, bilin, alt, nsmul_zero]

end EllipticRank.Quartic
