import Mathlib.Algebra.Field.ZMod
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

namespace EllipticRank.Same

def f (x : ℤ) := x^3 + 2*x^2 - 8*x + 2
def twist (p x y : ℤ) := y^2 - p*y - (x^3 + p*x^2 - 2*p^2*x + p^2*(p-1)/4)

theorem points : twist 409 (-204) 9894 = 0 ∧ twist 409 1000 33243 = 0 := by
  decide

theorem roots11 : f 4 % 11 = 0 ∧ f 6 % 11 = 0 ∧
    (2*(-408-409*4))%11 = 4 ∧ (2*((2000:ℤ)-409*4))%11 = 2 ∧
    (2*(-408-409*6))%11 = 7 ∧ (2*((2000:ℤ)-409*6))%11 = 5 := by
  decide

def g (x z : ℤ) := x^4+4*x^2*z^2+12*x*z^3+8*z^4

theorem excluded (z : ℤ) : g (-2*z) z = (4*z^2)^2 := by
  unfold g
  ring

theorem infinity (x : ℤ) : g x 0 = (x^2)^2 := by
  unfold g
  ring

theorem test409 : g 168 1 % 409 = 0 ∧ (110^2 + 170) % 409 = 0 := by decide

theorem test769 : g 271 1 % 769 = 0 ∧ (126^2+273) % 769 = 0 := by decide

theorem control : g 33 1 % 41 = 0 ∧ ((-35:ℤ)^20) % 41 = 40 := by decide

def I (c e : ℤ) := 12*e+c^2
def J (c d e : ℤ) := 72*c*e-27*d^2-2*c^3

theorem invariants : I 4 8 = 112 ∧ I (-8) 4 = 112 ∧ I (-2) 9 = 112 ∧
    J 4 12 8 = -1712 ∧ J (-8) 4 4 = -1712 ∧ J (-2) 4 9 = -1712 := by decide

def q (t : ℚ) := t^3-336*t-1712
def a (t : ℚ) := (4*t-32)/3
def b (t : ℚ) := (4*t+64)/3
def c (t : ℚ) := (4*t+16)/3
def m (t : ℚ) := (16*t+160)/3
def u (t : ℚ) := (t^2+8*t-56)/54
def H (t x z : ℚ) := a t*x^2-24*x*z+(-2*t^2+8*t+64)/9*z^2

theorem square (t : ℚ) : a t*b t*c t - m t^2 = 64/27*q t := by
  unfold a b c m q
  ring

theorem ratio (t : ℚ) : u t*m t - b t*c t = 8/81*q t := by
  unfold u m b c q
  ring

theorem gamma (t x z : ℚ) :
    u t * H t x z = m t*x^2 + (224-32*t)/9*x*z + (-112*t-320)/9*z^2
      - 4/9*z*(x+2*z)*t^2 + (2/81*x^2-(t+4)/243*z^2)*q t := by
  unfold u H a m q
  ring

theorem model (p x y : ℚ) :
    (216*(y-p/2))^2 - ((36*x+12*p)^3 - 27*112*p^2*(36*x+12*p) + 27*1712*p^3) =
      216^2*(y^2 - p*y - (x^3+p*x^2-2*p^2*x+p^2*(p-1)/4)) := by ring

theorem dichotomy (r sha : ℕ) (kummer : r + sha = 2)
    (rankZero : r = 0) : sha = 2 := by omega

theorem orderFour {A : Type} [AddCommGroup A] (x y : A)
    (h : y + y = x) (k : x + x = 0) (ne : x ≠ 0) :
    (y+y)+(y+y) = 0 ∧ y+y ≠ 0 := by rw [h]; exact ⟨k,ne⟩

end EllipticRank.Same
