import Mathlib.Algebra.Field.ZMod
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination

namespace EllipticRank.Cubes

abbrev R := ZMod 8
abbrev F := ZMod 2

def diff {A : Type} [AddCommGroup A] (o a b c ab ac bc abc : A) :=
  abc - ab - ac - bc + a + b + c - o

theorem affine {A : Type} [AddCommGroup A] (o a b c : A) :
    diff o (o+a) (o+b) (o+c) (o+a+b) (o+a+c) (o+b+c) (o+a+b+c) = 0 := by
  unfold diff
  abel

theorem quadratic (x a b c i j k : R) :
    diff x ((1-2*i)*(x+2*a)) ((1-2*j)*(x+2*b)) ((1-2*k)*(x+2*c))
      ((1-2*i)*(1-2*j)*(x+2*a+2*b))
      ((1-2*i)*(1-2*k)*(x+2*a+2*c))
      ((1-2*j)*(1-2*k)*(x+2*b+2*c))
      ((1-2*i)*(1-2*j)*(1-2*k)*(x+2*a+2*b+2*c)) = 0 := by
  unfold diff
  calc
    _ = 8 * (a*j*k*(1-2*i)+b*i*k*(1-2*j)+c*i*j*(1-2*k)-x*i*j*k) := by ring
    _ = 0 := by rw [show (8:R)=0 by decide, zero_mul]

theorem linearModFour (x a b i j : ZMod 4) :
    (1-2*i)*(1-2*j)*(x+2*a+2*b) =
    (1-2*i)*(x+2*a)+(1-2*j)*(x+2*b)-x := by
  apply sub_eq_zero.mp
  calc
    _ = 4 * (x*i*j - a*j - b*i + 2*i*j*(a+b)) := by ring
    _ = 0 := by rw [show (4:ZMod 4)=0 by decide, zero_mul]

theorem oddIncrement :
    diff (0:R) 1 0 0 (-1) (-1) 0 1 ≠ 0 := by decide

theorem face {A : Type} [AddCommGroup A] (o a b c ab ac bc abc : A)
    (h : diff o a b c ab ac bc abc = 0) :
    abc-ac-bc+c=ab-a-b+o := by
  unfold diff at h
  apply sub_eq_zero.mp
  convert h using 1
  abel

theorem forced (d x y z : F) (h : z-x-y+d=1) :
    d≠0 ∨ x≠0 ∨ y≠0 ∨ z≠0 := by
  by_contra! h0
  obtain ⟨rfl,rfl,rfl,rfl⟩ := h0
  exact (by decide : (0:F)-0-0+0 ≠ 1) h

theorem ratio {K : Type} [CommRing K] (a b c x y z u : K)
    (p : a*b=u*c^2) (q : x*y=u*z^2) :
    a*x*(b*x+a*y-2*u*c*z)=u*(c*x-a*z)^2 := by
  linear_combination x^2*p+a^2*q

theorem classes (x y : ℕ) (h : (x+y)%2=0) :
    ∃ b : ℕ, b≤1 ∧ (x+3*b)%2=0 ∧ (y+b)%2=0 := by
  exact ⟨y%2, by omega, by omega, by omega⟩

theorem positivePoints :
    (619:ℤ)^2-65*619=(-29)^3+65*(-29)^2-8450*(-29)+67600 ∧
    (5797:ℤ)^2=(-699)^3+364*(-699)^2-264992*(-699)+12057136 := by norm_num

theorem evenBlock (n X : ℕ) (h : 91*n≤X) :
    n≤X ∧ 35*n≤X ∧ 65*n≤X ∧ 91*n≤X := by omega

theorem oddBlock (n X : ℕ) (h : 455*n≤X) :
    5*n≤X ∧ 7*n≤X ∧ 13*n≤X ∧ 455*n≤X := by omega

theorem density :
    (1:ℚ)/2 + ((5:ℚ)/6)*(7/8)*(13/14)*(1/91+1/455)/2 = 113/224 := by
  norm_num

end EllipticRank.Cubes
